function tests = test_iast_advection
%TEST_IAST_ADVECTION Check the saved non-isothermal IAST energy balance.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    src = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'src');
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(src));
end

function setup(testCase)
    global Henry_Coeff cached_p0 cached_p0_local
    testCase.addTeardown(@restoreCache, Henry_Coeff, cached_p0, cached_p0_local);
    Henry_Coeff = 2.4e-5;
    cached_p0 = [];
    cached_p0_local = [];
end

function restoreCache(henry, cache, localCache)
    global Henry_Coeff cached_p0 cached_p0_local
    Henry_Coeff = henry;
    cached_p0 = cache;
    cached_p0_local = localCache;
end

function [p, iso, u] = fixture(n)
    cfg = Default_Input_Parameters();
    cfg.NumPar(1) = n;
    cfg.CalcMode = 1;
    cfg.IsothermParams = zeros(9, 6);
    cfg.IsothermParams(:, 1) = [1; 2.4; 1e-5; 0; 0; 0; 0; -20; 298.15];
    p = ProcessInputParameters(cfg);
    iso = cfg.IsothermParams;
    iso(8, :) = 1000 * iso(8, :);  % The kernel expects J/mol.
    u = zeros(n+2, 12);
    u(:, [1 11 12]) = 1;
    u(:, 2) = 0.5;
end

function rates = evaluateStep(testCase, p, iso, u)
    raw = Adsorption_step_IAST_Non_Iso(0, u(:), p, iso, 2);
    testCase.assertSize(raw, [numel(u), 1]);
    testCase.assertTrue(all(isfinite(raw)));
    rates = reshape(raw, size(u));
end

function testUniformTemperatureWithVariableFlow(testCase)
    n = 30;
    [p, iso, u] = fixture(n);
    p(44) = 0;
    z = ((1:n)' - 0.5) / n;
    u(2:end-1, 1) = 1 + 0.06 * (1-z).^2;
    rates = evaluateStep(testCase, p, iso, u);
    testCase.verifyGreaterThan(norm(rates(2:end-1, 1), inf), 1e-3);
    testCase.verifyEqual(rates(2:end-1, 11), zeros(n, 1), 'AbsTol', 1e-13);
end

function testExothermicUptakeAndRelease(testCase)
    n = 30;
    [p, iso, u] = fixture(n);
    for loading = [0, 0.6]
        u(:, 6) = loading;
        rates = evaluateStep(testCase, p, iso, u);
        dq = p(8) * rates(2:end-1, 6);  % mol/kg per dimensionless time
        capacity = p(30)*p(14)*p(9)/(p(6)*p(4)) + ...
                   p(32)*(p(11) + p(10)*p(8)*loading);
        expected = -p(32)*iso(8, 1)*dq/(p(4)*capacity);
        testCase.verifyEqual(rates(2:end-1, 11), expected, 'AbsTol', 1e-12);
        if loading == 0
            testCase.verifyGreaterThan(min(expected), 0);
        else
            testCase.verifyLessThan(max(expected), 0);
        end
    end
end

function testCoupledBalancesInSI(testCase)
% Solve the original pressure and energy equations together. Face enthalpy
% and molar fluxes are differenced separately, without the reduced advection term.
    for n = [30, 60, 120, 240]
        [p, iso, u] = fixture(n);
        p(10) = 59;                    % Distinct adsorbed and gas heat capacities
        p(end) = 1;                    % Prescribe inlet pressure for this test
        p(18) = 1.06;
        L = p(2); T0 = p(4); R = p(6); v0 = p(7); P0 = p(14);
        cp = p(9); ca = p(10); rho = p(32);
        eb = p(28); et = p(30); rp = p(31);
        dz = L/n;
        cells = 2:n+1;
        z = ((1:n)' - 0.5)/n;
        u(cells, 1) = 1 + 0.06*(1-z).^2;
        u(cells, 6) = 0.45*z;
        u(cells, 11) = 1 + 0.08*(z-z(1));  % T at inlet equals T0
        u(cells, 12) = 1 + 0.02*z;
        rates = evaluateStep(testCase, p, iso, u);

        % Reconstruct the face states, including both half-cell boundaries.
        pressure = u(:, 1);
        pressure(1) = p(18);
        temp = u(:, 11);
        temp(end) = temp(end-1);
        pf = P0 * WENO(pressure, 'upwind');
        tf = T0 * WENO(temp, 'upwind');
        testCase.assertSize(pf, [n+1, 1]);
        testCase.assertSize(tf, [n+1, 1]);
        grad = P0 * diff(pressure) / dz;
        grad([1 end]) = 2 * grad([1 end]);
        % Both feed constituents have the same molar mass in this fixture.
        a = 150*p(5)*(1-eb)^2/(4*rp^2*eb^2);
        b = pf./(R*tf)*p(19)*1.75*(1-eb)/(2*rp*eb);
        v = -2*grad ./ (a + sqrt(a^2 + 4*b.*abs(grad)));

        P = P0*pressure(cells);
        T = T0*temp(cells);
        Tw = T0*u(cells, 12);
        q = p(8)*u(cells, 6);
        dq = p(8)*v0/L*rates(cells, 6);
        curvature = [4*(tf(2)+tf(1)-2*T(1)); diff(T, 2); ...
                     4*(tf(end-1)+tf(end)-2*T(end))] / dz^2;
        energy = p(13)*curvature - eb*cp/R*diff(pf.*v)/dz ...
            - rho*(iso(8, 1) + ca*T).*dq + 2*p(39)/p(16)*(Tw-T);
        mass = -eb/et*T.*diff(pf.*v./tf)/dz - rho*R/et*T.*dq;
        expected = zeros(n, 2);
        for i = 1:n
            storage = [rho*(p(11)+ca*q(i)), et*cp/R; -P(i)/T(i), 1];
            expected(i, :) = (storage \ [energy(i); mass(i)])';
        end
        testCase.verifyEqual(T0*v0/L*rates(cells, 11), expected(:, 1), ...
            'AbsTol', 1e-9);  % K/s
        testCase.verifyEqual(P0*v0/L*rates(cells, 1), expected(:, 2), ...
            'AbsTol', 1e-5);  % Pa/s
    end
end
