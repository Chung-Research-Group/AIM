function tests = test_isotherm_derivatives
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    root = fileparts(fileparts(mfilename('fullpath')));
    testCase.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'src')));
end

function testAllLoadingModels(testCase)
    % Independent parameter and pressure perturbations of the AIM equations.
    models = {
        'SS-Langmuir', [3 1.5]
        'DS-Langmuir', [3 1.5 2 0.8]
        'SS-Langmuir-Freundlich', [3 1.5 0.8]
        'DS-Langmuir-Freundlich', [3 1.5 0.8 2 0.4 1.2]
        'Quadratic', [2 1.5 0.4]
        'Temkin', [3 1.5 -0.2]
        'BET', [3 1.2 0.7]
        'Sips', [3 1.5 1.25]
        'Toth', [3 1.5 0.7]
        'Structural-Transition-Adsorption', [1 0.8 3 1.5 5 0.5]
        'Dubinin-Astakhov', [3 1.2 1.5]
        'Klotz', [3 1.8 0.2 6.5]
        'Do-Do', [6 0.15 4 70 3.5 8.2]
    };
    P = [0.01 0.4 0.9; 0.1 0.5 0.78];
    for i = 1:size(models,1)
        name = models{i,1};
        params = models{i,2};
        opt = isotherm_fit_opt(name, 1);
        [G, dqdlogP] = isotherm_derivatives(name, params(:), P);
        reference = isotherm_gradient(opt.fun, params, P);
        verifyEqual(testCase, G, reference, 'AbsTol', 1e-11, 'RelTol', 1e-10, name);
        step = 1e-20;
        dq = imag(opt.fun(params, P.*(1+1i*step))) ./ step;
        verifyEqual(testCase, dqdlogP, dq, 'AbsTol', 1e-11, 'RelTol', 1e-10, name);
    end
end

function testQuadraticPressureUnits(testCase)
    P = [1; 1e3; 1e5; 1e6];
    p = [2 1.5e-5 4e-11];
    scale = [1 1e5 1e10];
    [G, dq] = isotherm_derivatives('Quadratic', p, P);
    [Gbar, dqbar] = isotherm_derivatives('Quadratic', p.*scale, P./1e5);
    verifyEqual(testCase, G, Gbar.*scale, 'RelTol', 1e-12);
    verifyEqual(testCase, dq, dqbar, 'RelTol', 1e-12);
end

function testZeroPressureLimits(testCase)
    models = {'SS-Langmuir-Freundlich','Toth','Sips','Klotz','Do-Do','Dubinin-Astakhov'};
    params = {[2 0.1 0.7],[2 0.1 0.7],[2 0.1 2],[2 1 0.2 3], ...
              [2 0.2 1 100 3 4],[2 1 1.5]};
    for i = 1:numel(models)
        [G, dq] = isotherm_derivatives(models{i}, params{i}, 0);
        verifyEqual(testCase, G, zeros(size(params{i})), models{i});
        verifyEqual(testCase, dq, 0, models{i});
    end
    G = isotherm_derivatives('Dubinin-Astakhov', [2 1 1.5], 1);
    verifyEqual(testCase, G, [1 0 0]);
end

function testKlotzNearSaturation(testCase)
    % At integer n, a finite sum gives the same equation without cancellation.
    P = [0.99999999; 1.00000001];
    n = 8;
    C = 0.2;
    powers = P.^(1:n);
    den = 1 + C.*sum(powers,2);
    q = C.*sum(powers.*(1:n),2)./den;
    slope = C.*sum(powers.*(1:n).^2,2)./den - q.^2;
    [G, dq] = isotherm_derivatives('Klotz', [1 1 C n], P);
    verifyEqual(testCase, G(:,1), q, 'AbsTol', 1e-12);
    verifyEqual(testCase, G(:,2), slope, 'AbsTol', 1e-12);
    verifyEqual(testCase, dq, slope, 'AbsTol', 1e-12);
end

function testDoDoSwitch(testCase)
    P = [0.1; 0.5; 0.9];
    G = isotherm_derivatives('Do-Do', [6 0.15 4 70 4 3], P);
    verifyEqual(testCase, G, zeros(3,6));
    G = isotherm_derivatives('Do-Do', [6 0.15 4 70 4 4], P);
    verifyTrue(testCase, all(isnan(G(:,5:6)), 'all'));
end
