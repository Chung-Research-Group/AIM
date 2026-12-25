function tests = test_confidence_intervals
%TEST_CONFIDENCE_INTERVALS Tests for the fitted isotherms and confidence bands.
    tests = functiontests(localfunctions);
end

function setupOnce(testCase)
    repo_root = fileparts(fileparts(mfilename('fullpath')));
    src_dir = fullfile(repo_root, 'src');
    addpath(src_dir);
    testCase.TestData.src_dir = src_dir;
    testCase.TestData.data_dir = fullfile(repo_root, 'manuscript_data');
end

function teardownOnce(testCase)
    rmpath(testCase.TestData.src_dir);
end

function testDeltaMethodMatchesLinearAnalyticVariance(testCase)
    model = @(params, x) params(1) + params(2) .* x;
    params = [2.0, 0.5];
    covariance = [0.04, -0.012; -0.012, 0.01];
    x = [0; 1; 3];

    ci = delta_method_ci(model, params, covariance, x, 0.05);

    design = [ones(size(x)), x];
    expected_variance = sum((design * covariance) .* design, 2);
    verifyEqual(testCase, ci.standard_error, sqrt(expected_variance), ...
        'RelTol', 2e-6, 'AbsTol', 1e-10);
    verifyEqual(testCase, ci.estimate, model(params, x), 'AbsTol', eps);
    verifyGreaterThan(testCase, ci.upper, ci.estimate);
    verifyLessThan(testCase, ci.lower, ci.estimate);
end

function testOffDiagonalCovarianceChangesBandWidth(testCase)
    model = @(params, x) params(1) + params(2) .* x;
    params = [1.0, 1.0];
    x = 2.0;
    covariance_full = [1.0, -0.45; -0.45, 0.25];
    covariance_diagonal = diag(diag(covariance_full));

    ci_full = delta_method_ci(model, params, covariance_full, x, 0.05);
    ci_diagonal = delta_method_ci(model, params, covariance_diagonal, x, 0.05);

    verifyNotEqual(testCase, ci_full.standard_error, ci_diagonal.standard_error);
    verifyLessThan(testCase, ci_full.standard_error, ci_diagonal.standard_error);
end

function testInvalidCovarianceReturnsUnavailableBand(testCase)
    model = @(params, x) params(1) .* x;
    ci = delta_method_ci(model, 2.0, NaN, [1; 2], 0.05);

    verifyTrue(testCase, all(isnan(ci.lower), 'all'));
    verifyTrue(testCase, all(isnan(ci.upper), 'all'));
    verifyEqual(testCase, ci.estimate, [2; 4]);
end

function testWeightedFitUncertainty(testCase)
    % Weighted residuals must give standard errors in the original units.
    x = linspace(0.1, 2, 20)';
    G = [ones(size(x)), x];
    weights = 1 ./ (1 + x);
    J = -weights .* G;
    residual = weights .* (0.01 .* sin(x));
    resnorm = sum(residual.^2);

    result = calculate_fit_uncertainty(sparse(J), resnorm, weights);
    cov_mat = (resnorm / 18) .* (pinv(J) * pinv(J)');
    prediction_se = sqrt(sum((G * cov_mat) .* G, 2));

    verifyEqual(testCase, result.degrees_of_freedom, 18);
    verifyEqual(testCase, result.jacobian_rank, 2);
    verifyEqual(testCase, result.covariance, cov_mat, 'AbsTol', 1e-14);
    verifyEqual(testCase, result.std_error, sqrt(diag(cov_mat)), 'AbsTol', 1e-13);
    verifyEqual(testCase, result.prediction_se, prediction_se, 'AbsTol', 1e-13);
end

function testUnavailableUncertainty(testCase)
    J = ones(5,2);
    verifyWarning(testCase, @() calculate_fit_uncertainty(J, 1, ones(5,1)), ...
                  'AIM:RankDeficientFit');

    no_dof = verifyWarning(testCase, @() calculate_fit_uncertainty(eye(2), 1, ones(2,1)), ...
                           'AIM:InsufficientDegreesOfFreedom');
    zero_weight = calculate_fit_uncertainty(J, 1, zeros(5,1));
    verifyTrue(testCase, all(isnan(no_dof.std_error)));
    verifyTrue(testCase, all(isnan(zero_weight.prediction_se)));
end

function testInvalidDerivatives(testCase)
    % Equal exponents put Do-Do exactly at the branch switch.
    P = (0.1:0.1:0.9)';
    G = isotherm_derivatives('Do-Do', [6 0.15 4 70 4 4], P);
    fit = verifyWarning(testCase, @() calculate_fit_uncertainty(-G, 1, ones(size(P))), ...
                        'AIM:InvalidJacobian');
    verifyTrue(testCase, all(isnan(fit.covariance), 'all'));
    verifyTrue(testCase, all(isnan(fit.prediction_se)));

    % A singular pressure slope on the prediction grid affects only that row.
    P = [0.5; 0.75; 1];
    opt = isotherm_fit_opt('Dubinin-Astakhov', 1);
    params = [3 2 0.5];
    [G, slope] = isotherm_derivatives(opt.name, params, P);
    model = @(p,x) opt.fun(p(1:3), x .* exp(-p(4)));
    ci = verifyWarning(testCase, @() delta_method_ci(model, [params 0], eye(4), P, [], [G -slope]), ...
                       'AIM:InvalidPredictionGradient');
    verifyEqual(testCase, isfinite(ci.lower), [true;true;false]);
    verifyEqual(testCase, isfinite(ci.upper), [true;true;false]);
end

function testSingleTemperatureFitGuards(testCase)
    P = [1;2];
    q = 3 .* P ./ (1+P);
    fit = verifyWarning(testCase, @() Isotherm_fitting('SS-Langmuir', P, q, [3;1], ...
        [0;0], [10;10], 'Uniform', 'false', '1', {'SS-Langmuir'}, 1, 0), ...
        'AIM:InsufficientDegreesOfFreedom');
    verifyEqual(testCase, fit.fitted_params, [3 1], 'AbsTol', 1e-10);
    verifyTrue(testCase, isnan(fit.RMSE));
    verifyTrue(testCase, all(isnan(fit.CI_lower)));

    verifyError(testCase, @() Isotherm_fitting('SS-Langmuir', [0;P], [0;q], [3;1], ...
        [0;0], [10;10], 'Biased', 'false', '1', {'SS-Langmuir'}, 1, 0), 'AIM:InvalidWeights');
end

function testAutoFitPrefersModelWithResidualDegreesOfFreedom(testCase)
    P = (1:3)';
    q = 3 .* P ./ (1+P);
    fit = Isotherm_fitting('auto', P, q, [3 3;1 1;1 0], zeros(3,2), 10.*ones(3,2), ...
        'Uniform', 'false', '1', {'Sips','SS-Langmuir'}, 1, 0);
    verifyTrue(testCase, isnan(fit.RMSE_all(1)));
    verifyEqual(testCase, fit.name, 'SS-Langmuir');
    verifyTrue(testCase, isfinite(fit.RMSE));
end

function testLangmuirPressureUnits(testCase)
    % The original central difference crossed a pole near 5 bar.
    [P, q] = calf20_data(testCase);
    guess = [2.816954; 7.651471e-4; 3.208099; 4.084298e-6];
    widths = zeros(numel(P), 2);
    units = [1, 1e5];

    for k = 1:2
        scale = units(k);
        pressure = P ./ scale;
        initial_guess = guess .* [1; scale; 1; scale];
        fit = Isotherm_fitting('DS-Langmuir', pressure, q, initial_guess, ...
            zeros(4,1), [100; scale; 100; scale], 'Uniform', 'false', '1', ...
            {'DS-Langmuir'}, 1, 0);

        % Independent check using complex-step derivatives and an SVD.
        G = isotherm_gradient(fit.fun, fit.fitted_params, pressure);
        residual = q - fit.fun(fit.fitted_params, pressure);
        cov_mat = sum(residual.^2) / (numel(q)-4) .* (pinv(G) * pinv(G)');
        expected_se = sqrt(sum((G * cov_mat) .* G, 2));
        widths(:,k) = (fit.CI_upper - fit.CI_lower) ./ 2;
        verifyEqual(testCase, fit.confidence_level, 0.95);
        verifyEqual(testCase, fit.RMSE, norm(residual) / sqrt(78), 'AbsTol', 1e-10);
        verifyEqual(testCase, widths(:,k), 1.95996398454 .* expected_se, 'AbsTol', 1e-9);
    end

    % Separate optimizations can converge to slightly different parameters.
    verifyEqual(testCase, widths(:,1), widths(:,2), 'AbsTol', 2e-6);
    verifyEqual(testCase, widths(P == 5e5,1), 0.02618353, 'AbsTol', 1e-6);
end

function testAutoFitUsesSelectedModelDerivatives(testCase)
    % The selected model uses relative pressure for its analytical gradient.
    P = linspace(0.05, 0.9, 30)' .* 100;
    x = P ./ 100;
    q = 4 .* exp(-(log(1 ./ x) ./ 2).^1.5) + 0.002 .* sin(P);
    models = {'SS-Langmuir', 'Dubinin-Astakhov'};
    fit = Isotherm_fitting('auto', P, q, [4 4;0.01 2;0 1.5], ...
        [0 0;0 1e-5;0 0], [100 100;1 10;0 5], 'Uniform', 'false', 'auto', models, 100, 0);

    verifyEqual(testCase, fit.name, 'Dubinin-Astakhov');
    verifyEqual(testCase, fit.RMSE, min(fit.RMSE_all));
    verifyEqual(testCase, fit.ci_predictor, x);
    G = isotherm_gradient(fit.fun, fit.fitted_params, x);
    verifyEqual(testCase, fit.covariance, fit.RMSE^2 .* (pinv(G) * pinv(G)'), 'RelTol', 1e-10);
end

function testTemkinBandsAtHighPressure(testCase)
    filename = fullfile(testCase.TestData.data_dir, ...
        'Section-8.4-BreakLab NonIsothermal Case Study', 'HeatFit Isotherm Fitting', 'H2_25C.txt');
    data = readmatrix(filename, 'NumHeaderLines', 4);
    P = data(:,1);
    q = data(:,2);
    [~,idx] = min(abs(q - max(q)/2));
    fit = Isotherm_fitting('Temkin', P, q, [1.2*max(q);1/P(idx);0], ...
        [0;0;-10], [30*max(q);Inf;10], 'Biased', 'false', '1', {'Temkin'}, 1, 0);

    % In Pa the solver's finite differences used to change widths by 17%.
    w = mean(q)./q;
    G = isotherm_gradient(fit.fun, fit.fitted_params, P);
    [U,~,~] = svd(w.*G, 'econ');
    expected_se = fit.RMSE .* vecnorm(U,2,2) ./ w;
    verifyEqual(testCase, fit.prediction_se, expected_se, 'RelTol', 1e-8);
end

function testClausiusClapeyronBands(testCase)
    T = [273, 298, 323];
    [P, q] = heatfit_data(testCase, T);
    [dH, ~, theta, ~, fit] = Isotherm_fitting_diffT('SS-Langmuir', P, q, T, 2, ...
        [6;0.0002;-35000;1], [0;0;-1e5;0], [100;1;1e4;1000], '1', 'Uniform', ...
        false, false, {'SS-Langmuir'}, 0);

    % The point fit still uses empirical theta, even when the plotted theta differs.
    residual = q - fit.fun(fit.fitted_params, P .* theta);
    verifyEqual(testCase, fit.RMSE, norm(residual, 'fro') / sqrt(numel(q)-2), 'AbsTol', 1e-10);
    verifyEqual(testCase, dH, -40311.9935, 'AbsTol', 0.1);
    verifyEqual(testCase, (fit.dH_upper-fit.dH_lower)/2000, 10.18430, 'AbsTol', 1e-4);
    check_langmuir_covariance(testCase, fit, P, q, T, 2);
end

function testTwoTemperatureHeatWithMissingRows(testCase)
    % A single empirical multiplier can be fitted exactly even with noisy loadings.
    T = [298 323 333];
    P = repmat(linspace(0.1, 4, 24)', 1, 3);
    x = P .* exp(20000 / 8.3144 .* (1./T - 1/298));
    q = 3 .* x ./ (1+x) .* (1 + 0.01 .* sin(5 .* P));
    P(4,1) = NaN;
    q(7,2) = NaN;
    q(:,3) = NaN;
    [~, rmse, theta, ~, fit] = Isotherm_fitting_diffT('SS-Langmuir', P, q, T, 1, ...
        [3;1;-18000;1], [0;0;-1e5;0], [100;100;0;1000], '1', 'Biased', ...
        false, false, {'SS-Langmuir'}, 0);
    verifyTrue(testCase, isnan(theta(3)));
    verifyLessThan(testCase, rmse, 1e-7);
    verifyGreaterThan(testCase, fit.dH_std_error, 1);
    check_langmuir_covariance(testCase, fit, P, q, T, 1);
end

function check_langmuir_covariance(testCase, fit, P, q, T, ref)
    % Independent dense SVD calculation. Perturb each normalized observation
    % in turn, retaining the effect of the same data on all four fits.
    valid = isfinite(P) & isfinite(q);
    [~, series] = find(valid);
    N = nnz(valid);
    a = (1 ./ T - 1 / T(ref)) ./ 8.3144;
    theta = exp(-fit.dH .* a);
    x = P .* theta;
    x = x(valid);
    m = fit.fitted_params(1);
    b = fit.fitted_params(2);
    G = [b .* x ./ (1+b.*x), m .* x ./ (1+b.*x).^2];
    predicted = m .* G(:,1);
    S = eye(N);
    if strcmp(fit.weight_assignment, 'Biased')
        S = diag(predicted);
    end
    rows = series == ref;
    I = eye(N);
    Dr = pinv(S(rows,rows) \ G(rows,:)) * I(rows,:);
    U = zeros(N, numel(T));
    Dt = zeros(numel(T), N);
    for k = find(any(valid, 1) & T ~= T(ref))
        rows = series == k;
        U(rows,k) = m .* b .* P(valid(:,k),k) ./ (1+b.*x(rows)).^2;
        Dt(k,:) = pinv(U(rows,k)) * (S(rows,:) - G(rows,:) * Dr);
    end
    slope = -a(:) .* theta(:);
    slope(~any(valid, 1)) = 0;
    D = [pinv(S \ G) * (S \ (S - U*Dt)); pinv(slope) * Dt];
    B = [G, U*slope];
    Z = [S \ B, D'];
    Z = Z ./ vecnorm(Z);
    projection = eye(N) - Z * pinv(Z);
    dof = round(trace(projection));
    noise = projection * (S \ (q(valid) - predicted));
    cov_mat = (noise' * noise / dof) .* (D * D');
    se = sqrt(sum((B * cov_mat) .* B, 2));

    verifyEqual(testCase, fit.degrees_of_freedom, dof);
    verifyEqual(testCase, fit.joint_covariance, cov_mat, 'RelTol', 1e-7, 'AbsTol', 1e-14);
    verifyEqual(testCase, fit.covariance, fit.joint_covariance(1:2,1:2));
    verifyEqual(testCase, fit.std_error, sqrt(diag(fit.covariance)));
    verifyEqual(testCase, fit.dH_std_error, sqrt(cov_mat(3,3)), 'RelTol', 1e-8);
    verifyGreaterThan(testCase, norm(cov_mat(1:2,3)), 0);
    verifyEqual(testCase, fit.prediction_se(valid), se, 'AbsTol', 1e-9);
    verifyEqual(testCase, fit.CI_lower(valid), predicted - 1.95996398454 .* se, 'AbsTol', 1e-9);
    verifyEqual(testCase, fit.CI_upper(valid), predicted + 1.95996398454 .* se, 'AbsTol', 1e-9);
    verifyTrue(testCase, all(isnan(fit.CI_lower(~valid)) & isnan(fit.CI_upper(~valid))));
end

function testHeatFitRankDeficientReference(testCase)
    % Only the reference has repeated pressure. The pooled Jacobian has rank two.
    T = [273 298 323];
    P = repmat((1:6)' ./ 3, 1, 3);
    P(:,2) = 1;
    q = 3 .* P ./ (1+P);
    run_fit = @() Isotherm_fitting_diffT('SS-Langmuir', P, q, T, 2, ...
        [3;1;0;1], [0;0;-1e5;0], [100;100;1e4;1000], '1', 'Uniform', ...
        false, false, {'SS-Langmuir'}, 0);
    [dH, ~, ~, ~, fit] = verifyWarning(testCase, run_fit, {'AIM:RankDeficientFit','AIM:RankDeficientFit'});
    verifyEqual(testCase, fit.jacobian_rank, 2);
    verifyTrue(testCase, isfinite(dH));
    verifyEqual(testCase, fit.fun(fit.fitted_params, fit.ci_predictor), q, 'AbsTol', 1e-10);
    verifyTrue(testCase, all(isnan(fit.joint_covariance), 'all'));
    verifyTrue(testCase, all(isnan(fit.CI_lower) & isnan(fit.CI_upper), 'all'));
    verifyTrue(testCase, all(isnan([fit.dH_std_error fit.dH_lower fit.dH_upper])));
end

function testHeatFitActiveBound(testCase)
    T = [273 298 323];
    P = repmat(linspace(0.1, 3, 15)', 1, 3);
    x = P .* exp(20000 / 8.3144 .* (1./T - 1/298));
    q = 3 .* x ./ (1+x);
    run_fit = @() Isotherm_fitting_diffT('SS-Langmuir', P, q, T, 2, ...
        [3;1;-4000;1], [0;0;-5000;0], [100;100;0;1000], '1', 'Uniform', ...
        false, false, {'SS-Langmuir'}, 0);
    [dH, ~, ~, ~, fit] = verifyWarning(testCase, run_fit, 'AIM:ActiveBound');
    verifyEqual(testCase, dH, -5000, 'AbsTol', 0.005);
    verifyTrue(testCase, all(isfinite(fit.fitted_params)));
    verifyTrue(testCase, all(isnan(fit.covariance), 'all'));
    verifyTrue(testCase, all(isnan(fit.std_error)) && isnan(fit.dH_std_error));
    verifyTrue(testCase, all(isnan(fit.prediction_se), 'all'));
end

function testHeatFitStageChecks(testCase)
    % The pooled fit starts with finite conditional errors. They should never
    % be used as a fallback for an unavailable joint uncertainty.
    T = [298 323];
    P = repmat(linspace(0.1, 3, 16)', 1, 2);
    q = 3 .* P ./ (1+P) + 0.01 .* sin(3 .* P);
    lb = [0;0;-1e5;0];
    ub = [100;100;1e4;1000];
    fit = Isotherm_fitting('SS-Langmuir', P, q, [3;1], lb, ub, ...
        'Uniform', 'false', '1', {'SS-Langmuir'}, 1, 0);
    fit.dH = 0;
    fit.T_ref = T(1);
    verifyTrue(testCase, all(isfinite(fit.prediction_se)));
    run = @(ref, upper) calculate_heatfit_uncertainty(fit, ref, P, q, T, 1, [1 1], lb, upper);
    incomplete = verifyWarning(testCase, @() run(rmfield(fit,'jacobian_rank'), ub), 'AIM:InvalidStage');
    verifyTrue(testCase, all(isnan(incomplete.CI_lower), 'all'));
    verifyTrue(testCase, all(isnan(incomplete.joint_covariance), 'all'));

    % An interval crossing a bound is flagged and kept at its computed width.
    ub(3) = 1;
    crosses = verifyWarning(testCase, @() run(fit, ub), 'AIM:HeatLimitCrossesBound');
    verifyTrue(testCase, crosses.heat_limit_crosses_bound);
    verifyGreaterThan(testCase, crosses.dH_upper, ub(3));
    verifyEqual(testCase, crosses.dH_upper, -crosses.dH_lower);
    verifyTrue(testCase, all(isfinite(crosses.prediction_se), 'all'));
end

function testVirialWithoutHeatCoefficients(testCase)
    T = [298 323];
    P = repmat((1:8)', 1, 2);
    q = 3 .* P ./ (1+P);
    [dH, dH_inf, fit] = verifyWarning(testCase, @() Virial_fitting(P, q, T, ...
        [1;2], -1e5.*ones(2,1), 1e5.*ones(2,1), 0, 'Uniform', 'false', false, 0), ...
        'AIM:NoHeatCoefficients');
    verifyTrue(testCase, all(isnan([dH; dH_inf; fit.dH_inf_std_error])));
    verifyTrue(testCase, all(isfinite(fit.CI_lower) & isfinite(fit.CI_upper), 'all'));
end

function testVirialHeatNeedsIdentifiableCoefficients(testCase)
    T = [273 323];
    q = ones(6,2);
    P = q .* exp(-500 ./ T + 2);
    % Constant loading makes the first two columns of the Jacobian equal.
    [dH, dH_inf, fit] = verifyWarning(testCase, @() Virial_fitting(P, q, T, ...
        [-500;0;2], -1e5.*ones(3,1), 1e5.*ones(3,1), 2, 'Uniform', 'false', false, 0), ...
        'AIM:RankDeficientFit');
    verifyEqual(testCase, fit.jacobian_rank, 2);
    verifyTrue(testCase, all(isnan([dH; dH_inf])));

    % Two temperatures can determine two coefficients but leave no variance estimate.
    [dH, dH_inf, fit] = verifyWarning(testCase, @() Virial_fitting(P(1,:), q(1,:), T, ...
        [-500;2], -1e5.*ones(2,1), 1e5.*ones(2,1), 1, 'Uniform', 'false', false, 0), ...
        'AIM:InsufficientDegreesOfFreedom');
    verifyTrue(testCase, all(isfinite([dH; dH_inf])));
    verifyTrue(testCase, all(isnan([fit.RMSE; fit.dH_lower; fit.dH_upper])));
end

function testVirialBandsAndMissingRows(testCase)
    T = [273, 298, 323];
    [P, q] = heatfit_data(testCase, T);
    P(1,1) = NaN;
    q(2,2) = 0;
    q(3,3) = NaN;
    valid = isfinite(P) & isfinite(q) & q > 0;
    [~, ~, fit] = Virial_fitting(P, q, T, [-5260.627;327.6345;23.526061], ...
        -1e5.*ones(3,1), 1e5.*ones(3,1), 2, 'Uniform', 'false', false, 0);

    temperatures = repmat(T, size(P,1), 1);
    x = q(valid);
    t = temperatures(valid);
    G = [1./t, x./t, ones(size(x))];
    log_pressure = log(x) + G * fit.fitted_params(:);
    residual = log(P(valid)) - log_pressure;
    cov_mat = sum(residual.^2) / (numel(x)-3) .* (pinv(G) * pinv(G)');
    margin = 1.95996398454 .* sqrt(sum((G * cov_mat) .* G, 2));
    verifyEqual(testCase, fit.CI_lower(valid), exp(log_pressure-margin), 'RelTol', 1e-9);
    verifyEqual(testCase, fit.CI_upper(valid), exp(log_pressure+margin), 'RelTol', 1e-9);
    verifyTrue(testCase, all(isnan(fit.CI_lower(~valid))));
    verifyEqual(testCase, fit.dH_loading, x);

    G_heat = 8.314 .* [ones(size(x)), x, zeros(size(x))];
    margin = 1.95996398454 .* sqrt(sum((G_heat * cov_mat) .* G_heat, 2));
    verifyEqual(testCase, fit.dH_upper, fit.dH + margin, 'AbsTol', 1e-6);
    verifyEqual(testCase, fit.dH_lower, fit.dH - margin, 'AbsTol', 1e-6);
end

function [P, q] = calf20_data(testCase)
    filename = fullfile(testCase.TestData.data_dir, 'Section-8.1-Isofit Case Study', ...
                        'CALF_20_CO2_298K.csv');
    data = readmatrix(filename, 'NumHeaderLines', 4);
    P = data(:,1);
    q = data(:,2);
end

function [P, q] = heatfit_data(testCase, T)
    for k = 1:numel(T)
        filename = fullfile(testCase.TestData.data_dir, 'Section-8.3-Heatfit Case Study', ...
                            sprintf('CALF_20_CO2_%dK.csv', T(k)));
        data = readmatrix(filename);
        if k == 1
            P = zeros(size(data,1), numel(T));
            q = zeros(size(P));
        end
        P(:,k) = data(:,1);
        q(:,k) = data(:,2);
    end
end

function testIsothermCovarianceReconstructionUsesStoredStandardErrors(testCase)
    pressure = linspace(0.1, 2.0, 20)';
    model = @(params, x) params(1) + params(2) .* x;
    params = [1.2, 0.8];
    loading = model(params, pressure) + 0.01 .* sin((1:numel(pressure))');

    design = [ones(size(pressure)), pressure];
    residual = loading - model(params, pressure);
    dof = numel(loading) - numel(params);
    expected_covariance = (sum(residual.^2) ./ dof) .* pinv(design.' * design);

    fit_struct = struct( ...
        'fun', model, ...
        'fitted_params', params, ...
        'std_error', sqrt(diag(expected_covariance)), ...
        'p_sat', false);

    uncertainty = reconstruct_isotherm_covariance( ...
        fit_struct, pressure, loading, 1.0);

    verifyEqual(testCase, uncertainty.weighting, 'Uniform');
    verifyTrue(testCase, uncertainty.identifiable);
    verifyEqual(testCase, uncertainty.covariance, expected_covariance, ...
        'RelTol', 5e-6, 'AbsTol', 1e-12);
end

function testVirialCovarianceReconstruction(testCase)
    loading = linspace(0.1, 2.0, 12)';
    temperatures = [280, 320];
    params = [0.7, -0.15, 90.0];
    num_a = 2;
    virial_fun = @(candidate, q, T, number_a) ...
        polyval(flip(candidate(1:number_a)), q) + candidate(3) ./ T;

    pressure = NaN(numel(loading), numel(temperatures));
    loading_matrix = repmat(loading, 1, numel(temperatures));
    observed_log_pressure = [];
    design = [];
    for idx = 1:numel(temperatures)
        log_pressure = virial_fun(params, loading, ...
            repmat(temperatures(idx), size(loading)), num_a) + ...
            0.002 .* cos((1:numel(loading))' + idx);
        pressure(:, idx) = exp(log_pressure);
        observed_log_pressure = [observed_log_pressure; log_pressure]; %#ok<AGROW>
        design = [design; ones(size(loading)), loading, ...
            repmat(1 ./ temperatures(idx), size(loading))]; %#ok<AGROW>
    end

    prediction = design * params(:);
    residual = observed_log_pressure - prediction;
    dof = numel(residual) - numel(params);
    expected_covariance = (sum(residual.^2) ./ dof) .* pinv(design.' * design);

    fit_struct = struct( ...
        'fun', virial_fun, ...
        'fitted_params', params, ...
        'std_error', sqrt(diag(expected_covariance)));

    uncertainty = reconstruct_virial_covariance( ...
        fit_struct, pressure, loading_matrix, temperatures, num_a);

    verifyEqual(testCase, uncertainty.weighting, 'Uniform');
    verifyTrue(testCase, uncertainty.identifiable);
    verifyEqual(testCase, uncertainty.covariance, expected_covariance, ...
        'RelTol', 2e-5, 'AbsTol', 1e-11);
end
