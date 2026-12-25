function [fit, theta_pred] = calculate_heatfit_uncertainty(fit, reference_fit, pressure_data, loading_data, ...
                                                          T_array, ID_T_ref, theta_iso_array, lb, ub)
    %% Confidence limits for the Clausius-Clapeyron fit
    % The reference fit, pressure multipliers, heat and pooled fit all use
    % the same loading measurements. Keep their sensitivities in data order.
    R = 8.3144;
    dH = fit.dH;
    params = fit.fitted_params;
    num_params = numel(params);
    T_array = T_array(:).';
    delta_T = 1 ./ T_array - 1 / fit.T_ref;
    theta_pred = exp(-dH / R .* delta_T);
    theta_pred(T_array == fit.T_ref) = 1;
    fit.ci_predictor = pressure_data .* theta_pred;

    valid = isfinite(pressure_data) & isfinite(loading_data);
    other = any(valid, 1) & T_array ~= fit.T_ref;
    fit.joint_covariance = NaN(num_params + 1);
    fit.dH_std_error = NaN;
    fit.dH_lower = NaN;
    fit.dH_upper = NaN;
    fit.heat_limit_crosses_bound = false;

    % With one measured temperature the pooled loading fit is already complete.
    % Restore its original rows, including any missing observations.
    blank = NaN(size(pressure_data));
    if ~any(other)
        fit.joint_covariance(1:num_params, 1:num_params) = fit.covariance;
        band = blank;
        band(valid) = fit.prediction_se;
        fit.prediction_se = band;
        band(valid) = fit.CI_lower;
        fit.CI_lower = band;
        band(valid) = fit.CI_upper;
        fit.CI_upper = band;
        return
    end

    % The pooled fit alone treats the measured multipliers as exact. Clear
    % its conditional errors before checking the joint calculation.
    fit.covariance = NaN(num_params);
    fit.std_error = NaN(num_params, 1);
    fit.degrees_of_freedom = NaN;
    fit.prediction_se = blank;
    fit.CI_lower = blank;
    fit.CI_upper = blank;

    %% Check the actual reference and pooled fits before linearizing
    lb = lb(:);
    ub = ub(:);
    if ~isfield(fit, 'jacobian_rank') || ~all(isfield(reference_fit, {'jacobian_rank', 'fitted_params'})) || ...
            numel(reference_fit.fitted_params) ~= num_params || numel(theta_iso_array) ~= numel(T_array) || ...
            numel(lb) ~= num_params + 2 || numel(ub) ~= num_params + 2 || any(isnan(lb) | isnan(ub) | lb > ub)
        warning('AIM:InvalidStage', 'Incomplete fit information or inconsistent HeatFit bounds.')
        return
    end
    ranks = [reference_fit.jacobian_rank, fit.jacobian_rank];
    if numel(ranks) ~= 2 || any(~isfinite(ranks))
        warning('AIM:InvalidJacobian', 'A fitted Jacobian rank is unavailable. HeatFit limits are unavailable.')
        return
    elseif any(ranks < num_params)
        warning('AIM:RankDeficientFit', 'The reference or pooled fit is rank deficient. HeatFit limits are unavailable.')
        return
    end
    if ~isreal(dH) || ~isfinite(dH) || any(~isfinite(theta_pred(other)) | theta_pred(other) <= 0)
        warning('AIM:InvalidHeat', 'The fitted heat or predicted pressure multiplier is invalid.')
        return
    end
    theta = theta_iso_array(other);
    values = [params(:); reference_fit.fitted_params(:); theta(:)];
    if ~isreal(values) || any(~isfinite(values))
        warning('AIM:InvalidStage', 'A loading parameter or fitted pressure multiplier is invalid.')
        return
    end
    if on_bound(params, reference_fit.fitted_params, dH, theta, lb, ub)
        warning('AIM:ActiveBound', 'A parameter, heat or pressure multiplier is on a bound. HeatFit limits are unavailable.')
        return
    end

    %% Loading derivatives on the displayed pressure grid
    [~, series] = find(valid);
    series = series(:);
    N = numel(series);
    pressure = pressure_data(valid);
    loading = loading_data(valid);
    x = fit.ci_predictor(valid);
    loading_pred = fit.fun(params, x(:));
    if ~isreal(loading_pred) || any(~isfinite(loading_pred))
        warning('AIM:InvalidPrediction', 'The model gives nonfinite or complex loadings at the fitted heat.')
        return
    end
    [G, dqdlogP] = isotherm_derivatives(fit.name, params, x(:));

    % Uniform errors have constant SD. For biased weights the assumed SD
    % is proportional to the fitted loading at the linearization point.
    scale = ones(N, 1);
    if strcmpi(fit.weight_assignment, 'Biased')
        if any(loading <= 0) || any(loading_pred <= 0)
            warning('AIM:InvalidWeights', 'Relative errors require positive measured and fitted loadings.')
            return
        end
        scale = loading_pred;
    end
    residual = (loading(:) - loading_pred) ./ scale;
    A = G ./ scale;
    if ~isreal(A) || any(~isfinite(A), 'all') || any(~isfinite(residual))
        warning('AIM:InvalidJacobian', 'The scaled loading derivatives or residuals are invalid.')
        return
    end

    %% Reference parameters and pressure multipliers
    % Each column of D_ref corresponds to one normalized measurement error.
    ref = series == ID_T_ref;
    L_ref = least_squares_map(A(ref, :));
    if isempty(L_ref)
        return
    end
    D_ref = zeros(num_params, N);
    D_ref(:, ref) = L_ref;
    U = zeros(N, numel(T_array));
    D_theta = zeros(numel(T_array), N);
    for k = find(other)
        rows = series == k;
        u = dqdlogP(rows) ./ theta_pred(k);
        length_u = norm(u);
        if ~isreal(u) || ~isfinite(length_u) || length_u == 0
            warning('AIM:InvalidMultiplierDerivative', 'A pressure multiplier has zero or invalid loading sensitivity.')
            return
        end
        U(rows, k) = u;
        % The multiplier fit is unweighted. It depends on the reference
        % parameters and on the measurements in its own temperature column.
        L_theta = (u.' / length_u) / length_u;
        D_theta(k, :) = -(L_theta * G(rows, :)) * D_ref;
        D_theta(k, rows) = L_theta .* scale(rows).';
    end

    %% Heat and pooled loading parameters
    dtheta_dH = zeros(numel(T_array), 1);
    dtheta_dH(other) = -theta_pred(other) .* (delta_T(other) ./ R);
    heat_sensitivity = norm(dtheta_dH);
    if ~isfinite(heat_sensitivity) || heat_sensitivity == 0
        warning('AIM:InvalidHeatDerivative', 'The heat sensitivity is zero or nonfinite.')
        return
    end
    D_heat = dtheta_dH(other) \ D_theta(other, :);
    L = least_squares_map(A);
    if isempty(L)
        return
    end
    D_params = L - (L * (U ./ scale)) * D_theta;
    D = [D_params; D_heat];
    gradient = [G, U * dtheta_dH];

    %% Estimate noise from residuals independent of the fitted quantities
    % Project out both the curve derivatives and the parameter sensitivities.
    % Their columns can overlap, so count only independent directions.
    basis = [gradient ./ scale, D.'];
    lengths = vecnorm(basis);
    if any(~isfinite(lengths) | lengths == 0)
        warning('AIM:InvalidJacobian', 'The joint sensitivity has a zero or nonfinite column.')
        return
    end
    Q = orth(basis ./ lengths);
    dof = N - size(Q, 2);
    fit.degrees_of_freedom = dof;
    if dof <= 0
        warning('AIM:InsufficientDegreesOfFreedom', 'No independent residuals remain for the HeatFit variance.')
        return
    end
    noise = residual - Q * (Q.' * residual);
    MSE = sum(noise.^2) / dof;
    covariance = MSE .* (D * D.');
    if any(~isfinite(covariance), 'all')
        warning('AIM:InvalidCovariance', 'The joint HeatFit covariance is nonfinite.')
        return
    end

    %% Pointwise limits including parameter and heat cross-covariances
    fit.joint_covariance = covariance;
    fit.covariance = covariance(1:num_params, 1:num_params);
    fit.std_error = sqrt(diag(fit.covariance));
    fit.dH_std_error = sqrt(covariance(end, end));
    [fit.dH_lower, fit.dH_upper] = confidence_limits(dH, fit.dH_std_error);
    fit.heat_limit_crosses_bound = fit.dH_lower < lb(end-1) || fit.dH_upper > ub(end-1);
    if fit.heat_limit_crosses_bound
        warning('AIM:HeatLimitCrossesBound', 'The heat interval crosses a fitted bound. Check the temperature range and bounds.')
    end

    delta = reshape(delta_T(series), [], 1);
    model_fun = @(p, P) fit.fun(p(1:end-1), P .* exp(-p(end) / R .* delta));
    ci = delta_method_ci(model_fun, [params(:); dH], covariance, pressure(:), [], gradient);
    fit.prediction_se(valid) = ci.standard_error;
    fit.CI_lower(valid) = ci.lower;
    fit.CI_upper(valid) = ci.upper;
end

function L = least_squares_map(A)
    % Scale columns before QR so capacity and affinity use comparable units.
    L = [];
    scale = vecnorm(A);
    scale(scale == 0) = 1;
    [Q, R] = qr(A ./ scale, 0);
    if rank(R) < size(A, 2)
        warning('AIM:RankDeficientFit', 'The loading Jacobian at the fitted mean is rank deficient.')
    elseif rcond(R) < sqrt(eps)
        warning('AIM:IllConditionedFit', 'The loading Jacobian at the fitted mean is poorly conditioned.')
    else
        L = (R \ Q.') ./ scale.';
    end
end

function active = on_bound(params, ref_params, dH, theta, lb, ub)
    % Bounds are ordered as model parameters, heat, then pressure multiplier.
    % Compare each endpoint on its own scale to allow for small affinities.
    values = [params(:), ref_params(:)];
    active = any(at_limit(values, lb(1:end-2), ub(1:end-2)), 'all') || ...
             any(at_limit(theta, lb(end), ub(end)));
    if isfinite(lb(end-1)) && isfinite(ub(end-1))
        tolerance = 1e-6 * (ub(end-1) - lb(end-1));
        active = active || dH - lb(end-1) <= tolerance || ub(end-1) - dH <= tolerance;
    else
        active = active || at_limit(dH, lb(end-1), ub(end-1));
    end
end

function active = at_limit(value, lb, ub)
    active = (isfinite(lb) & value - lb <= 1e-6 .* abs(lb)) | ...
             (isfinite(ub) & ub - value <= 1e-6 .* abs(ub));
end
