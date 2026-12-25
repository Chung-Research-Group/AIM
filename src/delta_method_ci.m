function ci = delta_method_ci(model_fun, fitted_params, covariance, predictor, alpha, G)
    %% Pointwise confidence limits at inputs different from the fitting grid
    if nargin < 5
        alpha = [];
    end

    params = fitted_params(:).';
    num_params = numel(params);
    estimate = model_fun(params, predictor);
    ci.estimate = estimate;
    ci.standard_error = NaN(size(estimate));
    ci.method = 'Delta method (asymptotic pointwise)';

    % Propagate all parameter covariances through the prediction gradient.
    if isequal(size(covariance), [num_params, num_params]) && ...
            all(isfinite(covariance), 'all') && isreal(estimate)
        % Generic callers can still supply a model function alone.
        if nargin < 6
            G = isotherm_gradient(model_fun, params, predictor);
        end
        % Skip missing observations and warn only for affected predictions.
        invalid = any(~isfinite(G) | imag(G) ~= 0, 2);
        if any(invalid & isfinite(estimate(:)))
            warning('AIM:InvalidPredictionGradient', ...
                    'Nonfinite or complex derivatives prevent confidence limits at some prediction points.');
        end
        variance = sum((G * covariance) .* G, 2);
        variance(invalid | variance < 0 | ~isfinite(variance)) = NaN;
        ci.standard_error = reshape(sqrt(variance), size(estimate));
    end

    [ci.lower, ci.upper, ci.confidence_level] = confidence_limits(estimate, ci.standard_error, alpha);
end
