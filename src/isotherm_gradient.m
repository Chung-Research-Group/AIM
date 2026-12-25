function G = isotherm_gradient(model_fun, params, pressure)
    %% Complex-step derivatives for generic delta_method_ci function handles
    % The model must support complex perturbations of its parameters.
    % A complex step leaves the real parameter inside its fitting bounds.
    G = NaN(numel(pressure), numel(params));
    step = 1e-20;
    for j = 1:numel(params)
        trial = params;
        trial(j) = trial(j) + 1i * step;
        try
            loading = model_fun(trial, pressure);
        catch
            % A model may reject a trial. Keep the estimate without a band.
            return
        end
        if numel(loading) ~= numel(pressure) || any(isinf(loading), 'all')
            return
        end
        G(:,j) = imag(loading(:)) ./ step;
        G(~isfinite(loading(:)),j) = NaN;
    end
end
