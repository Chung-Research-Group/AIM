function result = predict_mixture(method,params,pressure,y,temperature,names)
%PREDICT_MIXTURE Run the same isothermal mixture calculation for both interfaces.
    n = numel(y);
    if strcmp(method,'IAST')
        feed = repmat(y,numel(pressure),1);
        [q,evaluated] = IAST_func_mix_pred_app_NR(n,params,pressure,feed,temperature);
    elseif ismember(method,{'EDSL','Extended Langmuir'}) && all(params(1,:)<=2)
        q = EDSL_func_mix_pred_app(n,params,pressure,y,temperature);
        evaluated = pressure .* y;
    else
        error('AIM:InvalidMixture','Select IAST, or use Langmuir models for Extended Langmuir.')
    end
    total = sum(q,2);
    if ~isreal(q) || any(~isfinite(q) | q<0,'all') || any(~isfinite(total) | total<=0)
        error('AIM:InvalidMixture','Check pressure and isotherms. Total uptake must be real, finite and positive.')
    end
    result.pressure = pressure;
    result.loading = q;
    result.fractions = q ./ total;
    result.names = names;
    result.composition = y;
    result.component_pressures = evaluated;
end
