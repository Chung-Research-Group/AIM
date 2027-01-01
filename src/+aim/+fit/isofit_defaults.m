function [values, needs_p0] = isofit_defaults(models, data)
%ISOFIT_DEFAULTS Initial guesses and bounds in the fitter's parameter order.
    values = cell(size(models));
    needs_p0 = false(size(models));
    for i = 1:numel(models)
        if isempty(data)
            opt = isotherm_fit_opt(models{i}, 1);
        else
            opt = isotherm_fit_opt(models{i}, data(:,2), data(:,1));
        end
        values{i} = [opt.guess(:), opt.lb(:), opt.ub(:)];
        needs_p0(i) = opt.p_sat;
    end
end
