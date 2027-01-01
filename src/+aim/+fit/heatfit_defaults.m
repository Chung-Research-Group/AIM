function values = heatfit_defaults(models,q,num_a,num_b)
%HEATFIT_DEFAULTS Use all measured uptakes to initialize the loading models.
    values = cell(size(models));
    for i = 1:numel(models)
        switch models{i}
            case 'Heat and multiplier'
                values{i} = [0 -1e5 0; 1 0 1000];
            case 'Virial'
                values{i} = repmat([0 -Inf Inf],num_a+num_b,1);
            otherwise
                opt = isotherm_fit_opt(models{i},q(isfinite(q)));
                values{i} = [opt.guess(:),opt.lb(:),opt.ub(:)];
        end
    end
end
