function [result,prediction] = run_mixpred_case(result,settings,job,logfile)
%RUN_MIXPRED_CASE Track the actual pure-component pressure range for each gas.
    data = settings.data;
    p = data.pressure;
    if strcmp(p.spacing,'linear')
        pressure = linspace(p.start_Pa,p.end_Pa,p.points)';
    else
        pressure = logspace(log10(p.start_Pa),log10(p.end_Pa),p.points)';
    end
    pressure([1 end]) = [p.start_Pa,p.end_Pa];
    if any(diff(pressure)<=0)
        error('AIM:InvalidGrid','Pressure points must be distinguishable at machine precision.')
    end
    names = {data.components.name};
    prediction = aim.predict_mixture(settings.method,job.params,pressure,data.composition,data.temperature_K,names);
    info.points = numel(pressure);
    info.pressure_range_Pa = pressure([1 end])';
    info.max_closure_error = max(abs(sum(prediction.fractions,2)-1));
    if info.max_closure_error > 1e-10
        error('AIM:InvalidMixture','The adsorbed fractions do not sum to one.')
    end
    for k = 1:numel(names)
        evaluated = prediction.component_pressures(:,k);
        component = data.components(k);
        info.coverage(k).name = names{k};
        info.coverage(k).evaluated_Pa = [min(evaluated) max(evaluated)];
        info.coverage(k).outside_points = [];
        if data.composition(k)==0
            continue
        end
        if any(~isfinite(evaluated) | evaluated<=0) || ...
                (strcmp(component.model,'BET') && any(component.parameters.c*evaluated>=1))
            error('AIM:InvalidPressure','Check the pure-component pressure domain of %s.',names{k})
        end
        range = component.pressure_range_Pa;
        if ~isempty(range)
            count = nnz(evaluated<range(1) | evaluated>range(2));
            info.coverage(k).outside_points = count;
            if count
                result.warnings{end+1} = sprintf('%s extrapolates at %d of %d pressure points.',names{k},count,info.points);
            end
        end
    end
    result.mixture = info;
    fprintf(logfile,'%s at %.17g K, %d pressure points\n',settings.method,data.temperature_K,info.points);
    for k = 1:numel(result.warnings)
        fprintf(logfile,'%s\n',result.warnings{k});
    end
    if ismember('mixture',settings.outputs)
        result.files.mixture = 'mixture.csv';
        headers = [{'Pressure (Pa)'},strcat(names,' (mol/kg)'),strcat('x_',names)];
        values = [pressure prediction.loading prediction.fractions];
        aim.io.write_table(fullfile(result.run_directory,result.files.mixture),values,headers)
    end
    if ismember('blmix',settings.outputs)
        result.files.blmix = 'mixture.blmix';
        aim.io.write_blmix(fullfile(result.run_directory,result.files.blmix),prediction,true(size(names)))
    end
    result.status = 'completed';
end
