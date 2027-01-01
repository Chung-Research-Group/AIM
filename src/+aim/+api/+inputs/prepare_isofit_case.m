function [settings,job,review] = prepare_isofit_case(request,job,review,check)
    %PREPARE_ISOFIT_CASE Resolve models and pressure normalization before fitting.
    import aim.api.CaseInput
    check.field = 'request';
    CaseInput.fields(request,{'schema_version','module','data','models'}, ...
        {'solver','parameters','outputs'},check.field)
    check.field = 'models';
    models = aim.isotherm_models('IsoFit');
    settings.models = CaseInput.choices(request.models,[models {'Auto'}],check.field);
    auto = ismember('Auto',settings.models);
    if auto && numel(settings.models) > 1
        error('AIM:InvalidModels','Use Auto alone or list the individual models to retain.')
    elseif ~auto
        models = settings.models;
    end
    check.field = 'outputs';
    outputs = {'parameters','residuals','pointwise_ci','bliso'};
    settings.outputs = CaseInput.outputs(request,outputs);

    check.field = 'solver';
    [solver,job.algorithm,starts] = case_solver(CaseInput.option(request,check.field,struct()),auto);
    settings.solver = solver;
    check.field = 'data';
    CaseInput.fields(request.data,{'file','pressure_basis'}, ...
        {'pressure_unit','uptake_unit','temperature_K','saturation_pressure','columns','component','adsorbent'},check.field)
    [data,meta] = read_fit_series(request.data,job.root,check);
    job.data = data;
    relative = strcmp(meta.pressure_basis,'relative');
    check.field = 'data.saturation_pressure';
    if relative
        if ~isempty(meta.saturation_pressure) && meta.saturation_pressure ~= 1
            error('AIM:InvalidSaturationPressure','Data already expressed as P/P0 require a normalization factor of 1.')
        end
        meta.normalization_factor = 1;
        meta.pressure_source = 'Relative pressure';
    else
        meta.normalization_factor = meta.saturation_pressure;
        meta.pressure_source = 'Imported';
        if isfield(request.data,'saturation_pressure')
            meta.pressure_source = 'Case';
        elseif isempty(meta.saturation_pressure)
            meta.pressure_source = 'Unspecified';
        end
    end
    [issue,meta.relative_range] = aim.fit.check_isofit_pressure(data(:,1),meta.normalization_factor);
    if ~isempty(meta.normalization_factor) && ~isempty(issue)
        error('AIM:InvalidSaturationPressure','%s. Check pressure units and normalization.',issue)
    end
    [options,needs_p0] = aim.fit.isofit_defaults(models,data);
    skipped = needs_p0 & ~isempty(issue);
    if any(skipped) && ~auto
        error('AIM:MissingSaturationPressure', ...
            'Supply saturation_pressure for %s in %s or specify relative P/P0 data.', ...
            strjoin(models(skipped),', '),meta.pressure_unit)
    end
    settings.data = meta;
    check.field = 'solver.weighting';
    if strcmp(solver.weighting,'Biased')
        weights = mean(data(:,2))./data(:,2);
        if any(~isfinite(weights) | weights == 0)
            error('AIM:InvalidWeights','Biased weights require nonzero uptake and mean. Check the file or use Uniform.')
        end
    end

    check.field = 'parameters';
    edits = CaseInput.option(request,check.field,struct([]));
    [settings.candidates,job.options,review.warnings] = case_parameters(models,options,meta,edits);
    if isempty(meta.temperature_K)
        review.warnings{end+1} = ['Temperature is not specified. IsoFit will fit the pressure and uptake data. ' ...
            'Supply the measurement temperature before using the fit in a mixture or bed calculation.'];
    end
    for i = find(skipped)
        settings.candidates(i).skip_reason = issue;
    end
    review.model_count = sum(~skipped);
    review.solver_starts = review.model_count * starts;
end
