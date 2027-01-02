function [item, fit] = run_case_fit(model, settings, job, folder, logfile)
%RUN_CASE_FIT Keep each requested fit, its diagnostics and exports together.
    data = job.data;
    meta = settings.data;
    solver = settings.solver;
    candidates = settings.candidates;
    names = {candidates.name};
    item.requested = model;
    item.name = model;
    item.status = 'failed';
    item.error = [];
    item.files = struct();
    item.warnings = {};
    item.fit = [];
    fit = [];
    fprintf(logfile,'\n%s\n',model);
    try
        heatfit = strcmp(settings.module,'HeatFit');
        if heatfit
            fit = fit_heat_series(model,settings,job,logfile);
            valid = isfinite(data.P);
        else
            fit = aim.fit.run_isofit(model,data,names,job.options,solver.weighting, ...
                job.algorithm,meta.normalization_factor,solver.multistart);
            valid = true(size(data,1),1);
            fit.predicted = fit.fun(fit.fitted_params,fit.ci_predictor);
            fit.residuals = data(:,2) - fit.predicted;
        end
        for trial = fit.trials
            fprintf(logfile,'%s, %s, exit flag %d\n%s\n',trial.model,trial.algorithm, ...
                trial.exitflag,trial.message);
        end
        if fit.p_sat
            fit.pressure_basis = meta.pressure_basis;
            fit.pressure_unit = meta.pressure_unit;
            fit.pressure_source = meta.pressure_source;
        end
        fit = rmfield(fit,'fun');
        values = [fit.fitted_params(:);reshape(fit.predicted(valid),[],1);reshape(fit.residuals(valid),[],1)];
        if ~isreal(values) || any(~isfinite(values))
            error('AIM:InvalidPrediction','The fitted parameters and predictions must be finite and real.')
        end
        item.name = fit.name;
        selected = candidates(strcmp(names,fit.name));
        [item.fit,item.warnings] = describe_fit(fit,selected,meta);
        if heatfit
            [item.fit,item.warnings] = describe_heat(fit,item.fit,item.warnings);
        end
        for i = 1:numel(item.warnings)
            fprintf(logfile,'%s\n',item.warnings{i});
        end
        if strcmp(model,'Auto')
            % The legacy comparison uses a penalty for a failed optimization.
            % Report unavailable metrics as null in the saved summary.
            failed = fit.EF_all <= 0;
            fit.RMSE_all(failed) = NaN;
            fit.r2_all(failed) = NaN;
            item.fit.comparison = struct('name',names,'exitflag',num2cell(fit.EF_all), ...
                'rmse',num2cell(fit.RMSE_all),'r2',num2cell(fit.r2_all), ...
                'skip_reason',{candidates.skip_reason});
        end
        % A file error does not invalidate an otherwise successful calculation.
        item.status = 'partial';
        for i = 1:numel(settings.outputs)
            output = settings.outputs{i};
            if heatfit && strcmp(output,'bliso') && any(~isfinite(fit.dH))
                item.warnings{end+1} = 'The heat estimate is incomplete. No parameter file was exported.';
                continue
            end
            file = export_result(output,folder,data,fit,selected);
            item.files.(output) = file;
        end
        if ~heatfit || all(isfinite(fit.dH))
            item.status = 'completed';
        end
    catch err
        if strcmp(item.status,'failed')
            fit = [];
        end
        item.error = struct('code',err.identifier,'message',err.message);
        fprintf(logfile,'%s %s\n',err.identifier,err.message);
        for i = 1:numel(err.cause)
            cause = err.cause{i};
            item.error.trials(i) = struct('code',cause.identifier,'message',cause.message);
            fprintf(logfile,'%s %s\n',cause.identifier,cause.message);
        end
    end
    fprintf(logfile,'%s %s\n',item.name,item.status);
end

function [summary,warnings] = describe_fit(fit,options,meta)
    warnings = {};
    x = fit.fitted_params(:);
    summary.algorithm = fit.algorithm;
    summary.exitflag = fit.EF;
    summary.trials = num2cell(rmfield(fit.trials,'message'));
    if any(~cellfun(@isempty,{fit.trials.code}))
        warnings{end+1} = 'AIM:FailedTrial';
    end
    summary.parameters = struct('name',options.names,'unit',options.units, ...
        'value',num2cell(x),'standard_error',num2cell(fit.std_error(:)));
    summary.rmse = fit.RMSE;
    summary.r2 = fit.r2;
    summary.degrees_of_freedom = fit.degrees_of_freedom;
    summary.jacobian_rank = fit.jacobian_rank;
    if ~isfinite(fit.r2)
        warnings{end+1} = 'AIM:UndefinedR2';
    end
    tolerance = 10*eps(max(1,abs(x))) + 1e-8*abs(x);
    active = abs(x-options.lower) <= tolerance | abs(x-options.upper) <= tolerance;
    summary.active_bounds = options.names(active);
    if any(active)
        warnings{end+1} = 'AIM:ActiveBounds';
    end
    ci.level = fit.confidence_level;
    ci.target = 'Pointwise fitted mean uptake at measured pressures';
    ci.finite_pairs = nnz(isfinite(fit.CI_lower) & isfinite(fit.CI_upper));
    ci.available = ci.finite_pairs == meta.observations;
    ci.reason = '';
    if ~isfinite(fit.jacobian_rank)
        ci.reason = 'AIM:InvalidJacobian';
    elseif fit.jacobian_rank < numel(x)
        ci.reason = 'AIM:RankDeficientFit';
    elseif fit.degrees_of_freedom <= 0
        ci.reason = 'AIM:InsufficientDegreesOfFreedom';
    elseif ~ci.available
        ci.reason = 'AIM:UnavailableLimits';
    end
    if ~isempty(ci.reason)
        warnings{end+1} = ci.reason;
    end
    summary.confidence = ci;
    summary.mixpred = mixture_check(options,x,meta);
end

function check = mixture_check(options,x,meta)
    check.reason = '';
    if ~ismember(options.name,aim.isotherm_models())
        check.reason = 'MixPred does not support this model.';
    elseif ~strcmp(meta.pressure_basis,'absolute') || ~strcmp(meta.pressure_unit,'Pa') ...
            || ~strcmp(meta.uptake_unit,'mol/kg')
        check.reason = 'MixPred expects absolute pressure in Pa and uptake in mol/kg.';
    elseif ~isfield(meta,'series') && isempty(meta.temperature_K)
        check.reason = 'MixPred needs the measurement temperature to match the pure-component fits.';
    else
        for i = 1:numel(x)
            issue = aim.mixture_parameter_issue(options.names{i},x(i));
            if ~isempty(issue)
                check.reason = sprintf('MixPred requires %s for %s.',issue,options.names{i});
                break
            end
        end
    end
    check.compatible = isempty(check.reason);
end

function [summary,warnings] = describe_heat(fit,summary,warnings)
    heat.unit = 'kJ/mol';
    heat.available = all(isfinite(fit.dH));
    heat.finite_pairs = nnz(isfinite(fit.dH_lower) & isfinite(fit.dH_upper));
    heat.limits_available = heat.finite_pairs == numel(fit.dH);
    heat.reason = fit.uncertainty_issue;
    if strcmp(fit.name,'Virial')
        summary.response = 'ln(P)';
        summary.rmse_basis = 'Log pressure at measured uptake and temperature';
        summary.confidence.target = 'Pressure at measured uptake (horizontal)';
        heat.type = 'curve';
        heat.zero_uptake_dH = fit.dH_inf/1000;
        heat.zero_uptake_se = fit.dH_inf_std_error/1000;
        heat.points = numel(fit.dH);
    else
        summary.response = 'Uptake';
        summary.rmse_basis = 'Pooled uptake fit using individual pressure multipliers';
        summary.residual_basis = 'Displayed uptake curve using heat-predicted pressure multipliers';
        summary.displayed_curve_rms = sqrt(mean(fit.residuals(:).^2,'omitnan'));
        summary.confidence.target = 'Mean uptake at measured pressure (vertical)';
        summary.reference = fit.reference;
        summary.reference.trials = rmfield(fit.reference.trials,'message');
        summary.reference.temperature_K = fit.T_ref;
        summary.multipliers = fit.multipliers;
        summary.theta = fit.theta;
        summary.heat_solver = fit.heat_solver;
        summary.stage_algorithms = fit.stage_algorithms;
        if any([fit.reference.trials.exitflag]<=0) || any([fit.multipliers.trial_flags]<=0) || ...
                any(fit.heat_solver.trial_flags<=0)
            warnings{end+1} = 'AIM:FailedTrial';
        end
        if fit.heat_limit_crosses_bound
            warnings{end+1} = 'AIM:HeatLimitCrossesBound';
        end
        heat.type = 'scalar';
        heat.dH = fit.dH/1000;
        heat.standard_error = fit.dH_std_error/1000;
        heat.lower_95 = fit.dH_lower/1000;
        heat.upper_95 = fit.dH_upper/1000;
        heat.plotted_minus_dH = -heat.dH;
        heat.plotted_lower_95 = -heat.upper_95;
        heat.plotted_upper_95 = -heat.lower_95;
    end
    if ~isempty(heat.reason)
        if ~summary.confidence.available
            summary.confidence.reason = heat.reason;
        end
        warnings{end+1} = heat.reason;
    elseif heat.finite_pairs < numel(fit.dH)
        heat.reason = summary.confidence.reason;
    end
    if ~heat.available
        warnings{end+1} = 'AIM:HeatUnavailable';
    end
    warnings = unique(warnings,'stable');
    summary.heat = heat;
end

function file = export_result(output,folder,data,fit,options)
    if isfield(fit,'dH') && ~ismember(output,{'parameters','bliso'})
        file = write_heatfit_output(output,folder,data,fit);
        return
    end
    if strcmp(output,'bliso')
        file = [fit.name '.bliso'];
        aim.io.write_bliso(fullfile(folder,file),fit)
        return
    end
    file = [fit.name '_' output '.csv'];
    switch output
        case 'parameters'
            headers = [options.names; strcat(options.names,'_se')];
            values = [fit.fitted_params(:);fit.std_error(:)].';
        case 'residuals'
            headers = {'pressure','observed','fitted','residual'};
            values = [data,fit.predicted,fit.residuals];
        case 'pointwise_ci'
            headers = {'pressure','fitted','standard_error','lower_95','upper_95'};
            values = [data(:,1),fit.predicted,fit.prediction_se,fit.CI_lower,fit.CI_upper];
    end
    aim.io.write_table(fullfile(folder,file),values,headers)
end
