function fit = fit_heat_series(model,settings,job,logfile)
%FIT_HEAT_SERIES Preserve temperature columns and the response used by HeatFit.
    data = job.data;
    meta = settings.data;
    solver = settings.solver;
    virial = strcmp(model,'Virial');
    num_a = [];
    if virial
        num_a = meta.num_a;
    end
    [message,id] = lastwarn;
    restore = onCleanup(@() lastwarn(message,id));
    lastwarn('','')
    [fit,theta] = aim.fit.run_heatfit(model,data.P,data.q,data.T,job.ref, ...
        {settings.candidates.name},job.options,solver.weighting,job.algorithm,solver.multistart,num_a);
    [message,id] = lastwarn;
    fit.uncertainty_issue = '';
    if startsWith(id,'AIM:')
        fprintf(logfile,'%s %s\n',id,message);
        if any(~isfinite(fit.dH_lower))
            fit.uncertainty_issue = id;
        end
    end
    if virial
        fit.predicted = NaN(size(data.P));
        fit.residuals = fit.predicted;
        for k = 1:numel(data.T)
            rows = isfinite(data.P(:,k));
            lnP = fit.fun(fit.fitted_params,data.q(rows,k),data.T(k),fit.num_a);
            fit.predicted(rows,k) = exp(lnP);
            fit.residuals(rows,k) = log(data.P(rows,k))-lnP;
        end
    else
        if ~isfinite(fit.dH) || fit.heat_solver.exitflag<=0
            error('AIM:HeatFitFailed','The heat solver did not converge. Check guesses and bounds.')
        end
        for trial = fit.reference.trials
            fprintf(logfile,'Reference %s, exit flag %d\n%s\n',trial.algorithm,trial.exitflag,trial.message);
        end
        fit.theta = theta;
        fit.predicted = fit.fun(fit.fitted_params,fit.ci_predictor);
        fit.residuals = data.q-fit.predicted;
    end
end
