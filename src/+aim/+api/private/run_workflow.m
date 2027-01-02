function result = run_workflow(result,settings,job,stop,logfile)
%RUN_WORKFLOW Preserve each fit and pass only the selected parameters onward.
    gases = settings.data.components;
    n = numel(gases);
    params = NaN(9,n);
    result.steps = struct('name',{},'selected_model',{},'status',{},'reused',{}, ...
        'run_id',{},'module',{},'handoff',{},'parameter_file',{},'sha256',{},'models',{});
    result.status = 'completed';
    ready = true;
    for k = 1:n
        source = job.sources{k};
        gas = gases(k);
        reused = isfield(source,'previous');
        if reused
            run = source.previous;
        else
            run = execute_case(source.review,source.job,[],false);
        end
        record_step(run,gas.name,gas.model,reused)
        try
            [components(k),params(:,k),record] = workflow_handoff(run,gas,job.root);
            if reused && ~strcmp(record.sha256,settings.sources{k}.bliso_sha256)
                error('AIM:StaleReview','The selected source file changed for %s.',gas.name)
            end
            result.steps(end).parameter_file = components(k).file;
            result.steps(end).sha256 = record.sha256;
            result.steps(end).handoff = 'ready';
        catch err
            ready = false;
            result.steps(end).handoff = 'blocked';
            report_problem(gas.name,err)
        end
    end
    if ~ready
        result.warnings{end+1} = 'Downstream calculations were skipped. Check the selected fits.';
    elseif isfield(settings,'mixture')
        m = job.request.mixture;
        m.schema_version = 1;
        m.module = 'MixPred';
        m.components = components;
        [h,next] = aim.api.prepare_case(m,job.root);
        mix = execute_case(h,next,[],false);
        record_step(mix,'MixPred','',false)
        ready = strcmp(mix.status,'completed');
        if ready
            result.mixture = mix.mixture;
        elseif isfield(settings,'breakthrough')
            result.warnings{end+1} = 'BreakLab was skipped because MixPred did not complete.';
        end
    end
    if ready && isfield(settings,'breakthrough')
        try
            base = settings.breakthrough;
            s = base.config;
            % The carrier has no isotherm column. Map adsorbates by gas name.
            s.IsothermParams(:,1:n) = params(:,base.adsorbate_indices);
            config = 'breakthrough-input.json';
            aim.io.write_breaklab_config(fullfile(result.run_directory,config),s)
            result.files.configuration = config;
            b.schema_version = 1;
            b.module = 'BreakLab';
            b.data.file = ['aim-runs/' result.run_id '/' config];
            b.outputs = base.outputs;
            [h,next] = aim.api.prepare_case(b,job.root);
            simulation = execute_case(h,next,stop,false);
            record_step(simulation,'BreakLab','',false)
            if isfield(simulation,'simulation')
                result.simulation = simulation.simulation;
            end
        catch err
            report_problem('BreakLab',err)
        end
    end
    if ~any(ismember({result.steps.status},{'completed','partial'}))
        result.status = 'failed';
    end

    function record_step(child,label,model,reused)
        step.name = label;
        step.selected_model = model;
        step.status = child.status;
        step.reused = reused;
        step.run_id = '';
        step.module = label;
        step.handoff = '';
        step.parameter_file = '';
        step.sha256 = '';
        step.models = struct('name',{},'status',{},'selected',{},'rmse',{},'r2',{},'finite_pairs',{});
        models = child.models;
        if iscell(models)
            models = [models{:}];
        end
        for j = 1:numel(models)
            item = models(j);
            step.models(j).name = item.name;
            step.models(j).status = item.status;
            step.models(j).selected = strcmp(item.name,model);
            if ~isempty(item.fit)
                step.models(j).rmse = item.fit.rmse;
                step.models(j).r2 = item.fit.r2;
                step.models(j).finite_pairs = item.fit.confidence.finite_pairs;
            end
        end
        if isfield(child,'run_id')
            step.run_id = child.run_id;
            step.module = child.module;
        end
        result.steps(end+1) = step;
        fprintf(logfile,'%s %s %s %s\n',step.module,label,step.status,step.run_id);
        if ~strcmp(child.status,'completed')
            result.status = 'partial';
        end
        for j = 1:numel(child.issues)
            issue = child.issues(j);
            issue.field = [label '.' issue.field];
            result.issues(end+1) = issue;
        end
        warnings = child.warnings;
        for j = 1:numel(models)
            item = models(j);
            if ~isempty(item.error)
                warnings{end+1} = [item.name ' - ' item.error.message];
            end
            for a = 1:numel(item.warnings)
                warnings{end+1} = [item.name ' - ' item.warnings{a}];
            end
        end
        for j = 1:numel(warnings)
            result.warnings{end+1} = [label ' - ' warnings{j}];
        end
        result.warnings = unique(result.warnings,'stable');
    end

    function report_problem(field,err)
        result.status = 'partial';
        result.issues(end+1) = struct('field',field,'code',err.identifier,'message',err.message);
        fprintf(logfile,'%s %s %s\n',field,err.identifier,err.message);
    end
end
