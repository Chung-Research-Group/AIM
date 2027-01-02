function [result,fits] = execute_case(review,job,stop_requested,keep_fits)
%EXECUTE_CASE Use the same execution and output handling for every case.
    result.status = 'needs_input';
    result.review_id = review.review_id;
    result.issues = review.issues;
    result.warnings = review.warnings;
    result.run_directory = '';
    result.models = struct([]);
    fits = {};
    if ~review.valid
        return
    end
    settings = review.resolved;
    result.schema_version = settings.schema_version;
    result.module = settings.module;
    result.environment = settings.environment;
    result.data = settings.data;
    if isfield(settings,'solver')
        result.solver = settings.solver;
        result.rmse_definition = 'sqrt(sum((weight .* (observed - fitted)).^2) / (N - p))';
    end
    if isfield(settings,'method')
        result.method = settings.method;
    end
    result.run_id = char(java.util.UUID.randomUUID());
    folder = fullfile(job.output,result.run_id);
    try
        [ok,message] = mkdir(folder);
        if ~ok || ~isempty(message)
            error('AIM:CannotExport','Could not create a new run directory. %s',message)
        end
        result.run_directory = folder;
        write_case_json(folder,'request.json',job.request)
        resolved = settings;
        if isfield(settings,'candidates')
            resolved.candidates = num2cell(settings.candidates);
        end
        write_case_json(folder,'resolved.json',resolved)
        [logfile,message] = fopen(fullfile(folder,'run.log'),'w','n','UTF-8');
        if logfile < 0
            error('AIM:CannotExport','Cannot create run.log. %s',message)
        end
        close_log = onCleanup(@() fclose(logfile));
        fprintf(logfile,'%s run %s\nReview %s\n',settings.module,result.run_id,review.review_id);
        switch settings.module
            case {'IsoFit','HeatFit'}
                [result,fits] = run_fits(result,settings,job,logfile,keep_fits);
            case 'MixPred'
                [result,fits{1}] = run_mixpred_case(result,settings,job,logfile);
            case 'BreakLab'
                [result,fits{1}] = run_breaklab_case(result,settings,job,stop_requested,logfile);
            case 'Workflow'
                result = run_workflow(result,settings,job,stop_requested,logfile);
        end
        fprintf(logfile,'Run %s\n',result.status);
        summary = rmfield(result,'run_directory');
        summary.models = num2cell(result.models);
        write_case_json(folder,'summary.json',summary)
    catch err
        result.status = 'failed';
        result.issues = struct('field','run','code',err.identifier,'message',err.message);
        if exist('close_log','var')
            fprintf(logfile,'Run failed. %s %s\n',err.identifier,err.message);
            if ~isempty(err.stack)
                fprintf(logfile,'%s, line %d\n',err.stack(1).name,err.stack(1).line);
            end
            try
                write_case_json(folder,'summary.json',rmfield(result,'run_directory'))
            catch save_error
                result.warnings{end+1} = save_error.message;
            end
        end
    end
end

function [result,fits] = run_fits(result,settings,job,logfile,keep_fits)
    if settings.solver.multistart
        previous = rng;
        restore_rng = onCleanup(@() rng(previous));
        rng(settings.solver.seed,'twister')
    end
    fits = cell(size(settings.models));
    items = cell(size(settings.models));
    for i = 1:numel(settings.models)
        [items{i},fit] = run_case_fit(settings.models{i},settings,job,result.run_directory,logfile);
        if keep_fits
            fits{i} = fit;
        end
    end
    result.models = [items{:}];
    states = {result.models.status};
    if all(strcmp(states,'completed'))
        result.status = 'completed';
    elseif all(strcmp(states,'failed'))
        result.status = 'failed';
    else
        result.status = 'partial';
    end
end
