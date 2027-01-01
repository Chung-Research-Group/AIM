function [review, job] = prepare_case(source,root)
%PREPARE_CASE Resolve the same inputs for validation and execution.
    import aim.api.CaseInput
    review.status = 'needs_input';
    review.valid = false;
    review.review_id = '';
    review.issues = struct('field',{},'code',{},'message',{});
    review.warnings = {};
    job = struct();
    check = CaseInput();
    try
        if isstruct(source)
            if nargin<2
                root = aim.api.case_path(pwd);
            end
            job.root = root;
            request = source;
        else
            path = aim.api.case_path(CaseInput.text(source,'request'));
            job.root = fileparts(path);
            request = jsondecode(fileread(path));
        end
        if ~isstruct(request) || ~isscalar(request) || ~all(isfield(request,{'schema_version','module'}))
            error('AIM:MissingField','Supply one case with schema_version and module.')
        end
        job.request = request;
        check.field = 'schema_version';
        if ~isequal(request.schema_version,1) || ~isnumeric(request.schema_version)
            error('AIM:UnsupportedSchema','Use schema_version 1.')
        end
        check.field = 'module';
        module = CaseInput.text(request.module,check.field);
        check.field = 'run_directory';
        job.output = fullfile(job.root,'aim-runs');
        if isfolder(job.output) || isfile(job.output)
            job.output = aim.api.case_path('aim-runs',job.root);
            if ~isfolder(job.output)
                error('AIM:InvalidPath','Use a study folder where aim-runs can be a directory.')
            end
        end
        check.field = 'request';
        switch module
            case 'IsoFit'
                [settings,job,review] = aim.api.inputs.prepare_isofit_case(request,job,review,check);
            case 'HeatFit'
                [settings,job,review] = aim.api.inputs.prepare_heatfit_case(request,job,review,check);
            case 'MixPred'
                [settings,job,review] = aim.api.inputs.prepare_mixpred_case(request,job,review,check);
            case 'BreakLab'
                [settings,job,review] = aim.api.inputs.prepare_breaklab_case(request,job,review,check);
            case 'Workflow'
                if nargin>1
                    error('AIM:InvalidWorkflow','A workflow cannot contain another workflow.')
                end
                [settings,job,review] = prepare_workflow(request,job,review,check);
            otherwise
                check.field = 'module';
                error('AIM:UnsupportedModule','Select IsoFit, HeatFit, MixPred, BreakLab or Workflow.')
        end
        settings.schema_version = 1;
        settings.module = module;
        check.field = 'environment';
        settings.environment = aim.api.case_environment(settings);
        review.resolved = settings;
        review.review_id = aim.api.case_checksum(jsonencode({job.root,job.output,request,settings}));
        review.valid = true;
        review.status = 'ready';
    catch err
        review.issues = struct('field',check.field,'code',err.identifier,'message',err.message);
    end
end
