function [settings,job,review] = prepare_breaklab_case(request,job,review,check,from_fits)
%PREPARE_BREAKLAB_CASE Review one native BreakLab configuration at a time.
    import aim.api.CaseInput
    if nargin<5
        from_fits = false;
    end
    CaseInput.fields(request,{'schema_version','module','data'},{'duration_s','feed_temperature_K','resume_from','outputs'},'request')
    check.field = 'data';
    CaseInput.fields(request.data,{'file'},{},'data')
    check.field = 'data.file';
    meta.file = CaseInput.text(request.data.file,'data.file');
    path = aim.api.case_path(meta.file,job.root);
    [s,notes] = aim.io.read_breaklab_config(path,from_fits);
    review.warnings = [review.warnings,notes];
    CaseInput.fields(s,fieldnames(Default_Input_Parameters())',{},'configuration')
    meta.sha256 = aim.api.case_file_checksum(path);
    if isfield(request,'feed_temperature_K')
        check.field = 'feed_temperature_K';
        meta.original_feed_temperature_K = s.FeedGas(1);
        s.FeedGas(1) = CaseInput.positive(request.feed_temperature_K,check.field);
    end
    if isfield(request,'duration_s')
        check.field = 'duration_s';
        s.NumPar(2) = CaseInput.count(request.duration_s,check.field);
    end
    check.field = 'data.file';
    issues = aim.breaklab.check_inputs(s,from_fits);
    if ~isempty(issues)
        error('AIM:InvalidConfiguration','%s, %s. %s',issues{1,1:3})
    end
    if isnan(s.ColBed(3))
        review.warnings{end+1} = 'Inner diameter is unspecified. Isothermal flow in m/s does not require it.';
    end
    if fix(s.NumPar(2))~=s.NumPar(2)
        error('AIM:InvalidDuration','Use a whole number of seconds for the solver output grid.')
    end
    if any(~cellfun('isempty',regexp(s.CompNames,'[\r\n]','once')))
        error('AIM:InvalidName','Use a single line for each component name.')
    end
    methods = {'EDSL','IAST'};
    modes = {'Isothermal','Nonisothermal'};
    flow_units = {'m/s','SCCM'};
    settings.method = methods{1+s.MixtureMode};
    meta.operation = modes{1+s.CalcMode};
    meta.component_order = s.CompNames;
    meta.carrier = s.CompNames{1};
    meta.feed_fraction = s.FeedMF;
    meta.initial_fraction = s.InitMF;
    meta.feed_flow = s.FeedGas(5);
    meta.feed_flow_unit = flow_units{1+s.FeedFlowType};
    meta.feed_temperature_K = s.FeedGas(1);
    meta.pressure_Pa = s.ColBed(1);
    meta.nodes = s.NumPar(1);
    meta.duration_s = s.NumPar(2);
    if s.CalcMode
        meta.initial_wall_K = s.ColBed(4);
        meta.ambient_K = s.ColBed(18);
        meta.adsorbates = s.CompNames(2:end);
    end
    if s.CalcMode && ~from_fits
        meta.signed_dH_kJ_mol = s.IsothermParams(8,1:s.CompNum-1);
        meta.reference_K = s.IsothermParams(9,1:s.CompNum-1);
        if any(meta.signed_dH_kJ_mol>=0)
            review.warnings{end+1} = 'Check the heat sign. Exothermic adsorption uses negative dH in kJ/mol.';
        end
    end
    % Include the native input bytes and the effective settings after overrides.
    meta.input_id = aim.api.case_checksum(jsonencode({meta.sha256,s,version}));
    settings.data = meta;
    settings.config = s;
    check.field = 'outputs';
    selected = CaseInput.option(request,'outputs',{'outlet'});
    settings.outputs = CaseInput.choices(selected,{'outlet','profiles'},'outputs');
    if ~ismember('outlet',settings.outputs)
        error('AIM:InvalidOutput','Include outlet with any optional profiles.')
    end
    review.profile_bytes_estimate = 8*13*(meta.nodes+2)*(meta.duration_s+1);
    job.restart = [];
    job.previous_outlet = [];
    if isfield(request,'resume_from')
        check.field = 'resume_from';
        previous = CaseInput.text(request.resume_from,'resume_from');
        [settings.resume,job.restart,job.previous_outlet] = read_breaklab_restart(previous,job.output,settings);
    end
end
