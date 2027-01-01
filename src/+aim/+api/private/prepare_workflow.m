function [settings,job,review] = prepare_workflow(request,job,review,check)
%PREPARE_WORKFLOW Check the full study before any fit or simulation starts.
    import aim.api.CaseInput
    CaseInput.fields(request,{'schema_version','module','adsorbent','components'}, ...
        {'mixture','breakthrough'},'request')
    mix = isfield(request,'mixture');
    bed = isfield(request,'breakthrough');
    if ~mix && ~bed
        error('AIM:InvalidWorkflow','Choose a mixture prediction, a breakthrough simulation or both.')
    end
    check.field = 'adsorbent';
    settings.data.adsorbent = CaseInput.text(request.adsorbent,'adsorbent');
    check.field = 'components';
    inputs = request.components;
    if isstruct(inputs)
        inputs = num2cell(inputs);
    end
    if ~iscell(inputs) || ~isvector(inputs) || isempty(inputs)
        error('AIM:InvalidWorkflow','List the adsorbing gases and one fit source per gas.')
    end
    review.solver_starts = 0;
    review.model_count = 0;
    for k = 1:numel(inputs)
        check.field = sprintf('components(%d)',k);
        [gas,source,plan,notes] = prepare_source(inputs{k},settings.data.adsorbent,mix,job,check);
        if k>1 && any(strcmpi(gas.name,{gases.name}))
            error('AIM:DuplicateComponent','Use each gas name once.')
        end
        gases(k) = gas;
        job.sources{k} = source;
        settings.sources{k} = plan;
        if isfield(source,'review')
            review.solver_starts = review.solver_starts + source.review.solver_starts;
            review.model_count = review.model_count + source.review.model_count;
        end
        for i = 1:numel(notes)
            review.warnings{end+1} = [gas.name ' - ' notes{i}];
        end
    end
    settings.data.components = gases;
    if mix
        check.field = 'mixture';
        m = request.mixture;
        CaseInput.fields(m,{'method','pressure'},{'normalize','outputs'},'mixture')
        m.schema_version = 1;
        m.module = 'MixPred';
        m.components = gases;
        [settings.mixture,~,review] = aim.api.inputs.prepare_mixpred_case(m,job,review,check,gases);
    end
    if bed
        check.field = 'breakthrough';
        b = request.breakthrough;
        CaseInput.fields(b,{'data'},{'duration_s','feed_temperature_K','outputs'},'breakthrough')
        b.schema_version = 1;
        b.module = 'BreakLab';
        [base,~,review] = aim.api.inputs.prepare_breaklab_case(b,job,review,check,true);
        check.field = 'breakthrough.data.file';
        s = base.config;
        [found,order] = ismember(s.CompNames(2:end),{gases.name});
        if numel(gases)~=s.CompNum-1 || ~all(found)
            error('AIM:GasMapping','Match every adsorbate name exactly. Omit the carrier %s.',s.CompNames{1})
        end
        if ~s.MixtureMode && ~all(ismember({gases.model},{'SS-Langmuir','DS-Langmuir'}))
            error('AIM:IncompatibleModel','The EDSL bed requires Langmuir fits for every adsorbate.')
        end
        if s.CalcMode && ~all(strcmp({gases.module},'HeatFit'))
            error('AIM:HeatRequired','A nonisothermal bed needs a Clausius-Clapeyron fit for every adsorbate.')
        elseif ~s.CalcMode && any([gases.temperature_K]~=s.FeedGas(1))
            error('AIM:TemperatureMismatch','The isothermal feed and every selected fit must have the same temperature.')
        end
        review.warnings{end+1} = 'BreakLab will use the selected gas fits for all adsorbates in the bed.';
        base.adsorbate_indices = order;
        settings.breakthrough = base;
    end
end

function [gas,source,plan,notes] = prepare_source(input,adsorbent,mix,job,check)
    import aim.api.CaseInput
    required = {'name','selected_model'};
    if mix
        required{end+1} = 'feed_fraction';
    end
    if isfield(input,'run_id')
        required{end+1} = 'run_id';
    else
        required{end+1} = 'fit';
    end
    CaseInput.fields(input,required,{},check.field)
    gas.name = CaseInput.component_name(input.name);
    gas.model = CaseInput.text(input.selected_model,'selected_model');
    if ~ismember(gas.model,aim.isotherm_models())
        error('AIM:IncompatibleModel','Choose a mixture-compatible model for %s.',gas.name)
    end
    gas.feed_fraction = [];
    if mix
        gas.feed_fraction = CaseInput.fraction(input.feed_fraction);
    end

    if isfield(input,'fit')
        c = input.fit;
        if ~isstruct(c) || ~isscalar(c) || ~all(isfield(c,{'module','data'})) || ...
                ~ismember(CaseInput.text(c.module,'module'),{'IsoFit','HeatFit'}) || ...
                ~isstruct(c.data) || ~isscalar(c.data)
            error('AIM:InvalidWorkflow','Provide an IsoFit or HeatFit case for %s.',gas.name)
        end
        c.data.component = CaseInput.option(c.data,'component',gas.name);
        c.data.adsorbent = CaseInput.option(c.data,'adsorbent',adsorbent);
        [h,source.job] = aim.api.prepare_case(c,job.root);
        if ~h.valid
            check.field = [check.field '.fit.' h.issues.field];
            error('AIM:InvalidSource','%s. %s',gas.name,h.issues.message)
        end
        source.review = h;
        plan = h.resolved;
        if ~ismember(gas.model,plan.models) || ~ismember('bliso',plan.outputs)
            error('AIM:InvalidSelection','List %s explicitly and request the bliso export for %s.',gas.model,gas.name)
        end
        notes = h.warnings;
    else
        [source.previous,folder] = aim.api.read_run_summary(input.run_id,job.output);
        plan = source.previous;
        if ~ismember(plan.module,{'IsoFit','HeatFit'})
            error('AIM:InvalidSource','Select a previous IsoFit or HeatFit run.')
        end
        plan.summary_sha256 = aim.api.case_file_checksum(aim.api.case_path('summary.json',folder));
        notes = {};
    end

    meta = plan.data;
    if ~isfield(meta,'component') || ~isfield(meta,'adsorbent') || ...
            ~strcmp(meta.component,gas.name) || ~strcmp(meta.adsorbent,adsorbent)
        error('AIM:SourceMismatch','Confirm the stored component and adsorbent labels for %s.',gas.name)
    end
    if ~strcmp(meta.pressure_basis,'absolute') || ~strcmp(meta.pressure_unit,'Pa') || ~strcmp(meta.uptake_unit,'mol/kg')
        error('AIM:MixtureUnits','Use absolute pressure in Pa and mol/kg for %s.',gas.name)
    end
    gas.module = plan.module;
    if strcmp(plan.module,'HeatFit')
        if ~strcmp(plan.method,'Clausius-Clapeyron')
            error('AIM:IncompatibleModel','Virial provides a heat curve. Select a loading model for %s.',gas.name)
        end
        meta = meta.series([meta.series.temperature_K]==meta.reference_temperature_K);
    end
    if ~isfield(meta,'temperature_K') || isempty(meta.temperature_K)
        error('AIM:MissingMetadata','Supply the measurement temperature for %s before using this fit in a workflow.',gas.name)
    end
    gas.temperature_K = CaseInput.positive(meta.temperature_K,'temperature_K');
    gas.pressure_range_Pa = meta.pressure_range(:)';
    if isfield(source,'previous')
        [~,~,record] = workflow_handoff(source.previous,gas,job.root);
        plan.bliso_sha256 = record.sha256;
    end
end
