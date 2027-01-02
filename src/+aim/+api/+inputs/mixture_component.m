function [record,params,thermal] = mixture_component(input,root,field,needs_feed)
%MIXTURE_COMPONENT Resolve a named isotherm or a reviewed .bliso file.
    import aim.api.CaseInput
    thermal = [NaN; NaN];
    required = {'name','temperature_K','pressure_unit','uptake_unit'};
    if nargin<4 || needs_feed
        required{end+1} = 'feed_fraction';
    end
    from_file = isfield(input,'file');
    if from_file
        required{end+1} = 'file';
    else
        required = [required {'model','parameters'}];
    end
    CaseInput.fields(input,required,{'pressure_range_Pa'},field)
    record.name = CaseInput.component_name(input.name);
    record.feed_fraction = [];
    if isfield(input,'feed_fraction')
        record.feed_fraction = CaseInput.fraction(input.feed_fraction);
    end
    record.temperature_K = CaseInput.positive(input.temperature_K,'temperature_K');
    record.pressure_unit = CaseInput.text(input.pressure_unit,'pressure_unit');
    record.uptake_unit = CaseInput.text(input.uptake_unit,'uptake_unit');
    if ~strcmp(record.pressure_unit,'Pa') || ~strcmp(record.uptake_unit,'mol/kg')
        error('AIM:MixtureUnits','Use absolute pressure in Pa and uptake in mol/kg.')
    end
    record.pressure_range_Pa = [];
    if isfield(input,'pressure_range_Pa')
        bounds = input.pressure_range_Pa;
        if ~isnumeric(bounds) || ~isreal(bounds) || numel(bounds)~=2 || ...
                any(~isfinite(bounds)) || bounds(1)<0 || bounds(2)<=bounds(1)
            error('AIM:InvalidRange','Supply the minimum and maximum measured pressure in Pa.')
        end
        record.pressure_range_Pa = double(bounds(:).');
    end

    record.file = '';
    record.sha256 = '';
    record.source_run = '';
    models = aim.isotherm_models();
    if from_file
        record.file = CaseInput.text(input.file,'file');
        path = aim.api.case_path(record.file,root);
        if ~endsWith(path,'.bliso','IgnoreCase',true)
            error('AIM:InvalidFormat','Select an IsoFit or HeatFit .bliso file.')
        end
        record.sha256 = aim.api.case_file_checksum(path);
        [raw,record.model,names] = aim.io.read_bliso(path);
        info = iso_params_parsing(record.model,[]);
        legacy = strcmp(record.model,'DS-Langmuir') && isequal(names,{'q_b_sat','b','q_d_sat','d'});
        if ~legacy && ~isequal(names,info.name_params)
            error('AIM:ParameterOrder','Expected %s in that order in %s.',strjoin(info.name_params,', '),record.file)
        end
        lines = strip(readlines(path));
        if any(startsWith(lines,'Pressure data:') & lines~="Pressure data: absolute") || ...
                any(startsWith(lines,'Pressure unit:') & lines~="Pressure unit: Pa")
            error('AIM:MixtureUnits','The parameter file requires a different pressure basis or unit.')
        end
        if any(startsWith(lines,'Reference Temperature:')) && raw(9)~=record.temperature_K
            error('AIM:TemperatureMismatch','Use the HeatFit reference temperature for %s.',record.name)
        end
        values = raw(2:1+info.num_params);
        thermal = raw(8:9);
        record = check_source_run(record,path,values);
    else
        record.model = CaseInput.text(input.model,'model');
        if ~ismember(record.model,models)
            error('AIM:UnsupportedModel','Choose a supported mixture isotherm.')
        end
        info = iso_params_parsing(record.model,[]);
        CaseInput.fields(input.parameters,info.name_params,{},'parameters')
        values = zeros(info.num_params,1);
        for i = 1:info.num_params
            name = info.name_params{i};
            values(i) = CaseInput.number(input.parameters.(name),name);
        end
    end
    % MixPred is isothermal. Keep unused sites and thermal coefficients zero.
    params = zeros(9,1);
    params(1) = find(strcmp(record.model,models));
    for i = 1:info.num_params
        name = info.name_params{i};
        issue = aim.mixture_parameter_issue(name,values(i));
        if ~isempty(issue)
            error('AIM:InvalidParameter','Enter %s for %s in %s.',issue,name,record.name)
        end
        record.parameters.(name) = values(i);
        params(i+1) = values(i);
    end
    if ismember(params(1),[2 4])
        site = reshape(values,[],2);
        if ~any(site(1,:)>0 & site(2,:)>0)
            error('AIM:InvalidParameter','At least one site must adsorb for %s.',record.name)
        end
    end
end

function record = check_source_run(record,path,values)
    [folder,name,ext] = fileparts(path);
    if ~isfile(fullfile(folder,'summary.json'))
        return
    end
    summary = jsondecode(fileread(aim.api.case_path('summary.json',folder)));
    if ~isfield(summary,'module') || ~ismember(summary.module,{'IsoFit','HeatFit'})
        return
    end
    models = summary.models;
    if isstruct(models)
        models = num2cell(models);
    end
    for k = 1:numel(models)
        item = models{k};
        if ~isfield(item.files,'bliso') || ~strcmp(item.files.bliso,[name ext])
            continue
        end
        meta = summary.data;
        if isfield(meta,'component') && ~isempty(meta.component) && ~strcmp(record.name,meta.component)
            error('AIM:SourceMismatch','%s was fitted for %s.',record.file,meta.component)
        end
        if strcmp(summary.module,'HeatFit')
            meta = meta.series([meta.series.temperature_K]==meta.reference_temperature_K);
        end
        if ~isfield(meta,'temperature_K') || isempty(meta.temperature_K)
            error('AIM:MissingMetadata','The source fit for %s has no recorded temperature. Include it when fitting the isotherm.',record.name)
        end
        if ~strcmp(item.name,record.model) || ~item.fit.mixpred.compatible || ...
                ~isequal(meta.temperature_K,record.temperature_K) || ...
                any(abs([item.fit.parameters.value]'-values)>8*eps(abs(values))) || ...
                (~isempty(record.pressure_range_Pa) && ~isequal(record.pressure_range_Pa,meta.pressure_range(:)'))
            error('AIM:SourceMismatch','Check the model, coefficients, units, temperature and range against %s.',summary.run_id)
        end
        record.source_run = summary.run_id;
        record.pressure_range_Pa = meta.pressure_range(:)';
        return
    end
    error('AIM:SourceMismatch','The source run does not list %s.',record.file)
end
