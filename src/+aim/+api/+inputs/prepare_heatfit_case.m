function [settings,job,review] = prepare_heatfit_case(request,job,review,check)
%PREPARE_HEATFIT_CASE Resolve each measured series in the supplied order.
    import aim.api.CaseInput
    required = {'schema_version','module','method','data'};
    optional = {'solver','parameters','outputs'};
    CaseInput.fields(request,required,[optional {'models','reference_temperature_K','num_a','num_b'}],'request')
    check.field = 'method';
    settings.method = CaseInput.text(request.method,'method');
    switch settings.method
        case 'Clausius-Clapeyron'
            CaseInput.fields(request,[required {'models','reference_temperature_K'}],optional,'request')
            check.field = 'models';
            settings.models = CaseInput.choices(request.models,aim.isotherm_models(),'models');
            models = [settings.models {'Heat and multiplier'}];
        case 'Virial'
            CaseInput.fields(request,required,[optional {'num_a','num_b'}],'request')
            settings.models = {'Virial'};
            models = settings.models;
        otherwise
            error('AIM:InvalidMethod','Select Clausius-Clapeyron or Virial in separate cases.')
    end
    check.field = 'outputs';
    settings.outputs = CaseInput.outputs(request,{'heat','parameters','residuals','pointwise_ci','bliso'});
    check.field = 'solver';
    [solver,job.algorithm,starts] = case_solver(CaseInput.option(request,'solver',struct()),false);
    settings.solver = solver;
    virial = strcmp(settings.method,'Virial');
    if virial && (~strcmp(solver.algorithm,'auto') || ~strcmp(solver.weighting,'Uniform'))
        error('AIM:VirialSolver','Virial uses algorithm auto and Uniform weighting.')
    end

    check.field = 'data';
    input = request.data;
    CaseInput.fields(input,{'files','pressure_basis'},{'pressure_unit','uptake_unit','temperatures_K','columns','component','adsorbent'},'data')
    if ~strcmp(CaseInput.text(input.pressure_basis,'pressure_basis'),'absolute')
        error('AIM:InvalidBasis','HeatFit requires absolute pressures at each temperature.')
    end
    check.field = 'data.files';
    files = input.files;
    if isstring(files)
        files = cellstr(files);
    end
    n = numel(files);
    if ~iscell(files) || ~isvector(files) || n < 2
        error('AIM:InsufficientTemperatures','Provide at least two measured isotherm files.')
    end
    if isfield(input,'temperatures_K')
        check.field = 'data.temperatures_K';
        if ~isnumeric(input.temperatures_K) || ~isvector(input.temperatures_K) || numel(input.temperatures_K)~=n
            error('AIM:TemperatureCount','Supply one temperature in kelvin for each file.')
        end
    end
    series = cell(1,n);
    sources = cell(1,n);
    paths = cell(1,n);
    for k = 1:n
        input.file = files{k};
        if isfield(input,'temperatures_K')
            input.temperature_K = input.temperatures_K(k);
        end
        [series{k},sources{k},paths{k}] = read_fit_series(input,job.root,check);
        if isempty(sources{k}.temperature_K)
            check.field = 'data.temperatures_K';
            error('AIM:MissingMetadata',['Temperature is missing for %s. Supply it in the file or ' ...
                'list the temperatures in data.temperatures_K in file order.'],sources{k}.file)
        end
        if virial && any(series{k}<=0,'all')
            check.field = 'data.files';
            error('AIM:VirialDomain','Virial needs positive pressures and uptakes in %s.',sources{k}.file)
        elseif strcmp(solver.weighting,'Biased') && any(series{k}(:,2)<=0)
            check.field = 'solver.weighting';
            error('AIM:InvalidWeights','Biased HeatFit requires positive uptake. Check %s.',sources{k}.file)
        end
    end
    records = [sources{:}];
    T = [records.temperature_K];
    check.field = 'data.files';
    if numel(unique(paths)) < n
        error('AIM:DuplicateFile','Use each measured isotherm file once.')
    end
    if numel(unique(T)) < 2
        error('AIM:InsufficientTemperatures','Use at least two distinct temperatures in kelvin.')
    end
    P = NaN(max([records.observations]),n);
    q = P;
    for k = 1:n
        rows = 1:records(k).observations;
        P(rows,k) = series{k}(:,1);
        q(rows,k) = series{k}(:,2);
    end
    job.data = struct('P',P,'q',q,'T',T);
    meta.series = records;
    meta.component = records(1).component;
    meta.adsorbent = records(1).adsorbent;
    meta.pressure_basis = 'absolute';
    meta.pressure_unit = common_unit({records.pressure_unit},'pressure');
    meta.uptake_unit = common_unit({records.uptake_unit},'uptake');
    meta.observations = sum([records.observations]);
    meta.temperatures_K = T;
    job.ref = [];
    num_a = 0;
    num_b = 0;
    if virial
        check.field = 'num_a';
        num_a = CaseInput.count(CaseInput.option(request,'num_a',7),'num_a');
        check.field = 'num_b';
        num_b = CaseInput.count(CaseInput.option(request,'num_b',3),'num_b');
        if num_a+num_b > meta.observations
            error('AIM:VirialOrder','Use no more Virial coefficients than positive observation pairs.')
        end
        meta.num_a = num_a;
        meta.num_b = num_b;
        review.solver_starts = starts;
    else
        check.field = 'reference_temperature_K';
        ref = CaseInput.positive(request.reference_temperature_K,check.field);
        job.ref = find(T==ref);
        if ~isscalar(job.ref)
            error('AIM:InvalidReference','Choose the temperature of exactly one measured series.')
        end
        meta.reference_temperature_K = ref;
        settings.solver.isotherm_algorithm = 'auto';
        % Reference and pooled fits try every algorithm. MultiStart applies
        % to these two fits only. The other stages use the heat algorithm.
        [algorithms,multistarts] = aim.fit.isofit_algorithms();
        heat_starts = starts;
        iso_starts = numel(algorithms);
        if solver.multistart
            heat_starts = starts/multistarts;
            iso_starts = iso_starts*multistarts;
        end
        review.solver_starts = numel(settings.models)*(2*iso_starts+n*heat_starts);
    end
    settings.data = meta;
    review.model_count = numel(settings.models);
    check.field = 'parameters';
    options = aim.fit.heatfit_defaults(models,q,num_a,num_b);
    edits = CaseInput.option(request,'parameters',struct([]));
    [settings.candidates,job.options,review.warnings] = case_parameters(models,options,meta,edits);
end

function unit = common_unit(units,quantity)
    % A label on one file cannot establish the units of another.
    missing = cellfun(@isempty,units);
    if numel(unique(units(~missing)))>1
        error('AIM:MixedUnits','Use the same %s unit for all HeatFit files.',quantity)
    end
    unit = '';
    if ~any(missing)
        unit = units{1};
    end
end
