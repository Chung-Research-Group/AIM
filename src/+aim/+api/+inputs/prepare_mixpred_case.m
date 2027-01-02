function [settings,job,review] = prepare_mixpred_case(request,job,review,check,planned)
%PREPARE_MIXPRED_CASE Check the grid, component provenance and common basis.
    import aim.api.CaseInput
    required = {'schema_version','module','method','components','pressure'};
    CaseInput.fields(request,required,{'normalize','outputs'},'request')
    check.field = 'method';
    settings.method = CaseInput.text(request.method,'method');
    if ~ismember(settings.method,{'IAST','EDSL'})
        error('AIM:InvalidMethod','Choose IAST or EDSL.')
    end
    check.field = 'pressure';
    p = request.pressure;
    CaseInput.fields(p,{'start_Pa','end_Pa'},{'points','spacing'},'pressure')
    first = CaseInput.positive(p.start_Pa,'start_Pa');
    last = CaseInput.positive(p.end_Pa,'end_Pa');
    % Use the desktop grid defaults within the requested pressure range.
    if ~isfield(p,'points')
        p.points = 100;
        review.warnings{end+1} = 'Number of pressure points not specified. Using 100 points.';
    end
    if ~isfield(p,'spacing')
        p.spacing = 'linear';
        if first<1
            p.spacing = 'log';
        end
        review.warnings{end+1} = ['Pressure spacing not specified. Using ' p.spacing ' spacing.'];
    end
    p.points = CaseInput.count(p.points,'points');
    p.spacing = CaseInput.text(p.spacing,'spacing');
    if ~ismember(p.spacing,{'linear','log'}) || last<=first || p.points<2 || ...
            (strcmp(p.spacing,'linear') && first<1) || (strcmp(p.spacing,'log') && last>1e10)
        error('AIM:InvalidGrid',['Choose increasing endpoints and at least two points. ' ...
            'Linear starts at 1 Pa or above. Log ends at 1e10 Pa or below.'])
    end
    p.start_Pa = first;
    p.end_Pa = last;
    settings.data.pressure = p;
    check.field = 'components';
    components = request.components;
    if isstruct(components)
        components = num2cell(components);
    end
    n = numel(components);
    if ~iscell(components) || ~isvector(components) || n<2
        error('AIM:InvalidMixture','Supply at least two mixture components.')
    end
    if nargin==5
        % The workflow checks coefficients after the selected models have run.
        records = planned;
    else
        job.params = zeros(9,n);
        for k = 1:n
            check.field = sprintf('components(%d)',k);
            [records(k),job.params(:,k)] = aim.api.inputs.mixture_component( ...
                components{k},job.root,check.field);
        end
    end
    for k = 1:n
        check.field = sprintf('components(%d)',k);
        if strcmp(settings.method,'EDSL') && ~ismember(records(k).model,{'SS-Langmuir','DS-Langmuir'})
            error('AIM:IncompatibleModel','EDSL requires SS-Langmuir or DS-Langmuir for every component.')
        end
        if records(k).temperature_K~=records(1).temperature_K
            error('AIM:TemperatureMismatch','Use pure-component fits at the same temperature.')
        end
        if isempty(records(k).pressure_range_Pa)
            review.warnings{end+1} = [records(k).name ' has no measured pressure range. Extrapolation is unknown.'];
        end
    end
    check.field = 'components';
    if numel(unique(lower(string({records.name}))))~=n
        error('AIM:DuplicateComponent','Use distinct component names.')
    end
    check.field = 'normalize';
    normalize = CaseInput.option(request,'normalize',false);
    y = [records.feed_fraction];
    if ~islogical(normalize) || ~isscalar(normalize) || ~isfinite(sum(y)) || sum(y)<=0 || ...
            (~normalize && abs(sum(y)-1)>1e-10)
        error('AIM:FeedTotal','Use fractions summing to one, or set normalize to true for a positive total.')
    end
    settings.data.components = records;
    settings.data.normalize = normalize;
    settings.data.composition = y;
    if normalize
        settings.data.composition = y/sum(y);
    end
    settings.data.temperature_K = records(1).temperature_K;
    check.field = 'outputs';
    settings.outputs = CaseInput.outputs(request,{'mixture','blmix'});
end
