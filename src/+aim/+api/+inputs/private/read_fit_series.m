function [data,meta,path] = read_fit_series(input,root,check)
%READ_FIT_SERIES Check one pressure and uptake file against its declarations.
    import aim.api.CaseInput
    check.field = 'data.file';
    filename = CaseInput.text(input.file,check.field);
    path = aim.api.case_path(filename,root);
    check.field = 'data.columns';
    columns = CaseInput.text(CaseInput.option(input,'columns','P,q'),check.field);
    if ~ismember(columns,{'P,q','P,q,error'})
        error('AIM:InvalidColumns','Use P,q or P,q,error for the declared data columns.')
    end
    check.field = 'data.file';
    [data,meta] = read_case_data(path,columns);
    meta.columns = columns;
    meta.component = '';
    meta.adsorbent = '';
    if isfield(input,'component')
        check.field = 'data.component';
        meta.component = CaseInput.component_name(input.component);
    end
    if isfield(input,'adsorbent')
        check.field = 'data.adsorbent';
        meta.adsorbent = CaseInput.text(input.adsorbent,'adsorbent');
    end
    check.field = 'data.pressure_basis';
    basis = CaseInput.text(input.pressure_basis,check.field);
    if ~ismember(basis,{'absolute','relative'})
        error('AIM:InvalidBasis','Choose absolute or relative pressure.')
    end
    meta.file = filename;
    meta.pressure_basis = basis;
    relative = strcmp(basis,'relative');
    if relative && isempty(meta.pressure_unit)
        meta.pressure_unit = 'P/P0';
    end
    for key = {'pressure_unit','uptake_unit','temperature_K','saturation_pressure'}
        name = key{1};
        check.field = ['data.' name];
        if isfield(input,name)
            value = input.(name);
            if endsWith(name,'_unit')
                value = CaseInput.text(value,check.field);
            else
                value = CaseInput.number(value,check.field);
                if value <= 0
                    error('AIM:InvalidMetadata','%s must be positive.',check.field)
                end
            end
            if ~isempty(meta.(name)) && ~isequaln(meta.(name),NaN) && ~isequal(meta.(name),value)
                error('AIM:MetadataConflict','%s conflicts with the data file. Check the units and value.',check.field)
            end
            meta.(name) = value;
        end
    end

    % An omitted temperature is empty in both the live and saved review.
    if isnan(meta.temperature_K)
        meta.temperature_K = [];
    end
    check.field = 'data.pressure_unit';
    relative_unit = ismember(lower(strrep(meta.pressure_unit,' ','')),{'p/p0','p/p₀','p/p_0'});
    if relative ~= relative_unit
        error('AIM:InvalidBasis','Use P/P0 for relative pressure or a physical unit for absolute pressure.')
    end
    meta.observations = size(data,1);
    meta.pressure_range = [min(data(:,1)),max(data(:,1))];
end
