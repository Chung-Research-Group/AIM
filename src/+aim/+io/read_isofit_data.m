function [data, pressure_unit, loading_unit, p0, temperature, temperature_unit] = read_isofit_data(filename,read_p0)
%READ_ISOFIT_DATA Read a single pressure and uptake pair of columns.
    if nargin < 2
        read_p0 = true;
    end
    if ~isfile(filename)
        error('AIM:MissingFile', 'Cannot find %s.', filename)
    end

    % Start each import with its own metadata, even after a relative-pressure fit.
    p0 = [];
    [~, ~, extension] = fileparts(filename);
    switch lower(extension)
        case '.aif'
            file = parse_aif(filename);
            p = find(strcmpi(file.loop_keys, '_adsorp_pressure'), 1);
            q = find(strcmpi(file.loop_keys, '_adsorp_amount'), 1);
            sat = find(strcmpi(file.loop_keys, '_adsorp_p0'), 1);
            if isempty(p) || isempty(q) || isempty(file.loop_data)
                error('AIM:InvalidAIF', 'Provide _adsorp_pressure and _adsorp_amount in the first AIF loop.')
            end
            if size(file.loop_data, 2) ~= numel(file.loop_keys)
                error('AIM:InvalidAIF', 'Check the number of values in each AIF loop row.')
            end
            data = file.loop_data(:, [p q]);
            if read_p0 && ~isempty(sat)
                p0 = file.loop_data(1, sat);
                if any(file.loop_data(:,sat) ~= p0)
                    error('AIM:InconsistentSaturationPressure', ...
                        'IsoFit requires the same _adsorp_p0 in every row. Check the AIF file.')
                end
            end
            pressure_unit = metadata(file.meta_data, "_units_pressure");
            loading_unit = metadata(file.meta_data, "_units_loading");
            temperature = str2double(metadata(file.meta_data, "_exptl_temperature"));
            temperature_unit = metadata(file.meta_data, "_units_temperature");

        case {'.csv', '.dat', '.txt', '.xlsx'}
            if strcmpi(extension, '.xlsx')
                file = first_sheet(filename);
            else
                file = parse_file(filename);
            end
            data = file.data;
            pressure_unit = metadata(file.meta_data, "#units_pressure");
            loading_unit = metadata(file.meta_data, "#units_loading");
            temperature = str2double(metadata(file.meta_data, "#temperature"));
            temperature_unit = metadata(file.meta_data, "#units_temperature");
            if read_p0 && isConfigured(file.meta_data) && isKey(file.meta_data,"#sat_pressure")
                p0 = str2double(metadata(file.meta_data,"#sat_pressure"));
            end

        otherwise
            error('AIM:InvalidFormat', 'Select a CSV, TXT, DAT, XLSX or AIF file.')
    end

    if isempty(data) || size(data, 2) < 2 || ~isreal(data) || any(~isfinite(data), 'all')
        error('AIM:InvalidIsothermData', 'Each row needs a finite pressure and gas uptake.')
    end
    if any(data(:, 1) < 0)
        error('AIM:InvalidPressure', 'Check the input file for negative pressures.')
    end
    if ~isempty(p0) && (~isreal(p0) || ~isfinite(p0) || p0 <= 0)
        error('AIM:InvalidSaturationPressure', 'Specify a positive saturation pressure.')
    end
end

function value = metadata(tags, key)
    value = '';
    if isConfigured(tags) && isKey(tags, key) && ~ismissing(tags(key))
        value = char(strip(tags(key)));
        if numel(value) >= 2 && ismember(value(1), ['"' '''']) && value(1) == value(end)
            value = value(2:end-1);
        end
    end
end

function file = first_sheet(filename)
    % Accept metadata in one cell ("#units_pressure Pa") or in adjacent cells.
    cells = readcell(filename, 'Sheet', 1);
    if size(cells, 2) < 2
        error('AIM:InvalidSheet', 'Put pressure and gas uptake in the first two columns of sheet 1.')
    end
    file.meta_data = dictionary;
    cells = cells(:, 1:2);
    values = string(cells);
    values(ismissing(values)) = "";
    numbers = str2double(values);
    % string() rounds numeric cells. Keep the workbook precision for fitting.
    numeric = cellfun(@isnumeric, cells);
    numbers(numeric) = cell2mat(cells(numeric));
    first = find(any(~isnan(numbers), 2) & ~startsWith(strip(values(:, 1)), "#"), 1);
    if isempty(first)
        error('AIM:InvalidSheet', 'No observations found on sheet 1.')
    end
    for i = 1:first-1
        if numeric(i,2)
            values(i,2) = sprintf('%.17g', numbers(i,2));
        end
        line = strip(join(values(i, :)));
        if startsWith(line, "#")
            parts = split(line);
            file.meta_data(parts(1)) = join(parts(2:end));
        end
    end
    file.data = numbers(first:end, :);
end
