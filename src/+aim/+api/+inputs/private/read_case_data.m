function [data, meta] = read_case_data(filename,columns)
%READ_CASE_DATA Check every source row before using the IsoFit importer.
%   The interactive importer accepts extra columns and can skip text rows.
%   Check every column declared by the case, including optional error data.
    [~,~,ext] = fileparts(filename);
    if ~ismember(lower(ext),{'.csv','.txt','.dat'})
        error('AIM:InvalidFormat','Use a CSV, TXT or DAT file for a fitting case.')
    end
    [fid,message] = fopen(filename,'rb');
    if fid < 0
        error('AIM:MissingFile','Cannot read the observations. %s',message)
    end
    cleanup = onCleanup(@() fclose(fid));
    bytes = fread(fid,Inf,'*uint8').';
    meta.sha256 = aim.api.case_checksum(bytes);
    rows = splitlines(string(native2unicode(bytes,'UTF-8')));
    checked = zeros(numel(rows),2);
    count = 0;
    tags = {'#units_pressure','#units_loading','#units_temperature','#temperature','#sat_pressure'};
    seen = false(size(tags));
    number = '[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?';
    pair = ['^(' number ')(?:\s*,\s*|\s+)(' number ')$'];
    with_error = strcmp(columns,'P,q,error');
    header = false;
    if with_error
        pair = ['^(' number ')\s*,\s*(' number ')\s*,\s*(' number ')$'];
    end
    for i = 1:numel(rows)
        row = char(strip(rows(i)));
        if isempty(row)
            continue
        end
        if startsWith(row,'#')
            entry = regexp(row,'^(\S+)\s+(.+)$','tokens','once');
            if isempty(entry) || ~ismember(entry{1},tags)
                error('AIM:InvalidMetadata','Line %d has an unknown or incomplete metadata tag.',i)
            end
            key = strcmp(entry{1},tags);
            if any(seen(key)) || contains(entry{2},',')
                error('AIM:InvalidMetadata','Line %d needs a single unambiguous %s value.',i,entry{1})
            end
            seen(key) = true;
            if ismember(entry{1},{'#sat_pressure','#temperature'})
                value = str2double(entry{2});
                if isempty(regexp(entry{2},['^' number '$'],'once')) || ~isfinite(value) || value <= 0
                    error('AIM:InvalidMetadata','Line %d needs a positive numeric %s.',i,entry{1})
                end
            end
            continue
        end
        if with_error && count==0 && ~header && strcmp(row,columns)
            header = true;
            continue
        end
        tokens = regexp(row,pair,'tokens','once');
        values = str2double(tokens);
        if with_error && (numel(values)~=3 || ~isfinite(values(3)) || values(3)<0)
            error('AIM:InvalidRow','Line %d needs pressure, uptake and a nonnegative finite error.',i)
        end
        if numel(values) ~= 2+with_error || any(~isfinite(values)) || values(1) < 0
            error('AIM:InvalidRow', ...
                'Line %d needs a nonnegative pressure and a finite uptake. Use a decimal point.',i)
        end
        count = count + 1;
        checked(count,:) = values(1:2);
    end

    [data,meta.pressure_unit,meta.uptake_unit,meta.saturation_pressure, ...
        meta.temperature_K,unit] = aim.io.read_isofit_data(filename);
    if ~isequal(data,checked(1:count,:))
        error('AIM:InvalidRow','IsoFit could not read every row exactly. Check the pressure and uptake columns.')
    end
    if (~isempty(unit) && ~strcmp(unit,'K')) || (isfinite(meta.temperature_K) && isempty(unit))
        error('AIM:InvalidMetadata','Use #units_temperature K with #temperature.')
    end
end
