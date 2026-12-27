function aim_write_table(file, data, headers)
%AIM_WRITE_TABLE Use the same numeric export formats in MixPred and BreakLab.
    [~,~,ext] = fileparts(file);
    % A uitable returns its column names as a column vector.
    headers = reshape(headers,1,[]);
    switch lower(ext)
        case '.csv'
            delimiter = ',';
        case '.txt'
            delimiter = sprintf('\t');
        case '.xlsx'
            results = array2table(data,'VariableNames',headers);
            writetable(results,file,'WriteMode','replacefile');
            return
        otherwise
            error('AIM:InvalidExportFormat','Choose a CSV, TXT or XLSX file.')
    end

    % Let MATLAB quote the headers. Use 17 significant digits for doubles.
    writecell(headers,file,'Delimiter',delimiter);
    [fid,message] = fopen(file,'at');
    if fid < 0
        error('AIM:CannotExport','Cannot write the results. %s',message)
    end
    cleanup = onCleanup(@() fclose(fid));
    format = [repmat(['%.17g' delimiter],1,size(data,2)-1) '%.17g\n'];
    % Limit the temporary transpose for large BreakLab simulations.
    rows = max(1,floor(1e6/size(data,2)));
    for first = 1:rows:size(data,1)
        last = min(first+rows-1,size(data,1));
        fprintf(fid,format,data(first:last,:).');
    end
end
