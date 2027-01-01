function write_case_json(folder,file,value)
    [fid,message] = fopen(fullfile(folder,file),'w','n','UTF-8');
    if fid < 0
        error('AIM:CannotExport','Cannot create %s. %s',file,message)
    end
    cleanup = onCleanup(@() fclose(fid));
    fprintf(fid,'%s\n',jsonencode(value,'PrettyPrint',true));
    [message,code] = ferror(fid);
    if code ~= 0
        error('AIM:CannotExport','Cannot write %s. %s',file,message)
    end
end
