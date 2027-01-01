function digest = case_file_checksum(path)
%CASE_FILE_CHECKSUM Include input file contents in a validated run.
    [fid,message] = fopen(path,'rb');
    if fid < 0
        error('AIM:MissingFile','Cannot read %s. %s',path,message)
    end
    cleanup = onCleanup(@() fclose(fid));
    hash = java.security.MessageDigest.getInstance('SHA-256');
    while true
        bytes = fread(fid,1048576,'*int8');
        if isempty(bytes)
            break
        end
        hash.update(bytes);
    end
    if ~feof(fid)
        message = ferror(fid);
        error('AIM:MissingFile','Cannot read %s. %s',path,message)
    end
    digest = lower(reshape(dec2hex(typecast(hash.digest(),'uint8'),2).',1,[]));
end
