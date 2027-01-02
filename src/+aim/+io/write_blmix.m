function write_blmix(filename,r,take)
%WRITE_BLMIX Save selected mixture loadings in the native MixPred format.
    [fid,msg] = fopen(filename,'w');
    if fid<0
        error('AIM:CannotExport','%s',msg)
    end
    cleanup = onCleanup(@() fclose(fid));
    line = repmat('*',1,74);
    border = repmat('*',1,20);
    fprintf(fid,'%s\n%sMixPred MIXTURE UPTAKES%s\n%s\n\n',line,border,border,line);
    fprintf(fid,'Pressure (Pa)\t\t%s\n\n',strjoin(strcat(r.names(take),' (mol/kg)'),sprintf('\t\t')));
    fmt = ['%.17g' repmat('\t\t%.17g',1,nnz(take)) '\n'];
    fprintf(fid,fmt,[r.pressure,r.loading(:,take)]');
    fprintf(fid,'\n%s\n\n',line);
end
