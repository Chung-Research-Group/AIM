function write_breaklab_config(file,s)
%WRITE_BREAKLAB_CONFIG Save the native column-major isotherm parameter array.
    s.IsothermParams = s.IsothermParams(:);
    writestruct(s,file,'FileType','json','PrettyPrint',true,'PreserveInfAndNaN',true);
end
