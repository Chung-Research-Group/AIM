function available = multistart_available()
%MULTISTART_AVAILABLE Check whether this copy of AIM can use MultiStart.
    if ~isdeployed
        available = ~isempty(which('MultiStart')) && license('test','GADS_Toolbox');
        return
    end

    % Runtime users rely on the solver included in the application.
    try
        MultiStart();
        available = true;
    catch
        available = false;
    end
end
