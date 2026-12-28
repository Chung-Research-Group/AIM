function write_bliso(filename, fit)
%WRITE_BLISO Preserve the IsoFit parameter file read by MixPred and BreakLab.
    if strcmp(fit.name,'Virial')
        b = numel(fit.fitted_params)-fit.num_a;
        info.name_params = cellstr(["a_"+(0:fit.num_a-1), "b_"+(0:b-1)]);
    else
        info = iso_params_parsing(fit.name, fit.fitted_params);
    end
    [fid, message] = fopen(filename, 'w');
    if fid < 0
        error('AIM:CannotExport', 'Cannot write the isotherm file. %s', message)
    end
    cleanup = onCleanup(@() fclose(fid));

    if isfield(fit,'dH')
        line = repmat('*',1,73);
        border = repmat('*',1,20);
        fprintf(fid,'%s\n%sHeatFit ISOTHERM FITTING RESULTS%s\n%s\n\n',line,border,border,line);
        fprintf(fid,'Isotherm Model: %s\n\n',fit.name);
        if isfield(fit,'T_ref')
            fprintf(fid,'Reference Temperature: %.17g\n\n',fit.T_ref);
        else
            fprintf(fid,'Reference Temperature: None\n\n');
        end
        fprintf(fid,'Isotherm fit RMSE:\t%.17g\nIsotherm fit r^2:\t%.17g\n',fit.RMSE,fit.r2);
        if isfield(fit,'dH_RMSE')
            fprintf(fid,'dH fit RMSE:\t%.17g\n',fit.dH_RMSE);
        end
        fprintf(fid,'\nParameters\n');
    else
        line = repmat('*', 1, 74);
        border = repmat('*', 1, 21);
        fprintf(fid, '%s\n%sIsoFit ISOTHERM FITTING RESULTS%s\n%s\n\n', line, border, border, line);
        fprintf(fid, 'Isotherm Model: %s\n\n',fit.name);
        if isfield(fit,'P_saturation')
            if isfield(fit,'pressure_basis')
                fprintf(fid,'Pressure data: %s\nPressure unit: %s\nP0 source: %s\n', ...
                    fit.pressure_basis,fit.pressure_unit,fit.pressure_source);
            end
            fprintf(fid,'P0: %.17g\n\n',fit.P_saturation);
        end
        fprintf(fid, 'RMSE:\t%.17g\nr^2:\t%.17g\n\nParameters\n',fit.RMSE,fit.r2);
    end
    for i = 1:numel(fit.fitted_params)
        fprintf(fid, '%s\t\t%.17g \x00b1 %.17g\n', info.name_params{i}, ...
            fit.fitted_params(i), fit.std_error(i));
    end
    if isfield(fit,'dH_inf')
        fprintf(fid,'dH_inf\t\t%.17g \x00b1 %.17g\n',fit.dH_inf/1000,fit.dH_inf_std_error/1000);
    elseif isfield(fit,'dH')
        fprintf(fid,'dH\t\t%.17g \x00b1 %.17g\n',fit.dH/1000,fit.dH_std_error/1000);
    end
    fprintf(fid, '\n%s\n\n', line);
end
