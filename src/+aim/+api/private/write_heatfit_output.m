function file = write_heatfit_output(output,folder,data,fit)
%WRITE_HEATFIT_OUTPUT Keep source rows aligned, with pressure limits for Virial.
    file = [fit.name '_' output '.csv'];
    valid = isfinite(data.P);
    [row,series] = find(valid);
    series = series(:);
    temperature = reshape(data.T(series),[],1);
    base = [series,row(:),temperature,reshape(data.P(valid),[],1),reshape(data.q(valid),[],1)];
    headers = {'series','row','temperature_K','pressure','uptake'};
    virial = strcmp(fit.name,'Virial');
    switch output
        case 'heat'
            h = fit.dH(:)/1000;
            lo = fit.dH_lower(:)/1000;
            hi = fit.dH_upper(:)/1000;
            values = [h,lo,hi,-h,-hi,-lo];
            headers = {'dH_kJ_mol','lower_95','upper_95','minus_dH_kJ_mol','plot_lower_95','plot_upper_95'};
            if virial
                values = [base,values];
                headers = [{'series','row','temperature_K','pressure','uptake'},headers];
            end
        case 'residuals'
            values = [base,reshape(fit.predicted(valid),[],1),reshape(fit.residuals(valid),[],1)];
            if virial
                headers = [headers,{'fitted_pressure','ln_pressure_residual'}];
            else
                headers = [headers,{'fitted_uptake','uptake_residual'}];
            end
        case 'pointwise_ci'
            values = [base,reshape(fit.predicted(valid),[],1),reshape(fit.prediction_se(valid),[],1), ...
                reshape(fit.CI_lower(valid),[],1),reshape(fit.CI_upper(valid),[],1)];
            if virial
                headers = [headers,{'fitted_pressure','ln_pressure_se','pressure_lower_95','pressure_upper_95'}];
            else
                headers = [headers,{'fitted_uptake','uptake_se','uptake_lower_95','uptake_upper_95'}];
            end
    end
    aim.io.write_table(fullfile(folder,file),values,headers)
end
