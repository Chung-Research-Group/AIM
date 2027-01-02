function info = capabilities()
%CAPABILITIES Describe this AIM checkout without starting a calculation.
    [info.environment,support] = aim.api.case_environment(struct());
    info.aim_version = aim.app_version();
    info.release = version('-release');
    info.schema_version = 1;
    info.modules = {'IsoFit','HeatFit','MixPred','BreakLab','Workflow'};
    info.isofit_models = aim.isotherm_models('IsoFit');
    info.heatfit_methods = {'Clausius-Clapeyron','Virial'};
    info.loading_models = aim.isotherm_models();
    info.mixture_methods = {'IAST','EDSL'};
    info.edsl_models = info.loading_models(1:2);
    [info.algorithms,info.starts_per_optimizer] = aim.fit.isofit_algorithms();
    info.fitting_available = support.fitting;
    info.multistart_available = support.multistart;
end
