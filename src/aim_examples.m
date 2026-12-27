function examples = aim_examples(module)
%AIM_EXAMPLES Input selections shared by the launcher and each workspace.
    root = fileparts(fileparts(mfilename('fullpath')));
    data = fullfile(root,'input-files');
    cases = fullfile(root,'manuscript_data');
    iso = fullfile(cases,'Section-8.2-BreakLab Isothermal Case Study');
    thermal = fullfile(cases,'Section-8.4-BreakLab NonIsothermal Case Study');
    folder = 'BreakLab Breaktrhough Simulation';

    examples = struct('Module',{'IsoFit','HeatFit','MixPred','BreakLab','BreakLab'}, ...
        'Name',{'CO2 on MOF-801 at 298 K','CO2 at 273, 298 and 323 K', ...
        'CH4 / CO2','CO2 / CH4 / He','CO2 / N2 / H2 / He'});
    examples(1).Files = {fullfile(data,'CO2_MOF-801_298.csv')};
    examples(2).Files = fullfile(data,{'CO2_MOF-801_273.csv','CO2_MOF-801_298.csv','CO2_MOF-801_323.csv'});
    examples(3).Files = fullfile(iso,'IsoFit Isotherm Fitting',{'CH4.bliso','CO2.bliso'});
    examples(4).Files = {fullfile(iso,folder,'CO2_CH4_He_BreakLabSimConfig.json')};
    examples(5).Files = {fullfile(thermal,folder,'10cm3_10bar_25C_15_BreakLabSimConfig.json')};
    if nargin
        examples = examples(strcmp({examples.Module},module));
    end
end
