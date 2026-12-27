function [data,indices,formula,height] = breaklab_isotherm(s,k)
%BREAKLAB_ISOTHERM Use the same named coefficients in the editor and overview.
    p = s.IsothermParams(:,k);
    models = aim_isotherm_models();
    [names,units,meaning,formula,height] = isofit_parameters(models{p(1)},'Pa','mol/kg');
    indices = (2:numel(names)+1)';
    if s.CalcMode
        names = [names;{'dH';'T_ref'}];
        units = [units;{'kJ/mol';'K'}];
        meaning = [meaning;{'Heat of adsorption';'Reference temperature'}];
        indices = [indices;8;9];
    end
    data = [names,num2cell(p(indices)),units,meaning];
end
