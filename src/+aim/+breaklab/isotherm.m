function [data,indices,formula,height] = isotherm(s,k)
%ISOTHERM Use the same named coefficients in the editor and overview.
    p = s.IsothermParams(:,k);
    models = aim.isotherm_models();
    [names,units,meaning,formula,height] = aim.fit.isofit_parameters(models{p(1)},'Pa','mol/kg');
    indices = (2:numel(names)+1)';
    if s.CalcMode
        names = [names;{'dH';'T_ref'}];
        units = [units;{'kJ/mol';'K'}];
        meaning = [meaning;{'Heat of adsorption';'Reference temperature'}];
        indices = [indices;8;9];
    end
    data = [names,num2cell(p(indices)),units,meaning];
end
