function names = isotherm_models(module)
%ISOTHERM_MODELS Return the mixture models or the full IsoFit list.
    % The order of the first nine models defines the mixture input indices.
    names = {'SS-Langmuir','DS-Langmuir','SS-Langmuir-Freundlich', ...
        'DS-Langmuir-Freundlich','Quadratic','Temkin','BET','Sips','Toth'};
    if nargin && strcmp(module,'IsoFit')
        names = [names, {'Structural-Transition-Adsorption','Dubinin-Astakhov','Klotz','Do-Do'}];
    end
end
