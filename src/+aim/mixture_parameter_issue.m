function requirement = mixture_parameter_issue(name,value)
%MIXTURE_PARAMETER_ISSUE Check an isotherm coefficient for MixPred.
    if ~isreal(value) || ~isfinite(value)
        requirement = 'a finite value';
    elseif value<=0 && (startsWith(name,'n') || strcmp(name,'q_sat') || strcmp(name,'b'))
        requirement = 'a positive value';
    elseif value<0 && ~strcmp(name,'theta')
        requirement = 'a nonnegative value';
    else
        requirement = '';
    end
end
