function [solution,completed,checkpoint] = simulate_breakthrough(inputs,progress,restart)
%SIMULATE_BREAKTHROUGH Accept partial output and preserve the caller's warning settings.
    % Let ode15s return the accepted time points when it cannot advance.
    original = warning('on','MATLAB:ode15s:IntegrationTolNotMet');
    restore = onCleanup(@() warning(original));
    [solution,completed,checkpoint] = Adsorption_Breakthrough_case(inputs,progress,restart);
    if numel(solution.t)<2 || ~isfinite(solution.t(end)) || solution.t(end)<=solution.t(1)
        error('AIM:NoSimulationOutput','No data beyond the starting time.')
    end
end
