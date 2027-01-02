function [names, starts] = isofit_algorithms()
%ISOFIT_ALGORITHMS Algorithm IDs follow this order in the IsoFit workspace.
    names = {'trust-region-reflective','levenberg-marquardt','interior-point'};
    starts = 1000;
end
