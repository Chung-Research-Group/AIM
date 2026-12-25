function [lower, upper, confidence_level] = confidence_limits(estimate, std_error, alpha)
    %% Two-sided, pointwise confidence limits for the fitted mean
    if nargin < 3 || isempty(alpha)
        alpha = 0.05;
    end
    validateattributes(alpha, {'numeric'}, {'scalar', 'real', '>', 0, '<', 1});

    confidence_level = 1 - alpha;
    critical_value = sqrt(2) * erfcinv(alpha);
    margin = critical_value .* std_error;
    lower = estimate - margin;
    upper = estimate + margin;
end
