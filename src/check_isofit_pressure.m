function [reason, range] = check_isofit_pressure(pressure, p0)
%CHECK_ISOFIT_PRESSURE Check the scale before fitting a model that uses P/P0.
%   An empty scale means unknown. Pass 1 explicitly for relative pressure.
    reason = '';
    range = [];
    if isempty(p0)
        reason = 'Missing P0';
    elseif ~isnumeric(p0) || ~isscalar(p0) || ~isreal(p0) || ~isfinite(p0) || p0 <= 0
        reason = 'Invalid P0';
    elseif ~isempty(pressure)
        range = [min(pressure(:)), max(pressure(:))] ./ p0;
        if range(2) > 1
            reason = 'P/P0 exceeds 1';
        end
    end
end
