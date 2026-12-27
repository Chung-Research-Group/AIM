function text = aim_result_text(value)
%AIM_RESULT_TEXT Format estimates and statistics for display only.
    if ~isscalar(value)
        parts = arrayfun(@aim_result_text,value(:)','UniformOutput',false);
        text = ['[' strjoin(parts,' ') ']'];
    elseif ~isfinite(value)
        text = 'Unavailable';
    elseif (value ~= 0 && abs(value) < 1e-4) || abs(value) >= 1e7
        text = sprintf('%.5e',value);
    elseif value == fix(value)
        text = sprintf('%.0f',value);
    else
        text = sprintf('%.5f',value);
    end
end
