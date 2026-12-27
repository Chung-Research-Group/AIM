function formats = aim_result_formats(values)
%AIM_RESULT_FORMATS Keep sortable and exportable table values numeric.
    formats = repmat({'short'},1,size(values,2));
    for k = 1:size(values,2)
        % Use four decimal places in scientific notation for small signals.
        column = abs(values(:,k));
        if any(column > 0 & column < 1e-4)
            formats{k} = 'shortE';
        end
    end
end
