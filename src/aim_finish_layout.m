function aim_finish_layout(fig, ui)
%AIM_FINISH_LAYOUT Keep the model and primary controls visible on resize.
    set(findobj(fig, '-property','FontName'), 'FontName', ui.font);
    fig.AutoResizeChildren = 'off';
    panel = [];
    if isfield(ui,'ModelPanel')
        % Use the resized panel's lower edge. MATLAB considers a partly
        % visible panel in view even when the last equation line is hidden.
        panel = ui.ModelPanel;
        panel.SizeChangedFcn = @(panel,~) scroll(panel.Parent,1,min(1,panel.Position(2)));
    end
    fig.SizeChangedFcn = @(fig,~) keep_controls_visible(fig,panel);
end

function keep_controls_visible(fig, panel)
    % Leave room for three equation lines, the action row and plot controls.
    minimum = [880 535];
    if strcmp(fig.WindowState, 'normal') && any(fig.Position(3:4) < minimum)
        fig.Position(3:4) = max(fig.Position(3:4), minimum);
    end
    if ~isempty(panel)
        scroll(panel.Parent,panel);
    end
end
