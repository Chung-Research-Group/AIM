function aim_restore_window(fig, style, state)
%AIM_RESTORE_WINDOW Return to the calling app after accepting or cancelling a dialog.
    if ~isgraphics(fig) || ~fig.Visible || fig.BeingDeleted
        return
    end
    if strcmp(state, 'minimized')
        state = 'normal';
    end
    if ~strcmp(fig.WindowState, state)
        fig.WindowState = state;
    end
    if ~strcmp(fig.WindowStyle, style)
        fig.WindowStyle = style;
    end
    drawnow nocallbacks
    figure(fig);
    focus(fig);
    drawnow nocallbacks

    % On Windows a native dialog can leave the desktop in front of the app.
    % A modal editor can also take a moment to release its parent window.
    if ispc && ~isempty(fig.Name) && isscalar(findall(groot,'Type','figure','Name',fig.Name))
        try
            NET.addAssembly('Microsoft.VisualBasic');
            try
                Microsoft.VisualBasic.Interaction.AppActivate(char(fig.Name));
            catch
                pause(0.15)
                Microsoft.VisualBasic.Interaction.AppActivate(char(fig.Name));
            end
        catch
            % Keep MATLAB's focus behaviour when Windows activation is unavailable.
        end
    end
end
