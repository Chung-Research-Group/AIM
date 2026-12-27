function cleanup = aim_file_dialog(fig)
%AIM_FILE_DIALOG Keep the active module above the desktop until the picker returns.
    state = fig.WindowState;
    style = fig.WindowStyle;
    cleanup = onCleanup(@() aim_restore_window(fig, style, state));
    if fig.Visible
        fig.WindowStyle = 'modal';
        focus(fig);
    end
end
