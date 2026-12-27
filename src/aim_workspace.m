function ui = aim_workspace(fig, module, action)
%AIM_WORKSPACE Common layout for the AIM interface previews.
    ui.blue = [29 95 167] / 255;
    ui.ink = [32 43 56] / 255;
    ui.muted = [82 97 115] / 255;
    ui.green = [35 122 75] / 255;
    ui.amber = [153 96 0] / 255;
    ui.red = [191 48 48] / 255;
    ui.font = 'Helvetica';
    paper = [1 1 1];
    background = [244 246 248] / 255;

    fig.Name = ['AIM  |  ' module];
    fig.Tag = ['AIM.' module];
    fig.Icon = fullfile(fileparts(mfilename('fullpath')), 'AIM_logo.png');
    fig.Color = background;
    if isprop(fig, 'Theme')
        fig.Theme = 'light';
    end

    % Keep actions and status in view while the settings scroll.
    body = uigridlayout(fig, [3 2]);
    body.ColumnWidth = {334, '1x'};
    body.RowHeight = {50, '1x', 28};
    body.BackgroundColor = background;
    body.RowSpacing = 8;

    header = uigridlayout(body, [1 6]);
    header.Layout.Column = [1 2];
    header.ColumnWidth = {34, 46, 98, '1x', 105, 65};
    header.BackgroundColor = paper;
    header.Padding = [12 8 12 8];
    ui.Home = uiimage(header,'ImageSource',fig.Icon,'Tooltip','Return to AIM', ...
        'ImageClickedFcn',@open_launcher);
    uihyperlink(header,'Text','AIM','FontSize',21,'FontWeight','bold','FontColor',ui.blue, ...
        'Tooltip','Return to AIM','HyperlinkClickedFcn',@open_launcher);
    uilabel(header, 'Text', module, 'FontSize', 19, 'FontWeight', 'bold', 'FontColor', ui.ink);
    info = aim_grid(header, {'1x',0});
    info.RowSpacing = 0;
    ui.Folder = uilabel(info, 'Text', '', 'FontColor', ui.muted, 'HorizontalAlignment', 'right');
    ui.Stale = uilabel(info, 'Text','Inputs changed. Results and exports use the last successful run.', ...
        'HorizontalAlignment','center','FontColor',ui.amber,'BackgroundColor',[1 .95 .81], ...
        'FontWeight','bold','Visible','off','Tooltip',['Run ' action ' to update the results.']);
    ui.Stale.Layout.Row = 1;
    info.RowHeight = {'1x'};
    ui.Workspace = uibutton(header, 'Text', 'Workspace...', 'BackgroundColor', paper);
    ui.Help = uibutton(header, 'Text', 'Help', 'BackgroundColor', paper);
    ui.Help.ButtonPushedFcn = @(~,~) uialert(fig,aim_preview_help(module), ...
        ['Using ' module],'Interpreter','html','Icon','info');
    fitting = ismember(module, {'IsoFit','HeatFit'});
    left = uigridlayout(body, [2 1]);
    left.Layout.Row = 2;
    left.Layout.Column = 1;
    left.Padding = [0 0 0 0];
    left.RowSpacing = 4;
    left.BackgroundColor = paper;
    if fitting
        left.RowHeight = {'1x', 90};
    else
        left.RowHeight = {0, '1x', 44};
        ui.Pinned = aim_grid(left, {0});
        ui.Pinned.Padding = [14 8 14 0];
    end
    ui.Inputs = uigridlayout(left, [1 1], 'Scrollable', 'on');
    ui.Inputs.Padding = [14 8 14 8];
    ui.Inputs.RowSpacing = 6;
    ui.Inputs.BackgroundColor = paper;

    actions = uigridlayout(left, [1 3]);
    actions.BackgroundColor = paper;
    actions.Padding = [14 8 14 0];
    actions.ColumnSpacing = 6;
    actions.ColumnWidth = {53, '1x', 133};
    ui.Reset = uibutton(actions, 'Text', 'Reset', 'BackgroundColor', paper);
    ui.Run = uibutton(actions, 'Text', action, 'FontSize', 14, 'FontWeight', 'bold', ...
        'BackgroundColor', ui.blue, 'FontColor', paper, 'Enable', 'off');
    ui.Export = uibutton(actions, 'Text', 'Export', 'Enable', 'off', 'BackgroundColor', paper);
    if fitting
        actions.RowHeight = {44, 32};
        actions.RowSpacing = 6;
        ui.Export.Layout.Row = 2;
        ui.Export.Layout.Column = 2;
        ui.Reset.Layout.Row = 2;
        ui.Run.Layout.Column = [1 2];
        ui.Run.FontSize = 16;
        actions.ColumnWidth = {'1x', '1x'};
    end

    ui.Main = uigridlayout(body, [2 1]);
    ui.Main.Layout.Row = 2;
    ui.Main.Layout.Column = 2;
    ui.Main.Padding = [0 0 0 0];
    ui.Main.RowSpacing = 8;
    ui.Main.RowHeight = {'3x', '2x'};
    ui.Main.BackgroundColor = background;

    footer = uigridlayout(body, [1 2]);
    footer.Layout.Row = 3;
    footer.Layout.Column = [1 2];
    footer.Padding = [6 0 6 0];
    footer.ColumnWidth = {'1x', 210};
    footer.BackgroundColor = background;
    ui.Status = uilabel(footer, 'Text', '', 'FontColor', ui.ink);
    ui.Details = uilabel(footer, 'Text', '', 'HorizontalAlignment', 'right', 'FontColor', ui.muted);
end

function open_launcher(~,~)
    main = Main_app();
    fig = main.AIMUIFigure;
    aim_restore_window(fig,fig.WindowStyle,fig.WindowState);
end
