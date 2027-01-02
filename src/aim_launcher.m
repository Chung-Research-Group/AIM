function aim_launcher(app)
%AIM_LAUNCHER Connect the App Designer home screen to the four workspaces.
    fig = app.AIMUIFigure;
    if isprop(fig,'Theme')
        fig.Theme = 'light';
    end
    fig.AutoResizeChildren = 'off';
    fig.SizeChangedFcn = @resize;
    movegui(fig,'center');

    folders = aim.paths();
    buttons = [app.IsoFitButton,app.HeatFitButton,app.MixPredButton,app.BreakLabButton];
    descriptions = {'Fit a pure-component isotherm<br>at one temperature.', ...
        'Estimate isosteric heat from<br>isotherms at several temperatures.', ...
        'Predict mixture adsorption from<br>pure-component isotherms.', ...
        'Simulate breakthrough in a<br>fixed-bed adsorption column.'};
    for k = 1:numel(buttons)
        button = buttons(k);
        name = button.Text;
        button.Icon = fullfile(folders.icons,[name '.svg']);
        button.HorizontalAlignment = 'left';
        button.FontWeight = 'normal';
        button.Interpreter = 'html';
        button.Text = ['<p style="font-size:24px;color:#1D5FA7"><strong>' name '</strong></p>' ...
            '<p style="font-size:15px;color:#42536A">' descriptions{k} '</p>'];
        button.Tooltip = ['Open ' name ' or return to its window'];
        button.ButtonPushedFcn = @(~,~) open_module(fig,name,{});
    end

    examples = aim.examples();
    app.ExampleDropDown.Items = strcat({examples.Module},{'  |  '},{examples.Name});
    app.OpenExampleButton.ButtonPushedFcn = @(~,~) open_example(fig,app.ExampleDropDown,examples);
    app.OpenExampleButton.Tooltip = 'Load the example inputs without running a calculation';
    app.CitationLink.HyperlinkClickedFcn = @(~,~) cite_aim(fig);
    app.VersionLabel.Text = ['AIM v' aim.app_version()];
    app.VersionLabel.Tooltip = ['MATLAB ' version];
    app.ClearLink.HyperlinkClickedFcn = @(~,~) aim.recent_files('clear');
    app.ClearLink.Tooltip = 'Clear this session''s list. Files on disk are unaffected.';
    app.RecentDropDown.ValueChangedFcn = @(source,~) show_paths(source);
    app.OpenRecentButton.ButtonPushedFcn = @(~,~) open_recent(fig,app.RecentDropDown);
    setappdata(fig,'RefreshRecentFiles',@() refresh_recent(app));
    fig.Tag = 'AIM.Launcher';
    refresh_recent(app);
end

function resize(fig,~)
    minimum = [810 500];
    if strcmp(fig.WindowState,'normal') && any(fig.Position(3:4)<minimum)
        fig.Position(3:4) = max(fig.Position(3:4),minimum);
    end
end

function refresh_recent(app)
    entries = aim.recent_files();
    available = ~isempty(entries);
    app.ClearLink.Visible = available;
    app.RecentDropDown.Enable = available;
    app.OpenRecentButton.Enable = available;
    % Distinguish identically named files from different directories.
    app.RecentDropDown.ItemsData = [];
    if available
        app.RecentDropDown.Items = {entries.Label};
        app.RecentDropDown.ItemsData = 1:numel(entries);
        app.RecentDropDown.ValueIndex = 1;
        show_paths(app.RecentDropDown);
    else
        app.RecentDropDown.Items = {'No files opened yet'};
        app.RecentDropDown.Tooltip = 'Files you import in this session will appear here.';
    end
end

function show_paths(menu)
    entries = aim.recent_files();
    menu.Tooltip = strjoin(entries(menu.ValueIndex).Files,newline);
end

function open_recent(fig,menu)
    entries = aim.recent_files();
    item = entries(menu.ValueIndex);
    if open_module(fig,item.Module,item.Files)
        aim.recent_files(item.Module,item.Files);
    end
end

function open_example(fig,menu,examples)
    item = examples(menu.ValueIndex);
    open_module(fig,item.Module,item.Files);
end

function loaded = open_module(parent,name,files)
    loaded = false;
    missing = find(~isfile(files),1);
    if ~isempty(missing)
        uialert(parent,['File not found. Check its location and import it again.' newline files{missing}], ...
            ['Cannot open ' name]);
        return
    end

    windows = findall(groot,'Type','figure','Tag',['AIM.' name],'Visible',parent.Visible);
    try
        if isempty(windows)
            switch name
                case 'IsoFit'
                    module = IsoFit([],parent.Visible);
                case 'HeatFit'
                    module = HeatFit([],parent.Visible);
                case 'MixPred'
                    module = MixPred([],parent.Visible);
                case 'BreakLab'
                    module = BreakLab([],parent.Visible);
            end
        else
            module = windows(1).UserData;
        end
        fig = module.UIFigure;
        aim.ui.restore_window(fig,fig.WindowStyle,fig.WindowState);
        if isempty(files)
            return
        end
        if module.Running
            uialert(parent,['Wait for ' name ' to finish before loading new inputs.'],'Calculation in progress');
            return
        end
        if ~isempty(windows) && has_inputs(module,name)
            choice = uiconfirm(fig, ...
                'This replaces the current inputs. Results from the previous run stay available.', ...
                ['Replace ' name ' inputs?'],'Options',{'Replace','Cancel'}, ...
                'DefaultOption',2,'CancelOption',2);
            if ~strcmp(choice,'Replace')
                return
            end
        end
        switch name
            case 'IsoFit'
                module.load_data(files{1});
            case 'HeatFit'
                module.load_data(files);
            case 'MixPred'
                module.add_files(files,true);
            case 'BreakLab'
                module.load_config(files{1});
                examples = aim.examples('BreakLab');
                for k = 1:numel(examples)
                    if isequal(files,examples(k).Files)
                        module.UI.Example.ValueIndex = k;
                    end
                end
        end
        loaded = true;
    catch err
        uialert(parent,err.message,['Cannot open ' name]);
    end
end

function present = has_inputs(module,name)
    switch name
        case {'IsoFit','HeatFit'}
            present = ~isempty(module.UI.Data.Data);
        case 'MixPred'
            present = ~isempty(module.Parameters);
        case 'BreakLab'
            present = ~isequaln(module.Config,Default_Input_Parameters());
    end
end

function cite_aim(fig)
    citation = ['M. Hassan et al., “AIM: A user-friendly GUI workflow program for isotherm fitting, ' ...
        'mixture prediction, isosteric heat of adsorption estimation, and breakthrough simulation,” ' ...
        '<i>Computer Physics Communications</i> <b>319</b> (2026), 109944.<br><br>' ...
        '<a href="https://doi.org/10.1016/j.cpc.2025.109944">doi.org/10.1016/j.cpc.2025.109944</a>'];
    uialert(fig,citation,'Cite AIM','Interpreter','html','Icon','info');
end
