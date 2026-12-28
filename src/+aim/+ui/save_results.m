function fig = save_results(app, module, variables, names, selected)
%SAVE_RESULTS Choose what to save without changing the displayed plot.
    parent = app.UIFigure;
    style = parent.WindowStyle;
    state = parent.WindowState;
    ui = app.UI;
    fig = uifigure('Name',[module '  |  Save results'],'Visible','off', ...
        'Position',[100 100 480 385],'WindowStyle','modal','CloseRequestFcn',@close_dialog);
    if isprop(fig,'Theme')
        fig.Theme = 'light';
    end
    movegui(fig,'center');
    grid = aim.ui.make_grid(fig,{34,32,32,22,'1x',46,34});
    grid.Padding = [16 12 16 12];
    if ui.Stale.Visible
        uilabel(grid,'Text',ui.Stale.Text,'FontWeight','bold','FontColor',ui.amber, ...
            'BackgroundColor',ui.Stale.BackgroundColor,'HorizontalAlignment','center');
    else
        uilabel(grid,'Text',['Save ' module ' results'],'FontSize',16,'FontWeight','bold');
    end
    formats = {'CSV (.csv)','Excel workbook (.xlsx)','Tab-delimited text (.txt)'};
    extensions = {'.csv','.xlsx','.txt'};
    mixture = strcmp(module,'MixPred');
    if mixture
        formats{end+1} = 'AIM mixture (.blmix)';
        extensions{end+1} = '.blmix';
    end
    row = aim.ui.make_grid(grid,{'1x'},{105,'1x'});
    uilabel(row,'Text','File format');
    format = uidropdown(row,'Items',formats,'ItemsData',extensions, ...
        'Tag','FileFormat','ValueChangedFcn',@options);
    row = aim.ui.make_grid(grid,{'1x'},{105,'1x'});
    uilabel(row,'Text','Contents');
    contents = uidropdown(row,'Items',variables,'Value',selected, ...
        'Tag','Contents','ValueChangedFcn',@options);
    uilabel(grid,'Text','Components  (Ctrl or Shift for multiple)','FontWeight','bold');
    gases = uilistbox(grid,'Items',names,'Multiselect','on','Value',names, ...
        'Tag','Components','ValueChangedFcn',@update_save);
    note = uilabel(grid,'Text','','WordWrap','on','FontColor',ui.muted);
    row = aim.ui.make_grid(grid,{'1x'},{'1x',94,120});
    cancel = uibutton(row,'Text','Cancel','ButtonPushedFcn',@close_dialog);
    cancel.Layout.Column = 2;
    save = uibutton(row,'Text','Save as...','BackgroundColor',ui.blue,'FontColor',[1 1 1], ...
        'FontWeight','bold','ButtonPushedFcn',@save_file);
    set(findobj(fig,'-property','FontName'),'FontName',ui.font);
    options();
    fig.Visible = parent.Visible;

    function options(~,~)
        legacy = strcmp(format.Value,'.blmix');
        contents.Enable = ~legacy;
        if legacy
            contents.Value = 'Mixture uptake';
        end
        choices = names;
        if mixture
            note.Text = 'Save pressure in Pa and the selected results for every pressure point.';
            if legacy
                note.Text = 'AIM mixture files contain pressure in Pa and uptake in mol/kg.';
            end
        elseif strcmp(contents.Value,'Displayed results table')
            choices = {};
            note.Text = 'Save the rows and units currently shown in Results, including any selected profile time.';
        else
            note.Text = 'Save every time and column node. Pressure is in Pa and temperatures are in K.';
            if strcmp(contents.Value,'Molar loadings')
                choices = names(2:end);
            elseif ~ismember(contents.Value,{'Mole fractions','Normalized mole fractions'})
                choices = {};
            end
        end
        if ~isequal(gases.Items,choices)
            gases.Items = choices;
            gases.Value = choices;
        end
        gases.Enable = ~isempty(choices);
        update_save();
    end

    function update_save(~,~)
        save.Enable = ~gases.Enable || ~isempty(gases.Value);
    end

    function save_file(~,~)
        extension = format.Value;
        name = lower(module);
        if ~mixture && app.Partial
            name = [name '_partial'];
        elseif ui.Stale.Visible
            name = [name '_previous'];
        end
        cleanup = aim.ui.file_dialog(fig); %#ok<NASGU>
        [file,folder] = uiputfile({['*' extension],formats{format.ValueIndex}}, ...
            'Save results',fullfile(app.WorkDir,[name extension]));
        clear cleanup
        if isequal(file,0)
            return
        end
        [~,~,ext] = fileparts(file);
        if isempty(ext)
            file = [file extension];
        elseif ~strcmpi(ext,extension)
            uialert(fig,['Use the ' extension ' extension for the selected format.'],'Check file name');
            return
        end
        try
            app.export_data(fullfile(folder,file),contents.Value,gases.Value);
            close_dialog();
        catch err
            uialert(fig,err.message,'Unable to save results');
        end
    end

    function close_dialog(~,~)
        delete(fig);
        aim.ui.restore_window(parent,style,state);
    end
end
