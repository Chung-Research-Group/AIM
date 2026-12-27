function fig = isofit_settings_preview(ui, models, defaults, overrides, apply, return_focus, model)
%ISOFIT_SETTINGS_PREVIEW Edit a copy of the guesses and bounds until Apply.
    if nargin < 7
        model = ui.Model.Value;
    end
    module = 'IsoFit';
    if isfield(ui,'Reference')
        module = 'HeatFit';
    end
    fig = uifigure('Name', [module '  |  Model parameters'], 'Visible', 'off', ...
        'Position', [100 100 820 495], 'WindowStyle', 'modal', 'CloseRequestFcn', @close_editor);
    if isprop(fig, 'Theme')
        fig.Theme = 'light';
    end
    movegui(fig, 'center');
    layout = uigridlayout(fig, [5 1], 'RowHeight', {32, 136, '1x', 35, 33});
    layout.BackgroundColor = [1 1 1];
    header = uigridlayout(layout, [1 2], 'ColumnWidth', {245, '1x'});
    header.Padding = [0 0 0 0];
    header.BackgroundColor = layout.BackgroundColor;
    auto = strcmp(model, 'Auto');
    candidates = models;
    if ~auto
        candidates = {model};
        if ismember('Heat and multiplier',models) && ~strcmp(model,'Virial')
            candidates{end+1} = 'Heat and multiplier';
        end
    end
    selector = uidropdown(header, 'Items', candidates, 'Enable', numel(candidates)>1, 'ValueChangedFcn', @show_model);
    note = uilabel(header, 'FontColor', ui.muted);
    if auto
        note.Text = 'Edit a candidate here. The main model stays on Auto.';
    else
        selector.Value = model;
        note.Text = ['Apply saves these settings. Run ' ui.Run.Text ' to use them.'];
    end
    equation = uilabel(layout, 'Text', '', 'HorizontalAlignment', 'center', 'Interpreter', 'latex');
    params = uitable(layout, 'RowName', {}, 'ColumnEditable', [false false false true true true], ...
        'ColumnName', {'Parameter','Meaning','Unit','Initial guess','Lower bound','Upper bound'}, ...
        'ColumnWidth', {105, 167, 105, '1x', '1x', '1x'}, 'CellEditCallback', @edit_value);
    message = uilabel(layout, 'Text', '', 'WordWrap', 'on', 'FontColor', ui.red);
    actions = uigridlayout(layout, [1 4], 'ColumnWidth', {153, '1x', 95, 105});
    actions.BackgroundColor = layout.BackgroundColor;
    actions.Padding = [0 0 0 0];
    uibutton(actions, 'Text', 'Restore defaults', 'ButtonPushedFcn', @restore);
    cancel = uibutton(actions, 'Text', 'Cancel', 'ButtonPushedFcn', @close_editor);
    cancel.Layout.Column = 3;
    save = uibutton(actions, 'Text', 'Apply', 'FontColor', [1 1 1], ...
        'BackgroundColor', ui.blue, 'ButtonPushedFcn', @accept);
    set(findobj(fig, '-property','FontName'), 'FontName', ui.font);
    show_model();
    fig.Visible = ancestor(ui.Model, 'figure').Visible;

    function show_model(~, ~)
        i = find(strcmp(models,selector.Value));
        values = overrides{i};
        if isempty(values)
            values = defaults{i};
        end
        if isfield(ui,'Reference')
            [names,units,meanings,equation.Text,height] = aim.fit.heatfit_parameters(selector.Value,ui);
        else
            [names, units, meanings, equation.Text, height] = aim.fit.isofit_parameters(selector.Value, ...
                ui.PressureUnit.Value, ui.LoadingUnit.Value);
        end
        layout.RowHeight{2} = height;
        params.Data = [names, meanings, units, num2cell(values)];
        validate();
    end

    function edit_value(~, ~)
        overrides{strcmp(models,selector.Value)} = cell2mat(params.Data(:,4:6));
        validate();
    end

    function restore(~, ~)
        overrides{strcmp(models,selector.Value)} = [];
        show_model();
    end

    function validate()
        message.Text = '';
        for j = 1:numel(overrides)
            values = overrides{j};
            if isempty(values)
                continue
            end
            guess = values(:,1);
            invalid = ~isfinite(guess) | ~(values(:,2) <= guess & guess <= values(:,3));
            if any(invalid)
                message.Text = sprintf('%s, row %d. Enter a finite guess between the lower and upper bounds.', ...
                    models{j}, find(invalid, 1));
                break
            end
        end
        save.Enable = isempty(message.Text);
    end

    function accept(~, ~)
        apply(overrides);
        close_editor();
    end

    function close_editor(~, ~)
        delete(fig);
        return_focus();
    end
end
