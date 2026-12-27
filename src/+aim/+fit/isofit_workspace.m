function ui = isofit_workspace(fig, models)
%ISOFIT_WORKSPACE Create the controls for the single-temperature preview.
    ui = aim.ui.workspace(fig, 'IsoFit', 'Fit Isotherm');
    ui.Export.Text = 'Export parameters...';
    ui.Export.Tooltip = 'Save the fitted isotherm as a .bliso file.';
    ui.Reset.Tooltip = 'Clear the data, fit, plots and custom settings. Keep the workspace folder.';

    %% Data
    left = ui.Inputs;
    left.RowHeight = {24, 31, 20, 27, 27, 0, 0, 29, 28, 28, 23, 31};
    heading(left, 'Data', ui.ink);
    row = columns(left, {'1x', '1x'});
    ui.Import = uibutton(row, 'Text', 'Import data...');
    ui.Example = uibutton(row, 'Text', 'Try example', 'Tooltip', 'CO2 on MOF-801 at 298 K');
    ui.Source = uilabel(left, 'Text', '', 'FontColor', ui.muted);
    row = columns(left, {100, '1x'});
    uilabel(row, 'Text', 'Pressure unit');
    ui.PressureUnit = uieditfield(row, 'text', 'Placeholder', 'e.g. Pa');
    row = columns(left, {100, '1x'});
    uilabel(row, 'Text', 'Uptake unit');
    ui.LoadingUnit = uieditfield(row, 'text', 'Placeholder', 'e.g. mol/kg');
    ui.PressureUnit.Tooltip = 'Declare the unit used in your file. Values are not converted.';
    ui.LoadingUnit.Tooltip = ui.PressureUnit.Tooltip;

    %% Isotherm model
    ui.ModelPanel = uipanel(left, 'BorderType', 'none', 'AutoResizeChildren', 'off');
    ui.Pinned = aim.ui.make_grid(ui.ModelPanel, {23, 30, 60, 30});
    heading(ui.Pinned, 'Isotherm model', ui.ink);
    ui.Model = uidropdown(ui.Pinned, 'Items', [{'Auto'}, models], 'Value', 'SS-Langmuir');
    ui.Equation = uilabel(ui.Pinned, 'Text', '', 'FontSize', 13, ...
        'HorizontalAlignment', 'center', 'FontColor', ui.ink);
    ui.Bounds = uibutton(ui.Pinned, 'Text', 'Edit initial guesses and bounds...');

    ui.Saturation = rows(left,{28,28,19,19});
    ui.Saturation.Padding = [0 0 0 0];
    ui.Saturation.RowSpacing = 3;
    row = columns(ui.Saturation,{100,'1x'});
    uilabel(row,'Text','Pressure data','FontWeight','bold');
    ui.PressureBasis = uidropdown(row,'Items',{'Choose pressure type','Absolute pressure','Relative (P/P₀)'}, ...
        'ItemsData',{'unknown','absolute','relative'},'Value','unknown', ...
        'Tooltip','Choose how pressure is expressed in the first column. This does not convert the data.');
    row = columns(ui.Saturation,{174,'1x'});
    ui.SaturationLabel = uilabel(row,'Text','Saturation pressure');
    ui.P0 = uieditfield(row,'numeric','AllowEmpty','on','Value',[],'Limits',[0 Inf], ...
        'LowerLimitInclusive','off','Placeholder','Required', ...
        'Tooltip','Use the saturation pressure at the measurement temperature in the same units as P.');
    ui.PressureHint = uilabel(ui.Saturation,'Text','','FontColor',ui.muted);
    ui.RelativeRange = uilabel(ui.Saturation,'Text','','FontColor',ui.muted);

    %% Solver settings
    heading(left, 'Solver settings', ui.ink);
    row = columns(left, {75, '1x'});
    uilabel(row, 'Text', 'Algorithm');
    ui.Algorithm = uidropdown(row, 'Items', {'Auto', 'Trust-region-reflective', ...
        'Levenberg-Marquardt', 'Interior-point'}, 'ItemsData', {'auto','1','2','3'});
    row = columns(left, {75, '1x'});
    uilabel(row, 'Text', 'Weighting');
    ui.Weights = uidropdown(row, 'Items', {'Uniform', 'Biased'}, ...
        'Tooltip', 'Biased gives more weight to smaller loadings and requires nonzero loadings.');
    ui.Multi = uicheckbox(left, 'Text', 'Use MultiStart (1,000 starts)');
    ui.MultiNote = uilabel(left, 'Text', '', 'WordWrap', 'on', 'FontColor', ui.muted);

    %% Data and plots
    ui.Views = uitabgroup(ui.Main);
    ui.DataTab = uitab(ui.Views, 'Title', 'Data');
    panel = rows(ui.DataTab, {24, '1x'});
    ui.DataNote = uilabel(panel, 'Text', '', 'FontColor', ui.muted);
    ui.Data = uitable(panel, 'ColumnEditable', [true true], ...
        'ColumnWidth', {'1x','1x'}, 'ColumnFormat', {'numeric','numeric'});

    ui.Isotherm = uitab(ui.Views, 'Title', 'Isotherm');
    plot_area = rows(ui.Isotherm, {'1x', 29});
    ui.Axes = uiaxes(plot_area);
    row = columns(plot_area, {66, 66, '1x', 83, 108});
    ui.LogX = uicheckbox(row, 'Text', 'Log X');
    ui.LogY = uicheckbox(row, 'Text', 'Log Y');
    ui.Band = uicheckbox(row, 'Text', '95% Confidence Band', 'Value', true, ...
        'Tooltip', 'Pointwise confidence limits for the fitted mean at each measured pressure.');
    ui.Legend = uicheckbox(row, 'Text', 'Legend', 'Value', true);
    ui.ExportPlot = uibutton(row, 'Text', 'Export plot...');

    ui.Residuals = uitab(ui.Views, 'Title', 'Residual');
    plot_area = rows(ui.Residuals, {'1x', 29});
    ui.ResidualAxes = uiaxes(plot_area);
    row = columns(plot_area, {'1x', 108});
    ui.ResidualLogX = uicheckbox(row, 'Text', 'Log X');
    ui.ExportResiduals = uibutton(row, 'Text', 'Export plot...');

    %% Results
    results = rows(ui.Main, {23, '1x'});
    ui.Summary = uilabel(results, 'Text', '', 'FontWeight', 'bold', 'FontSize', 14, 'FontColor', ui.ink);
    ui.Results = uitabgroup(results);
    ui.MessageTab = uitab(ui.Results, 'Title', 'Messages');
    panel = rows(ui.MessageTab, {'1x'});
    panel.Padding = [0 0 0 0];
    ui.Messages = uitextarea(panel, 'Editable', 'off');

    ui.ParameterTab = uitab(ui.Results, 'Title', 'Parameters');
    panel = rows(ui.ParameterTab, {'1x'});
    panel.Padding = [0 0 0 0];
    ui.Parameters = uitable(panel, 'ColumnName', {'Parameter', 'Estimate', 'Standard error', 'Unit'}, ...
        'ColumnWidth', {'1x','1x','1x','1x'}, 'RowName', {});
    panel = rows(uitab(ui.Results, 'Title', 'Statistics'), {'1x'});
    panel.Padding = [0 0 0 0];
    ui.Statistics = uitable(panel, 'ColumnName', {'Fit statistic', 'Value'}, ...
        'ColumnWidth', {'1x','1x'}, 'RowName', {});
    ui.Comparison = uitab(ui.Results, 'Title', 'Model Comparison');
    panel = rows(ui.Comparison, {32, '1x'});
    panel.Padding = [0 0 0 0];
    ui.ComparisonNote = uilabel(panel, 'Text', '', 'WordWrap', 'on', 'FontColor', ui.muted);
    ui.Scores = uitable(panel, 'ColumnName', {'Model', 'RMSE', 'R²', 'Status'}, ...
        'ColumnWidth', {'1x',145,145,174}, 'ColumnSortable', true, 'RowName', {});
    aim.ui.finish_layout(fig, ui);
end

function heading(parent, name, color)
    uilabel(parent, 'Text', name, 'FontSize', 15, 'FontWeight', 'bold', 'FontColor', color);
end

function grid = columns(parent, widths)
    grid = uigridlayout(parent, [1 numel(widths)], 'ColumnWidth', widths);
    grid.BackgroundColor = [1 1 1];
    grid.Padding = [0 0 0 0];
    grid.ColumnSpacing = 6;
end

function grid = rows(parent, heights)
    grid = uigridlayout(parent, [numel(heights) 1], 'RowHeight', heights);
    grid.BackgroundColor = [1 1 1];
    grid.Padding = [8 6 8 6];
    grid.RowSpacing = 5;
end
