classdef IsoFitPreview < matlab.apps.AppBase
    %ISOFITPREVIEW Try the redesigned IsoFit workspace from the AIM source.
    %   IsoFitPreview opens an empty workspace.
    %   app = IsoFitPreview(filename) imports a single isotherm.

    properties (SetAccess = private)
        UIFigure
        UI
        Result = []
        ResultInputs = []
        Running = false
        SettingsFigure = []
    end

    properties (Constant, Access = private)
        RelativeModels = {'Dubinin-Astakhov','Klotz','Do-Do'}
        Models = {'SS-Langmuir','DS-Langmuir','SS-Langmuir-Freundlich', ...
            'DS-Langmuir-Freundlich','Quadratic','Temkin','BET','Sips','Toth', ...
            'Structural-Transition-Adsorption','Dubinin-Astakhov','Klotz','Do-Do'}
    end

    properties (Access = private)
        WorkDir
        Overrides
        Edited = false
        UnsavedFit = false
        MultiChoice = false
        AbsoluteUnit = ''
        PressureSource = ''
    end

    methods
        function app = IsoFitPreview(filename, visible)
            if nargin < 2
                visible = 'on';
            end
            app.UIFigure = uifigure('Visible', 'off', 'Position', [100 100 1146 753]);
            app.UI = aim.fit.isofit_workspace(app.UIFigure, app.Models);
            app.connect_controls();
            app.set_workspace(pwd);
            app.reset();
            if nargin > 0 && ~isempty(filename) && strlength(filename) > 0
                app.load_data(filename);
            end
            movegui(app.UIFigure, 'center');
            registerApp(app, app.UIFigure);
            app.UIFigure.UserData = app;
            app.UIFigure.Visible = visible;
            if nargout == 0
                clear app
            end
        end

        function delete(app)
            if isgraphics(app.SettingsFigure)
                delete(app.SettingsFigure);
            end
            delete(app.UIFigure);
        end

        function load_data(app, filename)
            % Validate the entire file before replacing the current session.
            [data, pressure, loading, p0] = aim.io.read_isofit_data(filename);
            relative = is_relative_unit(pressure);
            if relative && ~isempty(p0) && p0 ~= 1
                error('AIM:ConflictingPressureBasis', ...
                    'The file declares P/P0 and a scale other than 1. Check the pressure column and metadata.')
            end
            [~, name, extension] = fileparts(char(filename));
            ui = app.UI;
            ui.Data.Data = data;
            ui.Source.Text = [name extension];
            ui.Source.Tooltip = filename;
            ui.LoadingUnit.Value = loading;
            app.AbsoluteUnit = pressure;
            if relative
                app.AbsoluteUnit = '';
                app.set_pressure('relative');
            elseif isempty(p0)
                app.set_pressure('unknown');
            else
                app.set_pressure('absolute');
                ui.P0.Value = p0;
                app.PressureSource = 'Imported';
            end
            app.Overrides = cell(size(app.Models));
            app.Edited = false;
            ui.Views.SelectedTab = ui.DataTab;
            ui.Results.SelectedTab = ui.MessageTab;
            ui.DataNote.Text = 'Edits apply to this session. Fit again to update previous results.';
            ui.Messages.Value = {['Imported ' ui.Source.Text]};
            app.inputs_changed();
            scroll(ui.Inputs,'top');
            scroll(ui.Inputs,ui.ModelPanel);
        end

        function run_fit(app)
            ui = app.UI;
            if ~ui.Run.Enable
                return
            end
            app.Running = true;
            ui.Run.Enable = 'off';
            app.status(['Fitting ' ui.Model.Value '...'], ui.blue);
            start_time = tic;
            try
                if app.UIFigure.Visible
                    progress = uiprogressdlg(app.UIFigure, 'Title', 'Fit Isotherm', ...
                        'Message', 'Fitting the measured uptake...', 'Indeterminate', 'on');
                    cleanup = onCleanup(@() close(progress));
                end
                data = ui.Data.Data;
                options = app.default_parameters();
                guess = zeros(6, numel(app.Models));
                lb = guess;
                ub = guess;
                for i = 1:numel(app.Models)
                    if ~isempty(app.Overrides{i})
                        options{i} = app.Overrides{i};
                    end
                    n = size(options{i}, 1);
                    guess(1:n,i) = options{i}(:,1);
                    lb(1:n,i) = options{i}(:,2);
                    ub(1:n,i) = options{i}(:,3);
                end
                use_multi = ui.Multi.Enable && ui.Multi.Value;
                fit = Isotherm_fitting(ui.Model.Value, data(:,1), data(:,2), ...
                    guess, lb, ub, ui.Weights.Value, 'false', ui.Algorithm.Value, ...
                    app.Models, ui.P0.Value, use_multi);
                if fit.p_sat
                    fit.pressure_basis = ui.PressureBasis.Value;
                    fit.pressure_unit = ui.PressureUnit.Value;
                    fit.pressure_source = app.PressureSource;
                end
                app.show_fit(fit,toc(start_time));
                app.Result = fit;
                app.ResultInputs = app.fit_inputs();
                aim.ui.result_state(ui);
            catch err
                app.report_error('Fit failed. Check the model and bounds in Messages.', err);
            end
            app.Running = false;
            ui.Run.Enable = 'on';
        end

        function export_parameters(app, filename)
            if isempty(app.Result)
                error('AIM:NoCurrentFit', 'Run Fit Isotherm before exporting parameters.')
            end
            aim.io.write_bliso(filename, app.Result);
            app.UnsavedFit = false;
            app.status('Parameters exported.', app.UI.green);
        end
    end

    methods (Access = private)
        function connect_controls(app)
            ui = app.UI;
            app.UIFigure.CloseRequestFcn = @(~,~) app.close_preview();
            ui.Workspace.ButtonPushedFcn = @(~,~) app.choose_workspace();
            ui.Export.ButtonPushedFcn = @(~,~) app.save_as('parameters');
            ui.ExportPlot.ButtonPushedFcn = @(~,~) app.save_as('isotherm');
            ui.ExportResiduals.ButtonPushedFcn = @(~,~) app.save_as('residuals');
            ui.Import.ButtonPushedFcn = @(~,~) app.import_file(false);
            ui.Example.ButtonPushedFcn = @(~,~) app.import_file(true);
            ui.Data.CellEditCallback = @(~,event) app.edit_data(event);
            ui.Bounds.ButtonPushedFcn = @(~,~) app.edit_bounds();
            ui.Reset.ButtonPushedFcn = @(~,~) app.confirm_reset();
            ui.Run.ButtonPushedFcn = @(~,~) app.run_fit();

            ui.Model.ValueChangedFcn = @(~,~) app.inputs_changed();
            ui.PressureBasis.ValueChangedFcn = @(~,~) app.change_pressure(ui.PressureBasis);
            ui.P0.ValueChangedFcn = @(~,~) app.change_pressure(ui.P0);
            ui.PressureUnit.ValueChangedFcn = @(~,~) app.change_pressure(ui.PressureUnit);
            settings = {ui.Algorithm,ui.Weights,ui.Multi,ui.LoadingUnit};
            for k = 1:numel(settings)
                settings{k}.ValueChangedFcn = @(~,~) app.inputs_changed();
            end
            display = {ui.LogX,ui.LogY,ui.Band,ui.Legend,ui.ResidualLogX};
            for k = 1:numel(display)
                display{k}.ValueChangedFcn = @(~,~) app.display_options();
            end
        end

        function reset(app)
            ui = app.UI;
            app.Result = [];
            app.ResultInputs = [];
            app.UnsavedFit = false;
            ui.Export.Enable = 'off';
            ui.ExportResiduals.Enable = 'off';
            ui.Parameters.Data = {};
            ui.Statistics.Data = {};
            ui.Summary.Text = 'Fit results';
            ui.Band.Enable = 'off';
            ui.ResidualLogX.Enable = 'off';
            empty_plot(ui.ResidualAxes, 'Fit an isotherm to inspect residuals');
            app.clear_comparison();
            app.Overrides = cell(size(app.Models));
            app.Edited = false;
            ui.Data.Data = zeros(0,2);
            ui.Source.Text = 'No data loaded';
            ui.Source.Tooltip = '';
            ui.Model.Value = 'SS-Langmuir';
            ui.Algorithm.Value = 'auto';
            ui.Weights.Value = 'Uniform';
            ui.Multi.Value = false;
            app.MultiChoice = false;
            app.AbsoluteUnit = '';
            app.set_pressure('unknown');
            ui.LoadingUnit.Value = '';
            ui.LogX.Value = false;
            ui.LogY.Value = false;
            ui.ResidualLogX.Value = false;
            ui.Band.Value = true;
            ui.Legend.Value = true;
            ui.Views.SelectedTab = ui.DataTab;
            ui.Results.SelectedTab = ui.MessageTab;
            ui.DataNote.Text = 'Import data or try the CO2 example to see the measurements here.';
            ui.Messages.Value = {'Import a data file or try the CO2 example.'};
            app.inputs_changed();
        end

        function values = default_parameters(app)
            data = app.UI.Data.Data;
            values = cell(size(app.Models));
            for i = 1:numel(app.Models)
                if isempty(data)
                    opt = isotherm_fit_opt(app.Models{i}, 1);
                else
                    opt = isotherm_fit_opt(app.Models{i}, data(:,2), data(:,1));
                end
                values{i} = [opt.guess(:), opt.lb(:), opt.ub(:)];
            end
        end

        function edit_bounds(app)
            parent = app.UIFigure;
            state = parent.WindowState;
            style = parent.WindowStyle;
            app.SettingsFigure = aim.fit.isofit_settings_preview(app.UI, app.Models, ...
                app.default_parameters(), app.Overrides, @(values) app.apply_bounds(values), ...
                @() aim.ui.restore_window(parent, style, state));
        end

        function apply_bounds(app, values)
            if ~isequaln(app.Overrides, values)
                app.Overrides = values;
                app.inputs_changed();
            end
        end

        function edit_data(app, event)
            ui = app.UI;
            row = event.Indices(1);
            pair = ui.Data.Data(row,:);
            if ~isreal(pair) || any(~isfinite(pair)) || pair(1) < 0
                ui.Data.Data(row,event.Indices(2)) = event.PreviousData;
                app.status('Edit rejected. Enter a nonnegative pressure and a finite uptake.', ui.red);
                return
            end
            app.Edited = true;
            app.inputs_changed();
        end

        function clear_comparison(app)
            ui = app.UI;
            ui.Scores.Data = {};
            ui.ComparisonNote.Text = 'Select Auto under Isotherm model and run Fit Isotherm to compare models.';
        end

        function set_pressure(app,basis)
            ui = app.UI;
            ui.PressureBasis.Value = basis;
            ui.P0.Enable = strcmp(basis,'absolute');
            ui.PressureUnit.Editable = ~strcmp(basis,'relative');
            if strcmp(basis,'relative')
                ui.PressureUnit.Value = 'P/P0';
                ui.P0.Value = 1;
                app.PressureSource = 'Already normalized';
            else
                ui.PressureUnit.Value = app.AbsoluteUnit;
                ui.P0.Value = [];
                app.PressureSource = '';
            end
        end

        function change_pressure(app,field)
            ui = app.UI;
            if field == ui.PressureBasis
                app.set_pressure(field.Value);
            elseif field == ui.PressureUnit
                if is_relative_unit(field.Value)
                    app.set_pressure('relative');
                else
                    % Changing a label never converts a saturation pressure.
                    app.AbsoluteUnit = field.Value;
                    if ~isempty(ui.P0.Value)
                        ui.P0.Value = [];
                        app.PressureSource = 'Unit changed';
                    end
                end
            else
                app.PressureSource = 'Entered manually';
            end
            app.inputs_changed();
        end

        function inputs = fit_inputs(app)
            ui = app.UI;
            active = strcmp(app.Models,ui.Model.Value) | strcmp(ui.Model.Value,'Auto');
            inputs = {ui.Data.Data,ui.PressureUnit.Value,ui.LoadingUnit.Value,ui.Model.Value, ...
                ui.Algorithm.Value,ui.Weights.Value,ui.Multi.Value,app.Overrides(active)};
            if ui.Saturation.Visible
                inputs = [inputs, {ui.PressureBasis.Value,ui.P0.Value}];
            end
        end

        function inputs_changed(app)
            ui = app.UI;
            app.model_options();
            stale = aim.ui.result_state(ui,app.ResultInputs,app.fit_inputs());
            data = ui.Data.Data;
            ready = ~isempty(data);
            ui.Data.ColumnName = {axis_name('Pressure',ui.PressureUnit.Value), ...
                axis_name('Gas uptake',ui.LoadingUnit.Value)};
            ui.Run.Enable = ready;
            ui.ExportPlot.Enable = ready;
            ui.LogX.Enable = ready;
            ui.LogY.Enable = ready;
            ui.Legend.Enable = ready;
            ui.Bounds.Enable = ready;
            ui.Details.Text = sprintf('%d observations', size(data,1));
            if ~ready
                empty_plot(ui.Axes, 'Import data or try the CO2 example');
                app.status('Choose a data file to begin.', ui.muted);
                return
            end
            if isempty(app.Result)
                app.plot_data([]);
            end
            issue = '';
            if ui.Saturation.Visible
                issue = app.pressure_status(data(:,1));
            end
            if ~stale && ~isempty(app.Result) && strcmp(ui.Model.Value,'Auto')
                app.show_equation(app.Result.name);
            end
            if strcmp(ui.Weights.Value, 'Biased') && (any(data(:,2) == 0) || mean(data(:,2)) == 0)
                ui.Run.Enable = 'off';
                app.status('Biased needs nonzero uptake and mean. Check the data or choose Uniform.', ui.red);
            elseif ~isempty(issue) && strcmp(ui.Model.Value,'Auto')
                app.status([issue '. Auto will compare 10 models and skip the 3 that require P/P0.'],ui.amber);
            elseif ~isempty(issue) && ismember(ui.Model.Value,app.RelativeModels)
                ui.Run.Enable = 'off';
                app.status(ui.PressureHint.Text,ui.red);
            elseif stale
                app.status('Inputs changed. Fit again to update the results.', ui.amber);
            else
                app.status(['Ready to fit  |  ' ui.Model.Value], ui.blue);
            end
        end

        function issue = pressure_status(app,pressure)
            ui = app.UI;
            [issue,range] = aim.fit.check_isofit_pressure(pressure,ui.P0.Value);
            if isempty(range)
                ui.RelativeRange.Text = 'P/P₀ range unavailable';
                ui.RelativeRange.Tooltip = '';
            else
                ui.RelativeRange.Text = sprintf('P/P₀ range     %.6g  to  %.6g',range);
                ui.RelativeRange.Tooltip = sprintf('%.17g to %.17g',range);
            end
            ui.PressureHint.FontColor = ui.amber;
            if strcmp(ui.PressureBasis.Value,'unknown')
                ui.PressureHint.Text = 'Select absolute or relative pressure.';
            elseif strcmp(issue,'P/P0 exceeds 1')
                ui.PressureHint.Text = 'P/P₀ exceeds 1. Check the data and units.';
            elseif strcmp(app.PressureSource,'Unit changed')
                ui.PressureHint.Text = 'Unit changed. Re-enter P₀ in the new unit.';
            elseif ~isempty(issue)
                ui.PressureHint.Text = 'Enter a positive P₀ in the same units as P.';
            else
                if strcmp(ui.PressureBasis.Value,'absolute')
                    ui.PressureHint.Text = [app.PressureSource '. Check units and temperature.'];
                else
                    ui.PressureHint.Text = app.PressureSource;
                end
                ui.PressureHint.FontColor = ui.green;
            end
            if strcmp(ui.Model.Value,'Auto') && ~isempty(issue)
                ui.Equation.Text = {'Compare 10 models.', '3 require valid relative pressure.'};
            end
        end

        function model_options(app)
            ui = app.UI;
            model = ui.Model.Value;
            auto = strcmp(model, 'Auto');
            relative = ismember(model,app.RelativeModels);
            ui.Saturation.Visible = ~isempty(ui.Data.Data) && ...
                (auto || relative || strcmp(ui.PressureBasis.Value,'relative'));
            ui.Inputs.RowHeight{ui.Saturation.Layout.Row} = 105 * logical(ui.Saturation.Visible);
            ui.SaturationLabel.Text = axis_name('Saturation pressure', ui.PressureUnit.Value);
            if strcmp(ui.PressureBasis.Value,'relative')
                ui.SaturationLabel.Text = 'Normalization factor';
            end
            app.show_equation(model);
            if ui.Multi.Enable
                app.MultiChoice = ui.Multi.Value;
            end
            available = ~isempty(which('MultiStart')) && license('test', 'GADS_Toolbox');
            ui.Multi.Enable = available && ~auto;
            ui.Multi.Value = ui.Multi.Enable && app.MultiChoice;
            if ~available
                ui.MultiNote.Text = 'MultiStart requires Global Optimization Toolbox.';
            elseif auto
                ui.MultiNote.Text = 'MultiStart is off for Auto. Select one model to use your saved choice.';
            elseif ui.Multi.Value
                ui.MultiNote.Text = 'MultiStart can take several minutes.';
            else
                ui.MultiNote.Text = 'Try several starting points for the selected model.';
            end
        end

        function show_equation(app, model)
            ui = app.UI;
            if strcmp(model, 'Auto')
                ui.Equation.Interpreter = 'none';
                ui.Equation.Text = {'Compare up to 13 models.', 'Fit to see the selected equation.'};
                height = 46;
            else
                [~,~,~,formula,height] = aim.fit.isofit_parameters(model, '', '');
                ui.Equation.Text = formula;
                ui.Equation.Interpreter = 'latex';
            end
            % Reserve the full height even when the remaining inputs scroll.
            panel = ui.Pinned;
            panel.RowHeight{ui.Equation.Layout.Row} = height;
            aim.ui.pin(panel,ui.ModelPanel);
        end

        function plot_data(app,fit)
            ui = app.UI;
            data = ui.Data.Data;
            isotherm_plots(ui.Axes, data(:,1), data(:,2), false, [], fit, ...
                false, false, ui.PressureUnit.Value, ui.LoadingUnit.Value, '', ui.P0.Value);
            ui.Axes.Visible = 'on';
            ui.Axes.FontSize = 13;
            ui.Axes.FontWeight = 'normal';
            ui.Axes.FontName = ui.font;
            ui.Axes.XLabel.FontName = ui.font;
            ui.Axes.YLabel.FontName = ui.font;
            ui.Axes.XLabel.FontSize = 14;
            ui.Axes.YLabel.FontSize = 14;
            set(findobj(ui.Axes, 'Type','scatter'), 'SizeData', 36);
            app.display_options(fit);
        end

        function display_options(app,fit)
            % Display changes leave the selected solution and its limits intact.
            if nargin<2
                fit = app.Result;
            end
            ui = app.UI;
            if isempty(ui.Data.Data)
                return
            end
            scales = {'linear','log'};
            ui.Axes.XScale = scales{1 + ui.LogX.Value};
            ui.Axes.YScale = scales{1 + ui.LogY.Value};
            ui.ResidualAxes.XScale = scales{1 + ui.ResidualLogX.Value};
            bands = findobj(ui.Axes, 'Type','patch');
            for k = 1:numel(bands)
                bands(k).Visible = ui.Band.Value;
            end
            labels = {'Data'};
            if ~isempty(fit)
                labels{end+1} = 'Isotherm Fit';
                if ui.Band.Value && ~isempty(bands)
                    labels{end+1} = '95% Confidence Band';
                end
            end
            legend(ui.Axes, labels, 'Location','southeast', 'FontName',ui.font, ...
                'FontSize',12, 'Visible',ui.Legend.Value);
        end

        function show_fit(app, fit, elapsed)
            ui = app.UI;
            data = ui.Data.Data;
            predicted = fit.fun(fit.fitted_params, fit.ci_predictor);
            if ~isreal(predicted) || any(~isfinite(predicted))
                error('AIM:InvalidPrediction', 'Check the pressure range and model. The predicted uptake is not finite and real.')
            end
            app.plot_data(fit);
            ui.Views.SelectedTab = ui.Isotherm;
            ax = ui.ResidualAxes;
            cla(ax);
            ax.Visible = 'on';
            title(ax, '');
            scatter(ax, data(:,1), data(:,2) - predicted, 36, ui.blue, 'filled');
            yline(ax, 0, '--', 'Color', ui.muted);
            xlabel(ax, axis_name('Pressure', ui.PressureUnit.Value));
            ylabel(ax, axis_name('Observed - fitted uptake', ui.LoadingUnit.Value));
            grid(ax, 'on');
            ax.FontName = ui.font;
            ax.FontSize = 13;
            ui.ResidualLogX.Enable = 'on';
            ui.ExportResiduals.Enable = 'on';
            app.display_options(fit);

            [names,units] = aim.fit.isofit_parameters(fit.name, ui.PressureUnit.Value, ui.LoadingUnit.Value);
            estimates = arrayfun(@aim.ui.result_text, fit.fitted_params(:), 'UniformOutput', false);
            errors = arrayfun(@aim.ui.result_text, fit.std_error(:), 'UniformOutput', false);
            ui.Parameters.Data = [names estimates errors units];
            ui.Results.SelectedTab = ui.ParameterTab;
            ui.Summary.Text = sprintf('%s     |     RMSE  %s     |     R²  %s', ...
                fit.name, aim.ui.result_text(fit.RMSE), aim.ui.result_text(fit.r2));
            ui.Statistics.Data = {'Model', fit.name; 'RMSE', aim.ui.result_text(fit.RMSE); ...
                'R²', aim.ui.result_text(fit.r2); 'Weighting', fit.weight_assignment; ...
                'Degrees of freedom', fit.degrees_of_freedom; ...
                'Jacobian rank', aim.ui.result_text(fit.jacobian_rank); 'Exit flag', fit.EF};
            if fit.p_sat
                ui.Statistics.Data = [ui.Statistics.Data; ...
                    {'Pressure data',fit.pressure_basis; 'Pressure unit',fit.pressure_unit; ...
                     'P₀',aim.ui.result_text(fit.P_saturation); 'P₀ source',fit.pressure_source}];
            end

            app.clear_comparison();
            if isfield(fit, 'EF_all')
                app.show_equation(fit.name);
                converged = fit.EF_all(:) > 0;
                skipped = fit.skipped(:);
                failed = ~converged & ~skipped;
                state = repmat("Failed", numel(app.Models), 1);
                state(converged) = "Converged";
                if any(skipped)
                    state(skipped) = "Skipped - " + string(fit.skip_reason);
                    ui.Messages.Value = [ui.Messages.Value; ...
                        {['Skipped ' strjoin(app.Models(skipped),', ') '. ' fit.skip_reason '.']}];
                end
                state(strcmp(app.Models,fit.name)) = "Selected";
                % Suppress the fitter's placeholder scores for failed trials.
                scores = [fit.RMSE_all(:), fit.r2_all(:)];
                scores(~converged,:) = NaN;
                ui.Scores.ColumnFormat = [{'char'}, aim.ui.result_formats(scores), {'char'}];
                ui.Scores.Data = [app.Models(:), num2cell(scores), cellstr(state)];
                ui.ComparisonNote.Text = ['Selected ' fit.name ...
                    '. Auto prefers the lowest RMSE among converged fits with residual degrees of freedom.'];
                if any(skipped)
                    ui.ComparisonNote.Text = sprintf('Selected %s. %s. Skipped %s.', ...
                        fit.name,fit.skip_reason,strjoin(app.Models(skipped),', '));
                end
                if any(failed)
                    ui.Messages.Value = [ui.Messages.Value; ...
                        {['Failed candidates: ' strjoin(app.Models(failed), ', ')]}];
                end
            end

            ui.Details.Text = sprintf('%d observations   |   %.2f s', size(data,1), elapsed);
            ui.Export.Enable = 'on';
            app.UnsavedFit = true;
            ui.Band.Enable = nnz(isfinite(fit.CI_lower) & isfinite(fit.CI_upper)) >= 2;
            if ui.Band.Enable && isfield(fit,'skipped') && any(fit.skipped)
                app.status('Fit complete. 3 models skipped. See Model Comparison for details.',ui.amber);
            elseif ui.Band.Enable && isfield(fit, 'EF_all') && any(fit.EF_all <= 0)
                app.status('Fit complete. Some models failed. See Model Comparison and Messages.', ui.amber);
            elseif ui.Band.Enable
                app.status('Fit complete. Inspect the results or export parameters.', ui.green);
            else
                reason = 'Confidence limits unavailable.';
                if fit.degrees_of_freedom <= 0
                    reason = 'More observations than parameters are needed.';
                elseif fit.jacobian_rank < numel(names)
                    reason = 'The fit Jacobian is rank deficient.';
                end
                app.status(['Fit complete without a confidence band. ' reason], ui.amber);
            end
            ui.Messages.Value = [ui.Messages.Value; {ui.Summary.Text}; {ui.Status.Text}];
        end

        function set_workspace(app, folder)
            app.WorkDir = folder;
            app.UI.Folder.Text = folder;
            app.UI.Folder.Tooltip = folder;
            app.UI.Workspace.Tooltip = folder;
        end

        function choose_workspace(app)
            cleanup = aim.ui.file_dialog(app.UIFigure); %#ok<NASGU>
            folder = uigetdir(app.WorkDir, 'Choose the folder for imports and exports');
            clear cleanup
            if ~isequal(folder, 0)
                app.set_workspace(folder);
            end
        end

        function import_file(app, example)
            if example
                item = aim.examples('IsoFit');
                filename = item.Files{1};
            else
                cleanup = aim.ui.file_dialog(app.UIFigure); %#ok<NASGU>
                [file, folder] = uigetfile({'*.csv;*.txt;*.dat;*.xlsx;*.aif','Isotherm data'}, ...
                    'Import pressure and gas uptake', app.WorkDir);
                clear cleanup
                if isequal(file, 0)
                    return
                end
                filename = fullfile(folder, file);
            end
            if app.confirm_discard(true)
                try
                    app.load_data(filename);
                    if ~example
                        aim.recent_files('IsoFit',filename);
                    end
                catch err
                    app.report_error('Import failed. Check the file format in Messages.', err);
                end
            end
        end

        function save_as(app, kind)
            if strcmp(kind, 'parameters')
                filters = {'*.bliso','IsoFit parameters'};
                name = 'isotherm.bliso';
            else
                filters = {'*.png','PNG image';'*.pdf','PDF document';'*.jpg','JPEG image'};
                name = [kind '.png'];
            end
            cleanup = aim.ui.file_dialog(app.UIFigure); %#ok<NASGU>
            [file, folder] = uiputfile(filters, 'Export', fullfile(app.WorkDir, name));
            clear cleanup
            if isequal(file, 0)
                return
            end
            try
                target = fullfile(folder, file);
                switch kind
                    case 'parameters'
                        app.export_parameters(target);
                    case 'isotherm'
                        exportgraphics(app.UI.Axes, target);
                    case 'residuals'
                        exportgraphics(app.UI.ResidualAxes, target);
                end
                app.status(['Exported ' file], app.UI.green);
            catch err
                app.report_error('Export failed. Check the folder and file type in Messages.', err);
            end
        end

        function discard = confirm_discard(app, importing)
            if nargin<2
                importing = false;
            end
            discard = true;
            if app.Edited || (~importing && app.UnsavedFit) || any(~cellfun(@isempty,app.Overrides))
                message = 'This clears the data, fitted results and custom bounds. Unsaved changes will be lost.';
                if importing
                    message = 'Importing replaces your edited data and custom bounds. The last fit stays available.';
                end
                choice = uiconfirm(app.UIFigure, ...
                    message, ...
                    'Discard current work?', 'Options', {'Discard','Cancel'}, ...
                    'DefaultOption', 2, 'CancelOption', 2);
                discard = strcmp(choice,'Discard');
            end
        end

        function confirm_reset(app)
            if app.confirm_discard()
                app.reset();
            end
        end

        function close_preview(app)
            if app.confirm_discard()
                delete(app);
            end
        end

        function status(app, message, color)
            app.UI.Status.Text = message;
            app.UI.Status.FontColor = color;
            app.UI.Status.Tooltip = message;
        end

        function report_error(app, message, err)
            ui = app.UI;
            app.status(message, ui.red);
            ui.Messages.Value = [ui.Messages.Value; {message}; {err.message}];
            ui.Results.SelectedTab = ui.MessageTab;
        end

    end
end

function empty_plot(ax, message)
    cla(ax, 'reset');
    legend(ax, 'off');
    ax.Visible = 'off';
    text(ax, 0.5, 0.5, message, 'Units','normalized', 'HorizontalAlignment','center', ...
        'FontSize', 15, 'Color', [82 97 115]/255);
end

function label = axis_name(quantity, unit)
    label = quantity;
    if ~isempty(unit)
        label = [quantity ' (' unit ')'];
    end
end

function relative = is_relative_unit(unit)
    relative = ismember(lower(strrep(unit,' ','')),{'p/p0','p/p₀','p/p_0'});
end
