classdef BreakLabPreview < AIMModulePreview
    %BREAKLABPREVIEW Edit a complete BreakLab case and inspect simulation results.
    properties (SetAccess = private)
        Config
        Partial = false
    end
    properties (Access = private)
        Checkpoint = []
        Rows
        Issues
        ParameterRows
    end

    methods
        function app = BreakLabPreview(file,visible)
            app@AIMModulePreview('BreakLab','Run');
            if nargin<2
                visible = 'on';
            end
            app.make_controls();
            app.reset();
            if nargin>0 && ~isempty(file)
                app.load_config(file);
            end
            app.show(visible);
            if nargout==0
                clear app
            end
        end

        function reset(app)
            app.clear_results();
            app.apply_config(Default_Input_Parameters());
            app.UI.Messages.Value = {'Load a JSON configuration, try an example or enter your own values.';
                'Select a section to edit its values. Validate inputs before running.'};
        end

        function load_config(app,file)
            s = aim.io.read_breaklab_config(file);
            app.apply_config(s);
            app.log_message(['Loaded ' char(file)]);
        end

        function save_config(app,file)
            s = app.Config;
            s.IsothermParams = s.IsothermParams(:);
            writestruct(s,file,'FileType','json','PrettyPrint',true,'PreserveInfAndNaN',true);
            app.Dirty = false;
            app.status('Configuration saved.',app.UI.green);
        end

        function import_isotherm(app,file)
            k = app.UI.Component.ValueIndex;
            app.Config.IsothermParams(:,k) = aim.io.read_bliso(file);
            app.changed();
            app.log_message(sprintf('Loaded %s for %s.',file,app.UI.Component.Value));
        end

        function valid = validate_inputs(app)
            ui = app.UI;
            ui.OverviewSource.ValueIndex = 1;
            app.update_overview();
            app.Issues = aim.breaklab.check_inputs(app.Config);
            valid = isempty(app.Issues);
            ui.Validation.Data = app.Issues(:,1:3);
            if valid
                if app.can_resume()
                    app.status('Inputs match the stopped simulation. Ready to resume.',ui.green);
                else
                    app.status('Inputs checked. Ready to run.',ui.green);
                end
                ui.Results.SelectedTab = ui.Overview.Parent.Parent;
            else
                app.status('Select a validation issue to open the relevant section.',ui.red);
                ui.Results.SelectedTab = ui.Validation.Parent.Parent;
            end
        end

        function run(app)
            if app.Running || ~app.UI.Run.Enable
                return
            end
            if app.can_resume()
                app.run_simulation(sprintf('Resuming simulation from %s s...',aim.ui.result_text(app.Result.t(end))));
                return
            end

            if ~app.validate_inputs()
                app.status('Simulation did not start. Check the inputs in Validation.',app.UI.red);
                app.log_message(app.UI.Status.Text);
                return
            end
            % Release the previous profiles only when the new run can start.
            app.clear_results();
            app.update_overview();
            app.run_simulation('Running breakthrough simulation...');
        end

        function resume(app)
            % A direct Resume request must never start a new simulation.
            if app.can_resume()
                app.run();
            end
        end

        function clear_results(app)
            ui = app.UI;
            app.clear_result();
            app.Checkpoint = [];
            app.Partial = false;
            app.clear_plot(ui.Profile);
            app.update_run_button();
            ui.Clear.Enable = false;
            ui.OutputTitle.Text = 'No simulation results';
            ui.Output.Data = [];
            ui.Output.ColumnName = {};
            ui.Location.Enable = false;
            ui.Variable.Enable = false;
            ui.Time.Enable = false;
            ui.Slider.Enable = false;
            ui.Time.Value = 0;
            ui.Slider.Value = 0;
            ui.Slider.MajorTicks = [];
            ui.Series.Enable = false;
            ui.Series.Items = {};
            ui.OverviewSource.ValueIndex = 1;
            ui.OverviewSource.Enable = false;
            ui.Details.Text = '';
            ui.Summary.Text = 'Simulation setup';
        end

        function export_data(app,file,variable,components)
            if isempty(app.Result)
                error('AIM:NoSimulation','Simulate before exporting data.')
            end
            ui = app.UI;
            if nargin<3
                variable = ui.Variable.Value;
            end
            if nargin<4
                components = ui.Series.Value;
            end
            if strcmp(variable,'Displayed results table')
                aim.io.write_table(file,ui.Output.Data,ui.Output.ColumnName);
            else
                [values,names] = app.series_data(variable,components);
                nodes = "N"+string(1:size(values{1},2));
                if numel(values)>1
                    nodes = string(names(:))+" "+nodes;
                end
                headers = ["Time (s)",reshape(nodes',1,[])];
                aim.io.write_table(file,[app.Result.t,values{:}],cellstr(headers));
            end
            app.status('Simulation results saved.',ui.green);
        end

        function export_request(app)
            variables = [app.UI.Variable.Items,{'Displayed results table'}];
            app.SaveFigure = aim.ui.save_results(app,'BreakLab',variables, ...
                app.ResultInputs.CompNames,app.UI.Variable.Value);
        end
    end

    methods (Access = private)
        function available = can_resume(app)
            available = ~isempty(app.Checkpoint) && isequaln(app.Config,app.ResultInputs);
        end

        function update_run_button(app)
            ui = app.UI;
            if app.can_resume()
                ui.Run.Text = 'Resume';
                ui.Run.Tooltip = sprintf('Continue from %s s. To start over, clear results first.', ...
                    aim.ui.result_text(app.Result.t(end)));
            else
                ui.Run.Text = 'Run';
                if ~isempty(app.Checkpoint)
                    ui.Run.Tooltip = 'Run starts over. Restore all inputs from Overview > Last simulation to resume.';
                elseif ~isempty(app.Result)
                    ui.Run.Tooltip = 'Run replaces the current results. Save them first if needed.';
                else
                    ui.Run.Tooltip = 'Check inputs and start a new simulation.';
                end
            end
            ui.Stale.Tooltip = ui.Run.Tooltip;
        end

        function run_simulation(app,message)
            ui = app.UI;
            resuming = ~isempty(app.Checkpoint);
            [cleanup,dialog] = app.progress(message); %#ok<ASGLU>
            app.log_message(message);
            started = tic;
            inputs = app.Config;
            try
                [solution,completed,checkpoint] = simulate(inputs,dialog,app.Checkpoint);
            catch err
                app.report(err);
                if resuming
                    app.update_overview();
                    app.status('No new samples. The stopped run is still available.',ui.amber);
                else
                    app.status('Simulation failed. No results available. See Messages.',ui.red);
                end
                app.log_message(ui.Status.Text);
                return
            end

            if resuming
                % The first sample repeats the stop time. Append one field at a time.
                fields = fieldnames(solution);
                for k = 1:numel(fields)
                    name = fields{k};
                    app.Result.(name) = [app.Result.(name); solution.(name)(2:end,:)];
                    solution.(name) = [];
                end
            else
                app.Result = solution;
                app.ResultInputs = inputs;
            end
            app.Checkpoint = checkpoint;
            app.Partial = ~completed;
            t = app.Result.t;
            ui.Time.Limits = [0 t(end)];
            ui.Slider.Limits = ui.Time.Limits;
            ui.Slider.MajorTicks = linspace(0,t(end),5);
            ui.Time.Value = t(end);
            ui.Slider.Value = t(end);
            ui.Variable.Enable = true;
            ui.Location.Enable = true;
            if resuming
                app.draw_profile();
            else
                app.select_variable();
            end
            ui.Export.Enable = true;
            ui.Clear.Enable = true;
            ui.Views.SelectedTab = ui.Profile.Tab;
            app.tab_changed();
            app.update_overview();
            ui.Results.SelectedTab = ui.Output.Parent.Parent;
            ui.Details.Text = sprintf('%d samples   |   %.2f s',numel(t),toc(started));
            if completed
                app.status('Simulation complete. Choose Save results to select data and a file format.',ui.green);
            elseif ~isempty(checkpoint)
                app.status('Simulation stopped. Save the partial results or choose Resume to continue.',ui.amber);
            else
                app.status('The solver stopped early. You can save the partial results.',ui.amber);
            end
            app.log_message(ui.Status.Text);
            if app.Partial
                app.log_message(ui.Stale.Text);
            end
        end

        function make_controls(app)
            ui = app.UI;
            ui.Pinned.RowHeight = {23};
            ui.Pinned.Padding = [14 0 14 0];
            ui.SideTitle = uilabel(ui.Pinned,'Text','Input sections','FontSize',15,'FontWeight','bold');
            aim.ui.pin(ui.Pinned);
            ui.Inputs.Padding = [14 0 14 0];
            ui.Inputs.RowSpacing = 0;
            ui.Inputs.RowHeight = {0,0};
            left = aim.ui.make_grid(ui.Inputs,{200,24,30,30,30,30,32,32});
            left.RowSpacing = 8;
            ui.InputOptions = left;
            [~,sections] = aim.breaklab.settings(Default_Input_Parameters());
            ui.Sections = uilistbox(left,'Items',sections,'FontSize',14,'ValueChangedFcn',@(~,~) app.open_section());
            uilabel(left,'Text','Configuration','FontSize',15,'FontWeight','bold');
            ui.Count = app.input(left,'Components','spinner','Value',2,'Limits',[2 5]);
            ui.Method = app.input(left,'Mixture model','dropdown','Items',{'IAST','Extended Langmuir'});
            ui.Mode = app.input(left,'Operation','dropdown','Items',{'Isothermal','Nonisothermal'});
            ui.Flow = app.input(left,'Feed flow unit','dropdown','Items',{'m/s','SCCM'}, ...
                'Tooltip','Choose the unit, then enter the corresponding value under Feed gas.');
            row = aim.ui.make_grid(left,{'1x'},{'1x','1x'});
            ui.Load = uibutton(row,'Text','Load JSON...','ButtonPushedFcn',@(~,~) app.file_request('load'));
            ui.Save = uibutton(row,'Text','Save JSON...','ButtonPushedFcn',@(~,~) app.file_request('save'));
            row = aim.ui.make_grid(left,{'1x'},{'1x',104});
            examples = aim.examples('BreakLab');
            ui.Example = uidropdown(row,'Items',{examples.Name});
            ui.Try = uibutton(row,'Text','Try example','ButtonPushedFcn',@(~,~) app.file_request('example'));
            ui.Mode.ValueChangedFcn = @(~,~) app.set_modes();
            ui.Method.ValueChangedFcn = @(~,~) app.set_modes();
            ui.Flow.ValueChangedFcn = @(~,~) app.change_flow_unit();
            ui.Count.ValueChangedFcn = @(~,~) app.component_count();

            % Keep the simulation and result controls visible while inputs scroll.
            actions = ui.Run.Parent;
            actions.RowHeight = {31,44,32};
            actions.RowSpacing = 6;
            actions.Parent.RowHeight{3} = 127;
            ui.Export.Text = 'Save results...';
            ui.Export.Layout.Row = 3;
            ui.Export.Layout.Column = 2;
            ui.Run.Layout.Row = 2;
            ui.Run.Layout.Column = [1 2];
            ui.Run.FontSize = 16;
            ui.Run.Enable = true;
            ui.Reset.Text = 'Restore defaults';
            ui.Reset.Layout.Column = 2;
            actions.ColumnWidth = {'1x','1x'};
            ui.Validate = uibutton(actions,'Text','Validate inputs','ButtonPushedFcn',@(~,~) app.validate_inputs());
            ui.Validate.Layout.Row = 1;
            ui.Validate.Layout.Column = 1;
            ui.Clear = uibutton(actions,'Text','Clear results','ButtonPushedFcn',@(~,~) app.clear_request());
            ui.Clear.Layout.Row = 3;
            ui.Clear.Layout.Column = 1;

            editor = app.tab(ui.Views,'Input',{'1x',0});
            editor.RowSpacing = 0;
            ui.InputTab = editor.Parent;
            panel = aim.ui.make_grid(editor,{26,38,'1x'});
            ui.SettingsPanel = panel;
            ui.Title = uilabel(panel,'Text','','FontSize',16,'FontWeight','bold');
            ui.Note = uilabel(panel,'Text','','WordWrap','on','FontColor',ui.muted);
            ui.Settings = uitable(panel,'RowName',{},'CellEditCallback',@(~,event) app.edit_setting(event));
            panel = aim.ui.make_grid(editor,{30,64,'1x'});
            ui.IsothermPanel = panel;
            row = aim.ui.make_grid(panel,{'1x'},{'1x','2x',123});
            ui.Component = uidropdown(row,'ValueChangedFcn',@(~,~) app.show_model());
            ui.Model = uidropdown(row,'Items',aim.isotherm_models(),'ValueChangedFcn',@(~,~) app.model_changed());
            ui.Import = uibutton(row,'Text','Import .bliso...','ButtonPushedFcn',@(~,~) app.file_request('import'));
            ui.Equation = uilabel(panel,'Text','','HorizontalAlignment','center','FontSize',13,'Interpreter','latex');
            ui.Parameters = uitable(panel,'ColumnName',{'Parameter','Value','Unit','Meaning'},'RowName',{}, ...
                'ColumnWidth',{'1x','1x','1x','2x'},'ColumnEditable',[false true false false], ...
                'ColumnFormat',{'char','numeric','char','char'},'CellEditCallback',@(~,event) app.edit_parameter(event));
            ui.Views.SelectionChangedFcn = @(~,~) app.tab_changed();

            ui.Profile = app.plot_tab('Breakthrough',false);
            panel = app.tab(ui.Results,'Overview',{26,'1x'});
            row = aim.ui.make_grid(panel,{'1x'},{100,165,'1x'});
            uilabel(row,'Text','Show settings');
            ui.OverviewSource = uidropdown(row,'Items',{'Current inputs','Last simulation'}, ...
                'ValueChangedFcn',@(~,~) app.update_overview());
            ui.Overview = uitable(panel,'RowName',{},'ColumnName',{'Section','Input','Value','Unit'}, ...
                'ColumnWidth',{'3x','4x','3x','2x'});
            ui.Validation = uitable(app.tab(ui.Results,'Validation',{'1x'}),'RowName',{}, ...
                'ColumnName',{'Section','Field','Action'},'ColumnWidth',{'2x','2x','4x'}, ...
                'CellSelectionCallback',@(~,event) app.go_to_issue(event));
            panel = app.tab(ui.Results,'Results',{22,'1x'});
            ui.OutputTitle = uilabel(panel,'Text','','FontWeight','bold','FontSize',14);
            ui.Output = uitable(panel);
            app.UI = ui;
            app.make_plot_controls();
        end

        function make_plot_controls(app)
            ui = app.UI;
            panel = aim.ui.make_grid(ui.Inputs,{28,28,20,110,28,48});
            ui.PlotOptions = panel;
            ui.Variable = app.input(panel,'Variable','dropdown','Items',{'Mole fractions', ...
                'Normalized mole fractions','Molar loadings','Pressure','Gas temperature','Wall temperature'}, ...
                'ValueChangedFcn',@(~,~) app.select_variable());
            ui.Location = app.input(panel,'Location','dropdown','Items',{'At the outlet','Across the column'}, ...
                'ValueChangedFcn',@(~,~) app.draw_profile());
            uilabel(panel,'Text','Components  (Ctrl or Shift for multiple)');
            ui.Series = uilistbox(panel,'Multiselect','on','Items',{},'ValueChangedFcn',@(~,~) app.draw_profile());
            ui.Time = app.input(panel,'Time (s)','numeric','Limits',[0 100], ...
                'ValueChangedFcn',@(~,~) app.draw_profile());
            row = aim.ui.make_grid(panel,{'1x'});
            row.Padding = [12 0 12 0];
            ui.Slider = uislider(row,'ValueChangedFcn',@(~,~) app.move_slider());
            app.UI = ui;
        end

        function tab_changed(app)
            ui = app.UI;
            profile = ui.Views.SelectedTab==ui.Profile.Tab;
            ui.PlotOptions.Visible = profile;
            ui.InputOptions.Visible = ~profile;
            if profile
                ui.SideTitle.Text = 'Plot options';
                ui.Inputs.RowHeight = {0,292};
            else
                ui.SideTitle.Text = 'Input sections';
                ui.Inputs.RowHeight{2} = 0;
                aim.ui.pin(ui.InputOptions);
            end
            scroll(ui.Inputs,'top');
        end

        function file_request(app,action)
            ui = app.UI;
            try
                switch action
                    case 'save'
                        file = app.save_path({'*.json','BreakLab configuration'},'BreakLabSimConfig.json');
                        if ~isempty(file)
                            app.save_config(file);
                            aim.recent_files('BreakLab',file);
                        end
                        return
                    case 'import'
                        files = app.open_files('*.bliso','Choose a component isotherm','off');
                        if ~isempty(files)
                            app.import_isotherm(files{1});
                        end
                        return
                    case 'load'
                        files = app.open_files('*.json','Load a BreakLab configuration','off');
                        if isempty(files)
                            return
                        end
                        file = files{1};
                    case 'example'
                        examples = aim.examples('BreakLab');
                        file = examples(ui.Example.ValueIndex).Files{1};
                end
                if app.confirm(true)
                    app.load_config(file);
                    if strcmp(action,'load')
                        aim.recent_files('BreakLab',file);
                    end
                end
            catch err
                app.report(err);
            end
        end

        function apply_config(app,s)
            ui = app.UI;
            app.Config = s;
            ui.Mode.ValueIndex = 1+s.CalcMode;
            ui.Method.ValueIndex = 2-s.MixtureMode;
            ui.Flow.ValueIndex = 1+s.FeedFlowType;
            ui.Count.Value = s.CompNum;
            ui.Component.Items = s.CompNames(2:end);
            ui.Component.ValueIndex = 1;
            ui.Sections.ValueIndex = 1;
            ui.Views.SelectedTab = ui.InputTab;
            ui.Results.SelectedTab = ui.MessageTab;
            if isempty(app.Result)
                ui.Variable.ValueIndex = 1;
                ui.Location.ValueIndex = 1;
                ui.Profile.X.Value = false;
                ui.Profile.Y.Value = false;
                ui.Profile.Legend.Value = true;
            end
            app.tab_changed();
            app.changed();
            app.Dirty = false;
        end

        function changed(app)
            ui = app.UI;
            app.Dirty = true;
            app.Issues = cell(0,4);
            ui.Validation.Data = {};
            ui.OverviewSource.ValueIndex = 1;
            app.show_settings();
            app.update_overview();
            app.status('Check the inputs before simulating.',ui.blue);
        end

        function clear_request(app)
            app.clear_results();
            app.UI.Views.SelectedTab = app.UI.InputTab;
            app.UI.Results.SelectedTab = app.UI.Overview.Parent.Parent;
            app.tab_changed();
            app.update_overview();
            app.status('Results cleared. Configuration retained.',app.UI.blue);
        end

        function update_overview(app)
            ui = app.UI;
            ui.OverviewSource.Enable = ~isempty(app.Result);
            if ui.OverviewSource.ValueIndex==2
                s = app.ResultInputs;
            else
                s = app.Config;
            end
            ui.Overview.Data = aim.breaklab.overview(s);
            if ~isempty(app.Result)
                s = app.ResultInputs;
            end
            ui.Summary.Text = sprintf('%s   |   %s   |   %s K   |   %s Pa', ...
                ui.Mode.Items{1+s.CalcMode},ui.Method.Items{2-s.MixtureMode}, ...
                aim.ui.result_text(s.FeedGas(1)),aim.ui.result_text(s.ColBed(1)));
            stale = aim.ui.result_state(ui,app.ResultInputs,app.Config);
            app.update_run_button();
            if stale
                ui.Summary.Text = ['Last run   |   ' ui.Summary.Text];
            end
            duration = s.NumPar(2);
            if app.Partial
                duration = app.Result.t(end);
                ui.Stale.Text = sprintf('Partial results through %s s of %s s.', ...
                    aim.ui.result_text(duration),aim.ui.result_text(s.NumPar(2)));
                if stale
                    ui.Stale.Text = ['Inputs changed. ' ui.Stale.Text];
                end
                ui.Stale.Visible = true;
                ui.Folder.Visible = false;
            else
                ui.Stale.Text = 'Inputs changed. Results and exports use the last simulation.';
            end
            ui.Details.Text = sprintf('%d gases   |   %g nodes   |   %s s',s.CompNum,s.NumPar(1),aim.ui.result_text(duration));
        end

        function set_modes(app)
            ui = app.UI;
            app.Config.CalcMode = ui.Mode.ValueIndex-1;
            app.Config.MixtureMode = 2-ui.Method.ValueIndex;
            app.changed();
        end

        function change_flow_unit(app)
            ui = app.UI;
            app.Config.FeedFlowType = ui.Flow.ValueIndex-1;
            ui.Sections.Value = 'Feed gas';
            app.changed();
            app.status(['The feed flow entry is unchanged. Check its value in ' ui.Flow.Value ' under Feed gas.'],ui.blue);
        end

        function component_count(app)
            ui = app.UI;
            s = app.Config;
            n = ui.Count.Value;
            for i = s.CompNum+1:n
                name = sprintf('Component %d',i-1);
                while any(strcmpi(s.CompNames,name))
                    name = [name '_']; %#ok<AGROW>
                end
                s.CompNames{i} = name;
                s.FeedMF(i) = 0;
                s.InitMF(i) = 0;
                s.FeedMM(i) = 0.02;
                s.MTC(i-1) = 0.1;
                s.IsothermParams(:,i-1) = [1;NaN(8,1)];
            end
            s.CompNum = n;
            s.CompNames = s.CompNames(1:n);
            s.FeedMF = s.FeedMF(1:n);
            s.InitMF = s.InitMF(1:n);
            s.FeedMM = s.FeedMM(1:n);
            s.MTC = s.MTC(1:n-1);
            s.IsothermParams(:,n:end) = repmat([1;NaN(8,1)],1,7-n);
            app.Config = s;
            ui.Component.Items = s.CompNames(2:end);
            ui.Sections.Value = 'Gas components';
            app.open_section();
            app.changed();
        end

        function open_section(app)
            ui = app.UI;
            if ui.Views.SelectedTab~=ui.InputTab
                ui.Views.SelectedTab = ui.InputTab;
                app.tab_changed();
            end
            app.show_settings();
        end

        function go_to_issue(app,event)
            if isempty(event.Indices) || isempty(app.Issues)
                return
            end
            issue = app.Issues(event.Indices(1),:);
            app.UI.Sections.Value = issue{1};
            if issue{4}>0
                app.UI.Component.ValueIndex = issue{4};
            end
            app.open_section();
            app.status([issue{2} '   |   ' issue{3}],app.UI.red);
        end

        function show_settings(app)
            ui = app.UI;
            s = app.Config;
            app.show_model();
            section = ui.Sections.Value;
            isotherms = strcmp(section,'Adsorption isotherms');
            ui.SettingsPanel.Visible = ~isotherms;
            ui.IsothermPanel.Visible = isotherms;
            if isotherms
                ui.SettingsPanel.Parent.RowHeight = {0,'1x'};
                return
            end
            ui.SettingsPanel.Parent.RowHeight = {'1x',0};
            ui.SettingsPanel.RowHeight{2} = 38;
            ui.Title.Text = section;
            ui.Settings.Data = {};
            ui.Settings.ColumnEditable = [false true false];
            % Keep small tolerances and transport properties legible.
            ui.Settings.ColumnFormat = {'char','shortG','char'};
            switch section
                case 'Gas components'
                    ui.Note.Text = sprintf('The first row is the carrier gas. Feed fractions must sum to one. Current total   %.8g',sum(s.FeedMF));
                    ui.Settings.ColumnName = {'Component','Feed fraction','Molar mass (kg/mol)'};
                    ui.Settings.ColumnEditable = [true true true];
                    ui.Settings.ColumnFormat = {'char','numeric','numeric'};
                    data = [s.CompNames',num2cell([s.FeedMF',s.FeedMM'])];
                case 'Mass transfer'
                    ui.Note.Text = 'Enter a mass transfer coefficient for each adsorbing gas. The carrier is excluded.';
                    ui.Settings.ColumnName = {'Component','Coefficient','Unit'};
                    data = [s.CompNames(2:end)',num2cell(s.MTC'),repmat({'1/s'},s.CompNum-1,1)];
                case 'Initial conditions'
                    ui.Note.Text = sprintf('Gas in the bed at time zero. Initial fractions must sum to one. Current total   %.8g',sum(s.InitMF));
                    ui.Settings.ColumnName = {'Component','Initial fraction','Unit'};
                    data = [s.CompNames',num2cell(s.InitMF'),repmat({'1'},s.CompNum,1)];
                otherwise
                    ui.Note.Text = 'Edit the Value column. Use the units shown for each entry.';
                    if strcmp(section,'Feed gas') && s.FeedFlowType
                        ui.SettingsPanel.RowHeight{2} = 58;
                        ui.Note.Text = ['BreakLab converts SCCM (cm³/min at 273.15 K and 101,325 Pa) to m³/s at the feed temperature ' ...
                            'and adsorption pressure. Dividing by the internal cross-sectional area of the column gives the feed velocity.'];
                    elseif ~s.CalcMode && ismember(section,{'Feed gas','Column geometry','Adsorbent properties','Thermal properties'})
                        ui.Note.Text = 'Isothermal operation holds temperature constant. Select Nonisothermal to edit heat transfer and thermal properties.';
                    end
                    ui.Settings.ColumnName = {'Setting','Value','Unit'};
                    rows = aim.breaklab.settings(s);
                    app.Rows = rows(strcmp(rows(:,1),section),:);
                    data = app.Rows(:,[2 4 5]);
                    for k = 1:size(data,1)
                        data{k,2} = s.(app.Rows{k,3})(app.Rows{k,4});
                    end
            end
            ui.Settings.ColumnWidth = {'4x','3x','3x'};
            ui.Settings.Data = data;
        end

        function edit_setting(app,event)
            ui = app.UI;
            row = event.Indices(1);
            col = event.Indices(2);
            value = event.NewData;
            if ~isempty(event.Error) || isempty(value) || (isnumeric(value) && ~isreal(value))
                app.show_settings();
                app.status('Check the value and units for this field.',ui.red);
                return
            end
            switch ui.Sections.Value
                case 'Gas components'
                    if col==1
                        names = app.Config.CompNames;
                        names{row} = strtrim(value);
                        if isempty(names{row}) || numel(unique(lower(string(names))))~=numel(names)
                            app.show_settings();
                            app.status('Use a unique name for each gas.',ui.red);
                            return
                        end
                        app.Config.CompNames = names;
                        ui.Component.Items = names(2:end);
                    elseif col==2
                        app.Config.FeedMF(row) = value;
                    else
                        app.Config.FeedMM(row) = value;
                    end
                case 'Mass transfer'
                    app.Config.MTC(row) = value;
                case 'Initial conditions'
                    app.Config.InitMF(row) = value;
                otherwise
                    field = app.Rows{row,3};
                    index = app.Rows{row,4};
                    app.Config.(field)(index) = value;
            end
            app.changed();
        end

        function show_model(app)
            ui = app.UI;
            k = ui.Component.ValueIndex;
            ui.Model.ValueIndex = app.Config.IsothermParams(1,k);
            [data,app.ParameterRows,formula,height] = aim.breaklab.isotherm(app.Config,k);
            ui.Equation.Parent.RowHeight{2} = height;
            ui.Equation.Text = formula;
            ui.Parameters.Data = data;
        end

        function model_changed(app)
            k = app.UI.Component.ValueIndex;
            app.Config.IsothermParams(1:7,k) = [app.UI.Model.ValueIndex;NaN(6,1)];
            app.changed();
        end

        function edit_parameter(app,event)
            if ~isempty(event.Error) || isempty(event.NewData) || ~isreal(event.NewData)
                app.show_model();
                app.status('Enter a real numeric isotherm parameter.',app.UI.red);
                return
            end
            row = app.ParameterRows(event.Indices(1));
            app.Config.IsothermParams(row,app.UI.Component.ValueIndex) = event.NewData;
            app.changed();
        end

        function select_variable(app)
            ui = app.UI;
            names = app.ResultInputs.CompNames;
            if ui.Variable.ValueIndex>3
                names = {};
            elseif ui.Variable.ValueIndex==3
                names = names(2:end);
            end
            ui.Series.Items = names;
            ui.Series.Enable = ~isempty(names);
            if ~isempty(names)
                ui.Series.Value = names;
            end
            app.draw_profile();
        end

        function move_slider(app)
            app.UI.Time.Value = app.UI.Slider.Value;
            app.draw_profile();
        end

        function [values,names,unit] = series_data(app,variable,components,timeIndex)
            sol = app.Result;
            s = app.ResultInputs;
            switch variable
                case 'Pressure'
                    values = {sol.P};
                    names = {'Pressure'};
                    unit = 'Pa';
                case 'Gas temperature'
                    values = {sol.T};
                    names = {'Gas temperature'};
                    unit = 'K';
                case 'Wall temperature'
                    values = {sol.Tw};
                    names = {'Wall temperature'};
                    unit = 'K';
                otherwise
                    % The first gas is the carrier. The solver stores it last.
                    order = [5 1:s.CompNum-1];
                    selected = find(ismember(s.CompNames,components));
                    if isempty(selected)
                        error('AIM:NoComponents','Select a gas from the last simulation.')
                    end
                    names = s.CompNames(selected);
                    values = cell(1,numel(selected));
                    unit = '1';
                    for k = 1:numel(selected)
                        j = selected(k);
                        id = order(j);
                        if strcmp(variable,'Molar loadings')
                            values{k} = sol.(sprintf('x%dC%d',id,id));
                            unit = 'mol/kg';
                        else
                            values{k} = sol.(sprintf('C%d',id));
                        end
                    end
            end

            % Only exports need every node and time. Slice before normalizing.
            if nargin==4
                for k = 1:numel(values)
                    if isempty(timeIndex)
                        values{k} = values{k}(:,end);
                    else
                        values{k} = values{k}(timeIndex,:)';
                    end
                end
            end
            if strcmp(variable,'Normalized mole fractions')
                feed = s.FeedMF(selected);
                feed(feed==0) = 1e-5; % Same convention as plots.m
                for k = 1:numel(values)
                    values{k} = values{k}/feed(k);
                end
            end
        end

        function draw_profile(app)
            ui = app.UI;
            if isempty(app.Result)
                return
            end
            if ui.Series.Enable && isempty(ui.Series.Value)
                ui.Series.Value = ui.Series.Items(1);
            end
            column = ui.Location.ValueIndex==2;
            ui.Time.Enable = column;
            ui.Slider.Enable = column;
            t = app.Result.t;
            if column
                [~,index] = min(abs(t-ui.Time.Value));
                ui.Time.Value = t(index);
                ui.Slider.Value = t(index);
                n = app.ResultInputs.NumPar(1);
                L = app.ResultInputs.ColBed(2);
                x = [0,((1:n)-0.5)/n,1]'*L;
                label = 'Length (m)';
                titleText = sprintf('Across the column at %s s',aim.ui.result_text(t(index)));
            else
                index = [];
                x = t;
                label = 'Time (s)';
                titleText = 'Outlet results';
            end
            ui.OutputTitle.Text = [titleText '   |   ' ui.Variable.Value];
            if app.Partial
                titleText = [titleText '   |   Partial results'];
            end
            [values,names,unit] = app.series_data(ui.Variable.Value,ui.Series.Value,index);
            y = [values{:}];
            if strcmp(unit,'Pa')
                y = y/1000;
                unit = 'kPa';
            end
            % Mole fractions and normalized fractions are dimensionless.
            suffix = '';
            if ~strcmp(unit,'1')
                suffix = [' (' unit ')'];
            end
            ax = ui.Profile.Axes;
            app.clear_plot(ui.Profile);
            plot(ax,x,y,'LineWidth',2);
            grid(ax,'on');
            xlabel(ax,label);
            ylabel(ax,[ui.Variable.Value suffix]);
            title(ax,titleText);
            if ui.Series.Enable
                legend(ax,names,'Interpreter','none','Location','best');
            end
            app.display_plot(ui.Profile);
            ui.Output.ColumnName = [{label},strcat(names,suffix)];
            ui.Output.Data = [x y];
            ui.Output.ColumnFormat = aim.ui.result_formats(ui.Output.Data);
            if strcmp(ui.Variable.Value,'Normalized mole fractions') && any(app.ResultInputs.FeedMF==0)
                app.status('For gases with zero feed, normalized fractions use a denominator of 1e-5.',ui.amber);
            else
                app.status('Save results offers all nodes and times or the displayed table.',ui.blue);
            end
        end
    end
end

function [solution,completed,checkpoint] = simulate(inputs,dialog,restart)
    % Let ode15s return the accepted time points when it cannot advance.
    previous = warning('on','MATLAB:ode15s:IntegrationTolNotMet');
    restore = onCleanup(@() warning(previous));
    [solution,completed,checkpoint] = Adsorption_Breakthrough_case(inputs,dialog,restart);
    if numel(solution.t)<2 || ~isfinite(solution.t(end)) || solution.t(end)<=solution.t(1)
        error('AIM:NoSimulationOutput','No data beyond the starting time.')
    end
end
