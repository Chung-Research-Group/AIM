classdef HeatFitPreview < AIMModulePreview
    %HEATFITPREVIEW Fit isotherms at several measured temperatures.
    properties (SetAccess = private)
        SettingsFigure = []
    end
    properties (Access = private)
        Overrides
        Models = aim.isotherm_models()
    end

    methods
        function app = HeatFitPreview(files, visible)
            app@AIMModulePreview('HeatFit','Estimate Heat');
            if nargin < 2
                visible = 'on';
            end
            app.make_controls();
            app.reset();
            if nargin > 0 && ~isempty(files)
                app.load_data(files);
            end
            app.show(visible);
            if nargout == 0
                clear app
            end
        end

        function delete(app)
            if isgraphics(app.SettingsFigure)
                delete(app.SettingsFigure);
            end
        end

        function load_data(app, files)
            files = cellstr(files);
            count = numel(files);
            input = cell(1,count);
            summary = cell(count,4);
            for i = 1:count
                % HeatFit uses measured pressures and does not require a common P0.
                [input{i},p,q,~,T,unit] = aim.io.read_isofit_data(files{i},false);
                if ~isempty(unit) && ~ismember(lower(unit),{'k','kelvin'})
                    error('AIM:TemperatureUnit','Convert temperatures to kelvin before fitting.')
                end
                if i > 1 && (~strcmp(p,pressure) || ~strcmp(q,uptake))
                    error('AIM:MixedUnits','Use the same pressure and uptake units in every file.')
                end
                pressure = p;
                uptake = q;
                [~,name,ext] = fileparts(files{i});
                summary(i,:) = {[name ext],T,size(input{i},1),size(input{i},1)};
            end
            data = NaN(max(cell2mat(summary(:,3))),2*count);
            for i = 1:count
                data(1:summary{i,3},2*i-1:2*i) = input{i};
            end
            ui = app.UI;
            ui.Data.Data = data;
            ui.Sources.Data = summary;
            ui.PressureUnit.Value = pressure;
            ui.LoadingUnit.Value = uptake;
            app.Overrides = cell(1,11);
            ui.Messages.Value = {'Check the temperatures in kelvin before fitting.'};
            ui.Views.SelectedTab = ui.DataTab;
            ui.Results.SelectedTab = ui.MessageTab;
            app.update_reference(0);
            app.changed();
            app.Dirty = false;
        end

        function reset(app)
            ui = app.UI;
            app.clear_result();
            app.clear_plot(ui.Residual);
            app.clear_plot(ui.Heat);
            ui.Parameters.Data = {};
            ui.Statistics.Data = {};
            ui.Scores.Data = {};
            ui.Method.Value = 'Clausius-Clapeyron';
            ui.Model.Value = app.Models{1};
            ui.Algorithm.Value = 'auto';
            ui.Weights.Value = 'Uniform';
            ui.Multi.Value = false;
            ui.NumA.Value = 7;
            ui.NumB.Value = 3;
            ui.PressureUnit.Value = '';
            ui.LoadingUnit.Value = '';
            ui.Data.Data = [];
            ui.Data.ColumnName = {'Pressure','Uptake'};
            ui.Sources.Data = {};
            ui.Reference.Items = {'Load data first'};
            ui.Views.SelectedTab = ui.DataTab;
            ui.Results.SelectedTab = ui.MessageTab;
            ui.Messages.Value = {'Select one file per temperature in a single import, or try the CO2 example.'};
            for item = {ui.Iso,ui.Residual,ui.Heat}
                view = item{1};
                view.X.Value = false;
                view.Y.Value = false;
                view.Band.Value = true;
                view.Legend.Value = true;
            end
            app.Overrides = cell(1,11);
            app.changed();
            app.Dirty = false;
        end

        function run(app)
            ui = app.UI;
            if ~ui.Run.Enable
                return
            end
            cleanup = app.progress('Fitting isotherms and estimating heat...'); %#ok<NASGU>
            started = tic;
            try
                [P,q,T] = app.measurements();
                opt = app.defaults();
                for k = 1:numel(opt)
                    if ~isempty(app.Overrides{k})
                        opt{k} = app.Overrides{k};
                    end
                end
                model = app.selected_model();
                auto = strcmp(model,'Auto');
                multi = ui.Multi.Value && ui.Multi.Enable;
                theta = [];
                comparison = {};
                if ~strcmp(model,'Virial')
                    options = zeros(8,9,3);
                    for k = 1:9
                        options(1:size(opt{k},1),k,:) = reshape(opt{k},[],1,3);
                    end
                    options(7:8,1,:) = reshape(opt{10},2,1,3);
                    [~,~,theta,~,fit] = Isotherm_fitting_diffT(model,P,q,T,ui.Reference.ValueIndex, ...
                        options(:,:,1),options(:,:,2),options(:,:,3),ui.Algorithm.Value, ...
                        ui.Weights.Value,false,false,app.Models,multi);
                end
                if auto || strcmp(model,'Virial')
                    v = opt{11};
                    [~,~,vir] = Virial_fitting(P,q,T,v(:,1),v(:,2),v(:,3),ui.NumA.Value, ...
                        'Uniform','false',false,multi);
                    if auto
                        % Preserve the existing HeatFit selection rule and label its different responses.
                        scores = [fit.RMSE_all(:),fit.r2_all(:);vir.RMSE,vir.r2];
                        converged = [fit.EF_all(:);vir.EF] > 0;
                        scores(~converged,:) = NaN;
                        if vir.RMSE < fit.RMSE
                            fit = vir;
                        end
                        models = [app.Models {'Virial'}]';
                        state = repmat("Converged",numel(models),1);
                        state(~converged) = "Failed";
                        state(strcmp(models,fit.name)) = "Selected";
                        response = [repmat({'Reference q'},9,1); {'ln P'}];
                        comparison = [models,response,num2cell(scores),cellstr(state)];
                        ui.Scores.ColumnFormat = [{'char','char'},aim.ui.result_formats(scores),{'char'}];
                    else
                        fit = vir;
                    end
                end
                app.show_fit(fit,P,q,T,theta);
                ui.Scores.Data = comparison;
                app.Result = fit;
                app.ResultInputs = app.fit_inputs();
                aim.ui.result_state(ui);
                ui.Details.Text = sprintf('%d series   |   %.2f s',numel(T),toc(started));
                app.Dirty = true;
            catch err
                app.report(err);
            end
        end

        function export_parameters(app, filename)
            if isempty(app.Result)
                error('AIM:NoCurrentFit','Estimate heat before exporting.')
            end
            aim.io.write_bliso(filename,app.Result);
            app.status('Parameters exported.',app.UI.green);
        end

        function export_request(app)
            name = app.save_path({'*.bliso','HeatFit parameters'},'heatfit.bliso');
            if ~isempty(name)
                try
                    app.export_parameters(name);
                catch err
                    app.report(err);
                end
            end
        end
    end

    methods (Access = private)
        function make_controls(app)
            ui = app.UI;
            ui.Export.Text = 'Export parameters...';
            left = ui.Inputs;
            left.RowHeight = {23,30,27,27,28,0,28,28,23,28,28,23,20};
            left.RowSpacing = 4;
            left.Padding = [14 4 14 4];
            uilabel(left,'Text','Data','FontWeight','bold','FontSize',15);
            row = aim.ui.make_grid(left,{'1x'},{'1x','1x'});
            ui.Import = uibutton(row,'Text','Import files...','ButtonPushedFcn',@(~,~) app.import_files(false));
            ui.Example = uibutton(row,'Text','Try example','ButtonPushedFcn',@(~,~) app.import_files(true));
            ui.PressureUnit = app.input(left,'Pressure unit','text');
            ui.LoadingUnit = app.input(left,'Uptake unit','text');
            ui.Reference = app.input(left,'Reference (K)','dropdown');

            ui.ModelPanel = uipanel(left,'BorderType','none','AutoResizeChildren','off');
            ui.Pinned = aim.ui.make_grid(ui.ModelPanel,{23,30,30,90,30});
            ui.Pinned.RowSpacing = 4;
            ui.Title = uilabel(ui.Pinned,'Text','Heat estimation model','FontSize',15,'FontWeight','bold');
            ui.Method = uidropdown(ui.Pinned,'Items',{'Clausius-Clapeyron','Virial','Auto'});
            ui.Model = uidropdown(ui.Pinned,'Items',app.Models,'Tooltip','Reference isotherm model');
            ui.Equation = uilabel(ui.Pinned,'Text','','HorizontalAlignment','center','FontSize',13);
            ui.Bounds = uibutton(ui.Pinned,'Text','Edit initial guesses and bounds...', ...
                'ButtonPushedFcn',@(~,~) app.bounds());
            ui.NumA = app.input(left,'a coefficients','spinner','Limits',[1 Inf]);
            ui.NumB = app.input(left,'b coefficients','spinner','Limits',[1 Inf]);

            uilabel(left,'Text','Solver settings','FontWeight','bold','FontSize',15);
            ui.Algorithm = app.input(left,'Heat algorithm','dropdown','Items', ...
                {'Auto','Trust-region-reflective','Levenberg-Marquardt','Interior-point'}, ...
                'ItemsData',{'auto','1','2','3'});
            ui.Weights = app.input(left,'Weighting','dropdown','Items',{'Uniform','Biased'});
            ui.Multi = uicheckbox(left,'Text','Use MultiStart');
            ui.Note = uilabel(left,'Text','','WordWrap','on','FontColor',ui.muted);
            panel = app.tab(ui.Views,'Data',{22,99,'1x'});
            ui.DataTab = panel.Parent;
            uilabel(panel,'Text','Edit temperatures in kelvin. Each data column pair belongs to one file.');
            ui.Sources = uitable(panel,'ColumnName',{'File','Temperature (K)','Points','Usable'}, ...
                'ColumnEditable',[false true false false],'ColumnWidth',{'3x',125,68,68});
            ui.Data = uitable(panel,'ColumnEditable',true);
            ui.Iso = app.plot_tab('Isotherm',true);
            ui.Residual = app.plot_tab('Residual',false);
            ui.Residual.Y.Visible = 'off';
            ui.Heat = app.plot_tab('Heat of adsorption',true);
            ui.Parameters = uitable(app.tab(ui.Results,'Parameters',{'1x'}), ...
                'ColumnName',{'Parameter','Estimate','Standard error','Unit'}, ...
                'ColumnWidth',{'1x','1x','1x','1x'},'RowName',{});
            ui.Statistics = uitable(app.tab(ui.Results,'Statistics',{'1x'}), ...
                'ColumnName',{'Statistic','Value'},'ColumnWidth',{'1x','1x'},'RowName',{});
            panel = app.tab(ui.Results,'Model Comparison',{32,'1x'});
            uilabel(panel,'Text',['Auto compares conventional models at the reference temperature. ' ...
                'Virial scores use log pressure. Scores on different scales are not directly comparable.'], ...
                'WordWrap','on','FontColor',ui.muted);
            ui.Scores = uitable(panel,'ColumnName',{'Model','Response','RMSE','R²','Status'}, ...
                'ColumnSortable',true,'RowName',{},'ColumnWidth',{'3x','2x','2x','2x','2x'});
            controls = {ui.Method,ui.Model,ui.Reference,ui.Algorithm,ui.Weights,ui.Multi,ui.PressureUnit,ui.LoadingUnit};
            for k = 1:numel(controls)
                controls{k}.ValueChangedFcn = @(~,~) app.changed();
            end
            ui.NumA.ValueChangedFcn = @(~,~) app.counts_changed();
            ui.NumB.ValueChangedFcn = @(~,~) app.counts_changed();
            ui.Data.CellEditCallback = @(field,event) app.edit(field,event);
            ui.Sources.CellEditCallback = @(field,event) app.edit(field,event);
            app.UI = ui;
        end

        function import_files(app, example)
            if example
                item = aim.examples('HeatFit');
                files = item.Files;
            else
                files = app.open_files({'*.csv;*.txt;*.dat;*.xlsx;*.aif','Isotherm data'}, ...
                    'Select a file for each temperature','on');
            end
            if ~isempty(files) && app.confirm(true)
                try
                    app.load_data(files);
                    if ~example
                        aim.recent_files('HeatFit',files);
                    end
                catch err
                    app.report(err);
                end
            end
        end

        function [P,q,T] = measurements(app)
            data = app.UI.Data.Data;
            P = data(:,1:2:end);
            q = data(:,2:2:end);
            T = cell2mat(app.UI.Sources.Data(:,2))';
        end

        function update_reference(app, index)
            ui = app.UI;
            [~,~,T] = app.measurements();
            if index < 1
                [~,index] = min(T);
            end
            ids = (1:numel(T))';
            ui.Reference.Items = cellstr(compose("%g  (file %d)",T(:),ids));
            ui.Reference.ValueIndex = index;
            ui.Data.ColumnName = cellstr(reshape(["P "+ids, "q "+ids]',[],1));
        end

        function edit(app, field, event)
            ui = app.UI;
            row = event.Indices(1);
            col = event.Indices(2);
            if isequal(field,ui.Sources)
                if ~isfinite(event.NewData) || event.NewData <= 0
                    field.Data{row,col} = event.PreviousData;
                    app.status('Enter a positive temperature in kelvin.',ui.red);
                    return
                end
                app.update_reference(ui.Reference.ValueIndex);
            else
                if ~isfinite(event.NewData) || (mod(col,2)==1 && event.NewData<0)
                    field.Data(row,col) = event.PreviousData;
                    app.status('Enter finite measurements and nonnegative pressure.',ui.red);
                    return
                end
            end
            app.Dirty = true;
            app.changed();
        end

        function values = defaults(app)
            [~,q,~] = app.measurements();
            values = cell(1,11);
            for i = 1:9
                opt = isotherm_fit_opt(app.Models{i},q(isfinite(q)));
                values{i} = [opt.guess(:),opt.lb(:),opt.ub(:)];
            end
            values{10} = [0 -1e5 0; 1 0 1000];
            values{11} = repmat([0 -Inf Inf],app.UI.NumA.Value+app.UI.NumB.Value,1);
        end

        function counts_changed(app)
            app.Overrides{11} = [];
            app.changed();
        end

        function bounds(app)
            fig = app.UIFigure;
            style = fig.WindowStyle;
            state = fig.WindowState;
            items = [app.Models,{'Heat and multiplier','Virial'}];
            app.SettingsFigure = aim.fit.isofit_settings_preview(app.UI,items,app.defaults(),app.Overrides, ...
                @(values) app.apply(values),@() aim.ui.restore_window(fig,style,state),app.selected_model());
        end

        function apply(app, values)
            if ~isequaln(values,app.Overrides)
                app.Overrides = values;
                app.Dirty = true;
                app.changed();
            end
        end

        function model = selected_model(app)
            model = app.UI.Method.Value;
            if strcmp(model,'Clausius-Clapeyron')
                model = app.UI.Model.Value;
            end
        end

        function show_equation(app, model)
            ui = app.UI;
            manual = strcmp(ui.Method.Value,'Clausius-Clapeyron');
            ui.Model.Visible = manual;
            ui.Pinned.RowHeight{3} = 30*manual;
            if strcmp(model,'Auto')
                ui.Equation.Interpreter = 'none';
                ui.Equation.Text = {'Compare nine isotherms and Virial.', 'Fit to see the selected equation.'};
                height = 46;
            else
                [~,~,~,ui.Equation.Text,height] = aim.fit.heatfit_parameters(model,ui);
                ui.Equation.Interpreter = 'latex';
            end
            ui.Pinned.RowHeight{4} = height;
            aim.ui.pin(ui.Pinned,ui.ModelPanel);
        end

        function inputs = fit_inputs(app)
            ui = app.UI;
            model = app.selected_model();
            auto = strcmp(model,'Auto');
            inputs = {ui.Data.Data,ui.Sources.Data(:,2),ui.PressureUnit.Value,ui.LoadingUnit.Value, ...
                model,ui.Multi.Value && ui.Multi.Enable};
            if ~strcmp(model,'Virial')
                active = strcmp(app.Models,model) | auto;
                inputs{end+1} = {ui.Reference.ValueIndex,ui.Algorithm.Value,ui.Weights.Value, ...
                    app.Overrides(active),app.Overrides{10}};
            end
            if auto || strcmp(model,'Virial')
                inputs{end+1} = {ui.NumA.Value,ui.NumB.Value,app.Overrides{11}};
            end
        end

        function changed(app)
            ui = app.UI;
            if isempty(app.Result)
                app.clear_plot(ui.Iso);
            end
            model = app.selected_model();
            virial = strcmp(model,'Virial');
            auto = strcmp(model,'Auto');
            for item = {ui.Reference,ui.Algorithm,ui.Weights,ui.NumA,ui.NumB}
                field = item{1};
                show = ~virial;
                if isequal(field,ui.NumA) || isequal(field,ui.NumB)
                    show = virial || auto;
                end
                field.Parent.Visible = show;
                ui.Inputs.RowHeight{field.Parent.Layout.Row} = 28*show;
            end
            app.show_equation(model);
            available = ~isempty(which('MultiStart')) && license('test','GADS_Toolbox');
            ui.Multi.Enable = available && ~auto;
            if ~available
                ui.Note.Text = 'MultiStart requires Global Optimization Toolbox.';
            elseif auto
                ui.Note.Text = 'MultiStart is disabled for Auto.';
            elseif virial
                ui.Note.Text = 'Virial uses positive pairs and uniform weights.';
            else
                ui.Note.Text = 'Edit heat and multiplier bounds above.';
            end
            ui.Run.Enable = false;
            ui.Bounds.Enable = ~isempty(ui.Data.Data);
            ui.Details.Text = '';
            if isempty(ui.Data.Data)
                app.status('Import data at two or more temperatures.',ui.muted);
                return
            end
            [P,q,T] = app.measurements();
            stale = aim.ui.result_state(ui,app.ResultInputs,app.fit_inputs());
            if ~stale && auto && ~isempty(app.Result)
                app.show_equation(app.Result.name);
            end
            ui.Details.Text = sprintf('%d files   |   %d temperatures',numel(T),numel(unique(T(isfinite(T)))));
            if any(~isfinite(T) | T <= 0)
                app.status('Enter all temperatures in kelvin in Data.',ui.red);
                return
            end
            valid = isfinite(P) & isfinite(q);
            if any(xor(isfinite(P),isfinite(q)),'all')
                app.status('Complete each pressure and uptake pair in Data.',ui.red);
                return
            end
            if virial
                valid = valid & P>0 & q>0;
            end
            ui.Sources.Data(:,4) = num2cell(sum(valid,1)');
            if numel(unique(T(any(valid,1))))<2
                app.status('Use IsoFit for one temperature. Heat estimation needs two distinct temperatures.',ui.red);
                return
            end
            if ~virial && strcmp(ui.Weights.Value,'Biased') && any(q(valid)==0)
                app.status('Use Uniform weighting for zero uptake.',ui.red);
                return
            end
            if isempty(app.Result)
                isotherm_plots(ui.Iso.Axes,P,q,true,T,[],false,false, ...
                    ui.PressureUnit.Value,ui.LoadingUnit.Value,'K',1);
                app.display_plot(ui.Iso);
            end
            ui.Run.Enable = true;
            app.status('Ready to estimate heat.',ui.blue);
        end

        function show_fit(app,fit,P,q,T,theta)
            ui = app.UI;
            virial = strcmp(fit.name,'Virial');
            app.show_equation(fit.name);
            isotherm_plots(ui.Iso.Axes,P,q,true,T,fit,false,false, ...
                ui.PressureUnit.Value,ui.LoadingUnit.Value,'K',1,virial,ui.NumA.Value);
            heat_plot(ui.Heat.Axes,P,q,true,T,fit,false,false,ui.LoadingUnit.Value);
            app.display_plot(ui.Iso);
            app.display_plot(ui.Heat);
            [names,units] = aim.fit.heatfit_parameters(fit.name,ui);
            if virial
                names{end+1} = 'ΔH at zero uptake';
                heat = fit.dH_inf;
                heat_se = fit.dH_inf_std_error;
                response = 'ln P';
                ui.Sources.Data(:,4) = num2cell(sum(P>0 & q>0,1)');
                ui.Iso.Band.Tooltip = 'Horizontal limits for pressure at each measured uptake.';
            else
                names{end+1} = 'ΔH';
                heat = fit.dH;
                heat_se = fit.dH_std_error;
                response = 'Uptake';
                predicted = exp(-heat/8.3144*(1./T-1/fit.T_ref));
                ui.Iso.Band.Tooltip = 'Vertical limits for mean uptake at each measured pressure.';
            end
            units{end+1} = 'kJ/mol';
            values = [fit.fitted_params(:),fit.std_error(:);heat/1000,heat_se/1000];
            formatted = arrayfun(@aim.ui.result_text,values,'UniformOutput',false);
            ui.Parameters.Data = [names(:),formatted,units(:)];
            ui.Statistics.Data = {'Response',response;'RMSE',aim.ui.result_text(fit.RMSE); ...
                'R²',aim.ui.result_text(fit.r2);'Temperatures (K)',aim.ui.result_text(T);'Exit flag',fit.EF};
            if ~virial
                ui.Statistics.Data = [ui.Statistics.Data; ...
                    {'Reference temperature (K)',aim.ui.result_text(fit.T_ref); ...
                     'Fitted multipliers',aim.ui.result_text(theta); ...
                     'Predicted multipliers',aim.ui.result_text(predicted)}];
            end
            ax = ui.Residual.Axes;
            cla(ax,'reset');
            hold(ax,'on');
            for k = 1:numel(T)
                rows = isfinite(P(:,k)) & isfinite(q(:,k));
                if virial
                    rows = rows & P(:,k)>0 & q(:,k)>0;
                    residual = log(P(rows,k))-fit.fun(fit.fitted_params,q(rows,k),T(k),fit.num_a);
                else
                    residual = q(rows,k)-fit.fun(fit.fitted_params,fit.ci_predictor(rows,k));
                end
                scatter(ax,P(rows,k),residual,24,'filled','DisplayName',sprintf('%g K',T(k)));
            end
            yline(ax,0,'--','HandleVisibility','off');
            hold(ax,'off');
            xlabel(ax,['Pressure (' ui.PressureUnit.Value ')']);
            ylabel(ax,[response ' residual']);
            legend(ax,'show');
            grid(ax,'on');
            app.display_plot(ui.Residual);
            ui.Summary.Text = sprintf('%s   |   %s RMSE  %s   |   R²  %s', ...
                fit.name,response,aim.ui.result_text(fit.RMSE),aim.ui.result_text(fit.r2));
            ui.Views.SelectedTab = ui.Iso.Tab;
            ui.Results.SelectedTab = ui.Parameters.Parent.Parent;
            ui.Export.Enable = 'on';
            app.log_message(ui.Summary.Text);
            if ~any(isfinite(fit.dH))
                app.status('The isotherm was fitted. Heat is unavailable for these data.',ui.amber);
            elseif ~ui.Heat.Band.Enable || ~ui.Iso.Band.Enable
                app.status('Fit complete. Some confidence limits are unavailable.',ui.amber);
            else
                app.status('Fit complete. Heat of adsorption shows −ΔH in kJ/mol.',ui.green);
            end
        end
    end
end
