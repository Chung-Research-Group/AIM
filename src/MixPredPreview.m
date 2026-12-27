classdef MixPredPreview < AIMModulePreview
    %MIXPREDPREVIEW Inspect pure-component isotherms before mixture prediction.
    properties (SetAccess = private)
        Parameters = zeros(9,0)
    end

    methods
        function app = MixPredPreview(files, visible)
            app@AIMModulePreview('MixPred','Predict');
            if nargin<2
                visible = 'on';
            end
            app.make_controls();
            app.reset();
            if nargin>0 && ~isempty(files)
                app.add_files(files);
            end
            app.show(visible);
            if nargout == 0
                clear app
            end
        end

        function reset(app)
            ui = app.UI;
            app.clear_result();
            app.clear_plot(ui.Uptake);
            app.clear_plot(ui.Fractions);
            ui.Series.Items = {};
            ui.Series.Enable = false;
            ui.Values.Data = [];
            ui.Values.ColumnName = {};
            app.Parameters = zeros(9,0);
            ui.Components.Data = cell(0,5);
            ui.Method.Value = 'IAST';
            ui.Spacing.Value = 'Linear';
            ui.Start.Value = 1;
            ui.End.Value = 1000;
            ui.Count.Value = 100;
            for item = {ui.Uptake,ui.Fractions}
                view = item{1};
                view.X.Value = false;
                view.Y.Value = false;
                view.Legend.Value = true;
            end
            ui.Views.SelectedTab = ui.DataTab;
            ui.Results.SelectedTab = ui.MessageTab;
            ui.Messages.Value = {'Import at least two .bliso files or try CH4 and CO2 from Section 8.2.'};
            app.refresh_components();
            app.Dirty = false;
        end

        function add_files(app, files, replace)
            % Read the complete selection before changing the current mixture.
            files = cellstr(files);
            data = app.UI.Components.Data;
            params = app.Parameters;
            if nargin>2 && replace
                data = cell(0,5);
                params = zeros(9,0);
            end
            count = size(data,1);
            params = [params, zeros(9,numel(files))];
            data = [data; cell(numel(files),5)];
            for k = 1:numel(files)
                [p,model] = aim.io.read_bliso(files{k});
                [~,name,ext] = fileparts(files{k});
                if any(strcmpi(name,data(1:count+k-1,1)))
                    error('AIM:DuplicateComponent','Rename the existing %s component before adding it again.',name)
                end
                p(8:9) = 0;
                p(isnan(p)) = 0;
                params(:,count+k) = p;
                data(count+k,:) = {name,model,1,1,[name ext]};
            end
            if count==0
                data(:,3) = {1/size(data,1)};
            end
            app.UI.Components.Data = data;
            app.Parameters = params;
            app.UI.Views.SelectedTab = app.UI.DataTab;
            app.refresh_components();
        end

        function run(app)
            ui = app.UI;
            if ~ui.Run.Enable
                return
            end
            cleanup = app.progress('Calculating mixture uptake...'); %#ok<NASGU>
            started = tic;
            try
                data = ui.Components.Data;
                n = size(data,1);
                y = cell2mat(data(:,4))';
                if strcmp(ui.Spacing.Value,'Linear')
                    pressure = linspace(ui.Start.Value,ui.End.Value,ui.Count.Value)';
                else
                    pressure = logspace(ui.Start.Value,ui.End.Value,ui.Count.Value)';
                end
                if strcmp(ui.Method.Value,'IAST')
                    feed = repmat(y,numel(pressure),1);
                    q = IAST_func_mix_pred_app_NR(n,app.Parameters,pressure,feed,298);
                else
                    q = EDSL_func_mix_pred_app(n,app.Parameters,pressure,y,298);
                end
                if ~isreal(q) || any(~isfinite(q),'all') || any(sum(q,2)<=0)
                    error('AIM:InvalidMixture','Check pressure and isotherms. Total uptake must be real, finite and positive.')
                end
                result.pressure = pressure;
                result.loading = q;
                result.fractions = q ./ sum(q,2);
                result.names = data(:,1)';
                result.composition = y;
                mixture_plots(ui.Uptake.Axes,n,result.names,pressure,q,false,false,0,'Pa','mol/kg');
                mixture_plots(ui.Fractions.Axes,n,result.names,pressure,q,false,false,1,'Pa','mol/kg');
                app.display_plot(ui.Uptake);
                app.display_plot(ui.Fractions);
                ui.Series.Items = result.names;
                ui.Series.Value = result.names;
                ui.Series.Enable = true;
                ui.Values.ColumnName = [{'Pressure (Pa)'},strcat(result.names,' (mol/kg)'),strcat('x_',result.names)];
                ui.Values.Data = [pressure,q,result.fractions];
                ui.Values.ColumnFormat = aim.ui.result_formats(ui.Values.Data);
                app.Result = result;
                app.ResultInputs = app.mixture_inputs();
                aim.ui.result_state(ui);
                ui.Summary.Text = sprintf('%s   |   %d components   |   %s to %s Pa', ...
                    ui.Method.Value,n,aim.ui.result_text(pressure(1)),aim.ui.result_text(pressure(end)));
                ui.Details.Text = sprintf('%d points   |   %.2f s',numel(pressure),toc(started));
                ui.Views.SelectedTab = ui.Uptake.Tab;
                ui.Results.SelectedTab = ui.Values.Parent.Parent;
                ui.Export.Enable = true;
                app.Dirty = true;
                app.status('Prediction complete.',ui.green);
                app.log_message(ui.Summary.Text);
            catch err
                app.report(err);
            end
        end

        function export_data(app,filename,contents,components)
            if isempty(app.Result)
                error('AIM:NoPrediction','Predict before exporting.')
            end
            r = app.Result;
            [~,~,ext] = fileparts(filename);
            if nargin<3
                contents = 'Uptake and adsorbed fractions';
            end
            if nargin<4
                components = r.names;
            end
            take = ismember(r.names,components);
            if ~any(take)
                error('AIM:NoComponents','Select at least one component from the last prediction.')
            end
            names = r.names(take);
            if strcmpi(ext,'.blmix')
                app.write_blmix(filename,take);
            else
                data = r.pressure;
                headers = {'Pressure (Pa)'};
                if ~strcmp(contents,'Adsorbed mole fractions')
                    data = [data,r.loading(:,take)];
                    headers = [headers,strcat(names,' (mol/kg)')];
                end
                if ~strcmp(contents,'Mixture uptake')
                    data = [data,r.fractions(:,take)];
                    headers = [headers,strcat('x_',names)];
                end
                aim.io.write_table(filename,data,headers);
            end
            app.status('Mixture results saved.',app.UI.green);
        end

        function export_request(app)
            items = {'Uptake and adsorbed fractions','Mixture uptake','Adsorbed mole fractions'};
            app.SaveFigure = aim.ui.save_results(app,'MixPred',items,app.Result.names,items{1});
        end
    end

    methods (Access = private)
        function write_blmix(app,filename,take)
            [fid,msg] = fopen(filename,'w');
            if fid<0
                error('AIM:CannotExport','%s',msg)
            end
            cleanup = onCleanup(@() fclose(fid));
            r = app.Result;
            line = repmat('*',1,74);
            border = repmat('*',1,20);
            fprintf(fid,'%s\n%sMixPred MIXTURE UPTAKES%s\n%s\n\n',line,border,border,line);
            fprintf(fid,'Pressure (Pa)\t\t%s\n\n',strjoin(strcat(r.names(take),' (mol/kg)'),sprintf('\t\t')));
            fmt = ['%.17g' repmat('\t\t%.17g',1,nnz(take)) '\n'];
            fprintf(fid,fmt,[r.pressure,r.loading(:,take)]');
            fprintf(fid,'\n%s\n\n',line);
        end

        function make_controls(app)
            ui = app.UI;
            ui.Export.Text = 'Save results...';
            ui.Pinned.RowHeight = {30,23,30,45};
            ui.Method = app.input(ui.Pinned,'Mixture model','dropdown','Items',{'IAST','Extended Langmuir'});
            uilabel(ui.Pinned,'Text','Component isotherm','FontWeight','bold','FontSize',15);
            ui.Selected = uidropdown(ui.Pinned,'ValueChangedFcn',@(~,~) app.inspect());
            ui.Equation = uilabel(ui.Pinned,'Text','','FontSize',13,'HorizontalAlignment','center');
            left = ui.Inputs;
            left.RowHeight = {23,30,29,22,25,27,27,27,27,23,23,53};
            uilabel(left,'Text','Data','FontSize',15,'FontWeight','bold');
            row = aim.ui.make_grid(left,{'1x'},{'1x','1x'});
            ui.Import = uibutton(row,'Text','Add isotherms...','ButtonPushedFcn',@(~,~) app.import_files(false));
            ui.Example = uibutton(row,'Text','Try example','ButtonPushedFcn',@(~,~) app.import_files(true));
            row = aim.ui.make_grid(left,{'1x'},{'1x','1x'});
            ui.Remove = uibutton(row,'Text','Remove selected','ButtonPushedFcn',@(~,~) app.remove());
            ui.Normalize = uibutton(row,'Text','Normalize','ButtonPushedFcn',@(~,~) app.normalize());
            ui.Total = uilabel(left,'Text','','FontWeight','bold');
            uilabel(left,'Text','Pressure grid','FontSize',15,'FontWeight','bold');
            ui.Spacing = app.input(left,'Spacing','dropdown','Items',{'Linear','Log (exponents)'});
            ui.Start = app.input(left,'Start (Pa)','numeric');
            ui.End = app.input(left,'End (Pa)','numeric');
            ui.Count = app.input(left,'Points','spinner','Limits',[2 Inf],'Value',100);
            ui.Range = uilabel(left,'Text','','WordWrap','on','FontColor',ui.muted);
            uilabel(left,'Text','Plot components','FontSize',15,'FontWeight','bold');
            ui.Series = uilistbox(left,'Items',{},'Multiselect','on','Tooltip','Ctrl or Shift selects multiple components.', ...
                'ValueChangedFcn',@(~,~) app.show_series());
            controls = {ui.Method,ui.Start,ui.End,ui.Count,ui.Spacing};
            for k = 1:numel(controls)
                controls{k}.ValueChangedFcn = @(~,~) app.changed();
            end
            panel = app.tab(ui.Views,'Data',{36,'1x'});
            ui.DataTab = panel.Parent;
            uilabel(panel,'Text',['Edit names and feed mole fractions here. The preview column shows the normalized ' ...
                'fractions. Press Normalize to apply them before predicting.'],'WordWrap','on');
            ui.Components = uitable(panel,'ColumnName',{'Component','Isotherm','Feed fraction','Preview','Source'}, ...
                'ColumnEditable',[true false true false false],'ColumnWidth',{'2x','3x','2x','2x','2x'}, ...
                'CellEditCallback',@(~,event) app.edit(event),'CellSelectionCallback',@(~,event) app.select(event));
            ui.Uptake = app.plot_tab('Mixture uptake',false);
            ui.Fractions = app.plot_tab('Adsorbed mole fractions',false);
            ui.Inspect = uitable(app.tab(ui.Results,'Parameters',{'1x'}),'RowName',{}, ...
                'ColumnName',{'Component','Parameter','Value','Unit'},'ColumnWidth',{'1x','1x','1x','1x'});
            ui.Values = uitable(app.tab(ui.Results,'Results',{'1x'}));
            app.UI = ui;
        end

        function import_files(app, example)
            if example
                item = aim.examples('MixPred');
                files = item.Files;
            else
                files = app.open_files({'*.bliso','AIM isotherms'},'Add component isotherms','on');
            end
            if ~isempty(files)
                try
                    app.add_files(files);
                    if ~example
                        aim.recent_files('MixPred',files);
                    end
                catch err
                    app.report(err);
                end
            end
        end

        function edit(app, event)
            ui = app.UI;
            names = ui.Components.Data(:,1);
            y = cell2mat(ui.Components.Data(:,3));
            if any(strlength(strip(string(names)))==0) || numel(unique(lower(string(names))))<numel(names) ...
                    || any(~isfinite(y) | y<0)
                ui.Components.Data{event.Indices(1),event.Indices(2)} = event.PreviousData;
                app.status('Use unique component names and finite nonnegative fractions.',ui.red);
                return
            end
            app.refresh_components();
        end

        function select(app,event)
            if ~isempty(event.Indices) && ~isempty(app.Parameters)
                app.UI.Selected.ValueIndex = event.Indices(1,1);
                app.inspect();
                app.UI.Results.SelectedTab = app.UI.Inspect.Parent.Parent;
            end
        end

        function show_series(app)
            ui = app.UI;
            if isempty(ui.Series.Value)
                ui.Series.Value = ui.Series.Items;
            end
            visible = ismember(app.Result.names,ui.Series.Value);
            for item = {ui.Uptake,ui.Fractions}
                view = item{1};
                lines = flipud(findobj(view.Axes,'Type','line'));
                for k = 1:numel(lines)
                    lines(k).Visible = visible(k);
                end
                legend(view.Axes,lines(visible),app.Result.names(visible),'Interpreter','none','Location','best');
                app.display_plot(view);
            end
        end

        function remove(app)
            k = app.UI.Selected.ValueIndex;
            app.Parameters(:,k) = [];
            app.UI.Components.Data(k,:) = [];
            app.refresh_components();
        end

        function normalize(app)
            app.UI.Components.Data(:,3) = app.UI.Components.Data(:,4);
            app.changed();
        end

        function refresh_components(app)
            ui = app.UI;
            if isempty(app.Parameters)
                ui.Selected.Items = {'Add a component'};
            else
                ui.Selected.Items = ui.Components.Data(:,1)';
            end
            ui.Remove.Enable = ~isempty(app.Parameters);
            ui.Selected.Enable = ~isempty(app.Parameters);
            app.inspect();
            app.changed();
        end

        function inspect(app)
            ui = app.UI;
            if isempty(app.Parameters)
                ui.Equation.Interpreter = 'none';
                ui.Equation.Text = 'Import a .bliso file to see its equation.';
                ui.Pinned.RowHeight{4} = 40;
                ui.Inspect.Data = {};
            else
                k = ui.Selected.ValueIndex;
                model = ui.Components.Data{k,2};
                [names,units,~,formula,height] = aim.fit.isofit_parameters(model,'Pa','mol/kg');
                ui.Equation.Text = formula;
                ui.Equation.Interpreter = 'latex';
                ui.Pinned.RowHeight{4} = height;
                n = numel(names);
                estimates = arrayfun(@aim.ui.result_text,app.Parameters(2:n+1,k),'UniformOutput',false);
                ui.Inspect.Data = [repmat({ui.Selected.Value},n,1),names,estimates,units];
            end
            aim.ui.pin(ui.Pinned);
        end

        function inputs = mixture_inputs(app)
            ui = app.UI;
            inputs = {app.Parameters,ui.Components.Data(:,1:3),ui.Method.Value, ...
                ui.Spacing.Value,ui.Start.Value,ui.End.Value,ui.Count.Value};
        end

        function changed(app)
            ui = app.UI;
            aim.ui.result_state(ui,app.ResultInputs,app.mixture_inputs());
            ui.Run.Enable = false;
            app.Dirty = true;
            n = size(app.Parameters,2);
            ui.Details.Text = sprintf('Components in current feed   %d',n);
            y = cell2mat(ui.Components.Data(:,3));
            total = sum(y);
            ui.Total.Text = sprintf('Feed total    %.8g',total);
            ui.Normalize.Enable = total>0 && isfinite(total) && abs(total-1)>1e-10;
            if total>0 && isfinite(total)
                ui.Components.Data(:,4) = num2cell(y/total);
            elseif n>0
                ui.Components.Data(:,4) = {NaN};
            end
            logarithmic = ~strcmp(ui.Spacing.Value,'Linear');
            first = ui.Start.Value;
            last = ui.End.Value;
            if logarithmic
                set(findobj(ui.Start.Parent,'Type','uilabel'),'Text','Start log10(P/Pa)');
                set(findobj(ui.End.Parent,'Type','uilabel'),'Text','End log10(P/Pa)');
                first = 10^first;
                last = 10^last;
            else
                set(findobj(ui.Start.Parent,'Type','uilabel'),'Text','Start (Pa)');
                set(findobj(ui.End.Parent,'Type','uilabel'),'Text','End (Pa)');
            end
            ui.Range.Text = sprintf('%g to %g Pa   |   %d points',first,last,ui.Count.Value);
            if n<2
                app.status('Add at least two isotherms to predict a mixture.',ui.muted);
            elseif ~isfinite(total) || total<=0
                app.status('Enter a positive feed total.',ui.red);
            elseif abs(total-1)>1e-10
                app.status('Review the preview fractions and press Normalize.',ui.amber);
            elseif strcmp(ui.Method.Value,'Extended Langmuir') && any(app.Parameters(1,:)>2)
                app.status('Extended Langmuir requires SS-Langmuir or DS-Langmuir for every component.',ui.red);
            elseif first<=0 || last<=first || ~isfinite(last) || (~logarithmic && first<1) || ...
                    (logarithmic && last>1e10) || ~isfinite(ui.Count.Value)
                app.status('Check the endpoints. Linear starts at 1 Pa or above. Log ends at exponent 10 or below.',ui.red);
            else
                ui.Run.Enable = true;
                app.status('Ready to predict.',ui.blue);
            end
        end
    end
end
