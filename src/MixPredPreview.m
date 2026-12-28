classdef MixPredPreview < AIMModulePreview
    %MIXPREDPREVIEW Enter or import pure-component isotherms for mixture prediction.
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
            ui.Components.Data = cell(0,4);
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
            ui.Messages.Value = {'Add components manually, import .bliso files or try the CH4 and CO2 example.'};
            app.refresh_components(1);
            app.Dirty = false;
        end

        function add_files(app, files, replace)
            % Read the complete selection before changing the current mixture.
            files = cellstr(files);
            data = app.UI.Components.Data;
            params = app.Parameters;
            if nargin>2 && replace
                data = cell(0,4);
                params = zeros(9,0);
            end
            count = size(data,1);
            params = [params, zeros(9,numel(files))];
            data = [data; cell(numel(files),4)];
            for k = 1:numel(files)
                p = aim.io.read_bliso(files{k});
                [~,name,ext] = fileparts(files{k});
                if any(strcmpi(name,data(1:count+k-1,1)))
                    error('AIM:DuplicateComponent','Rename the existing %s component before adding it again.',name)
                end
                p(8:9) = 0;
                p(isnan(p)) = 0;
                params(:,count+k) = p;
                data(count+k,:) = {name,[name ext],1,1};
            end
            if count==0
                data(:,3) = {1/size(data,1)};
            end
            app.UI.Components.Data = data;
            app.Parameters = params;
            app.UI.Views.SelectedTab = app.UI.DataTab;
            app.refresh_components(count+1);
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
            ui.Pinned.RowHeight = {30};
            ui.Method = app.input(ui.Pinned,'Mixture model','dropdown','Items',{'IAST','Extended Langmuir'});
            aim.ui.pin(ui.Pinned);
            left = ui.Inputs;
            left.RowHeight = {29,30,29,25,27,27,27,27,23,23,100};
            row = aim.ui.make_grid(left,{'1x'},{'1x','1x'});
            uilabel(row,'Text','Data','FontSize',15,'FontWeight','bold');
            ui.Example = uibutton(row,'Text','Try example','ButtonPushedFcn',@(~,~) app.import_files(true));
            row = aim.ui.make_grid(left,{'1x'},{'1x','1x'});
            ui.Add = uibutton(row,'Text','Add component','ButtonPushedFcn',@(~,~) app.add_component());
            ui.Remove = uibutton(row,'Text','Remove selected','ButtonPushedFcn',@(~,~) app.remove());
            row = aim.ui.make_grid(left,{'1x'},{'1x','1x'});
            ui.Total = uilabel(row,'Text','','FontWeight','bold');
            ui.Normalize = uibutton(row,'Text','Normalize','ButtonPushedFcn',@(~,~) app.normalize());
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

            ui.Main.RowHeight = {'2x','1x'};
            panel = app.tab(ui.Views,'Data',{18,'1x',18,30,60,'1x'});
            panel.Padding = [6 2 6 2];
            panel.RowSpacing = 3;
            ui.DataTab = panel.Parent;
            uilabel(panel,'Text','Feed composition','FontSize',14,'FontWeight','bold');
            ui.Components = uitable(panel,'RowName',{},'ColumnName',{'Component name','Source','Feed fraction','Preview'}, ...
                'ColumnEditable',[true false true false],'ColumnWidth',{'5x','6x','4x','4x'}, ...
                'ColumnFormat',{'char','char','numeric','shortG'}, ...
                'Tooltip','Edit component names and feed fractions here. Select a row to edit its isotherm below.', ...
                'CellEditCallback',@(~,event) app.edit(event),'CellSelectionCallback',@(~,event) app.select(event));

            uilabel(panel,'Text','Isotherm specification','FontSize',14,'FontWeight','bold');
            row = aim.ui.make_grid(panel,{'1x'},{'1x','2x',123});
            ui.Selected = uidropdown(row,'Tooltip','Select a component from the feed.', ...
                'ValueChangedFcn',@(~,~) app.inspect());
            ui.Model = uidropdown(row,'Items',aim.isotherm_models(), ...
                'Tooltip','Changing the model clears the parameters for this component.', ...
                'ValueChangedFcn',@(model,~) app.set_model(ui.Selected.ValueIndex,model.ValueIndex));
            ui.Import = uibutton(row,'Text','Import .bliso...','Tooltip','Add one or more components from .bliso files.', ...
                'ButtonPushedFcn',@(~,~) app.import_files(false));
            ui.Equation = uilabel(panel,'Text','','FontSize',13,'HorizontalAlignment','center');
            ui.Inspect = uitable(panel,'RowName',{},'ColumnName',{'Parameter','Value','Unit','Meaning'}, ...
                'ColumnWidth',{'1x','1x','1x','2x'},'ColumnEditable',[false true false false], ...
                'ColumnFormat',{'char','longG','char','char'},'CellEditCallback',@(~,event) app.edit_parameter(event));

            ui.Uptake = app.plot_tab('Mixture uptake',false);
            ui.Fractions = app.plot_tab('Adsorbed mole fractions',false);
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

        function add_component(app)
            ui = app.UI;
            k = size(app.Parameters,2)+1;
            number = k;
            name = sprintf('Gas %d',number);
            while any(strcmpi(name,ui.Components.Data(:,1)))
                number = number+1;
                name = sprintf('Gas %d',number);
            end
            ui.Components.Data(k,:) = {name,'Manual',1,1};
            ui.Views.SelectedTab = ui.DataTab;
            app.set_model(k,1);
        end

        function set_model(app,k,index)
            if k<=size(app.Parameters,2) && app.Parameters(1,k)==index
                return
            end
            info = iso_params_parsing(app.UI.Model.Items{index},[]);
            % Leave required values blank. Both solvers need zeros in unused rows.
            app.Parameters(:,k) = zeros(9,1);
            app.Parameters(1,k) = index;
            app.Parameters(2:info.num_params+1,k) = NaN;
            app.mark_edited(k);
            app.refresh_components(k);
        end

        function edit_parameter(app,event)
            ui = app.UI;
            k = ui.Selected.ValueIndex;
            value = event.NewData;
            if ~isempty(event.Error) || ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ~isfinite(value)
                app.inspect();
                app.status('Enter a finite real number for the isotherm parameter.',ui.red);
                return
            end
            row = event.Indices(1)+1;
            if app.Parameters(row,k)~=value
                app.Parameters(row,k) = value;
                app.mark_edited(k);
                app.changed();
            end
        end

        function mark_edited(app,k)
            source = app.UI.Components.Data{k,2};
            if endsWith(source,'.bliso','IgnoreCase',true)
                app.UI.Components.Data{k,2} = [source ' (edited)'];
            end
        end

        function edit(app, event)
            ui = app.UI;
            k = event.Indices(1);
            column = event.Indices(2);
            value = ui.Components.Data{k,column};
            if column==1
                name = strtrim(char(value));
                ui.Components.Data{k,1} = name;
                valid = ~isempty(name) && nnz(strcmpi(name,ui.Components.Data(:,1)))==1;
            else
                valid = isnumeric(value) && isscalar(value) && isreal(value) && isfinite(value) && value>=0;
            end
            if ~valid
                ui.Components.Data{k,column} = event.PreviousData;
                app.status('Use unique component names and finite nonnegative fractions.',ui.red);
                return
            end
            app.refresh_components(k);
        end

        function select(app,event)
            if ~isempty(event.Indices) && ~isempty(app.Parameters)
                app.UI.Selected.ValueIndex = event.Indices(1,1);
                app.inspect();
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
            app.UI.Views.SelectedTab = app.UI.DataTab;
            app.refresh_components(k);
        end

        function normalize(app)
            app.UI.Components.Data(:,3) = app.UI.Components.Data(:,4);
            app.changed();
        end

        function refresh_components(app,k)
            ui = app.UI;
            if isempty(app.Parameters)
                ui.Selected.Items = {'Add a component'};
            else
                ui.Selected.Items = ui.Components.Data(:,1)';
                ui.Selected.ValueIndex = min(k,size(app.Parameters,2));
            end
            ui.Remove.Enable = ~isempty(app.Parameters);
            ui.Selected.Enable = ~isempty(app.Parameters);
            ui.Model.Enable = ~isempty(app.Parameters);
            app.inspect();
            app.changed();
        end

        function inspect(app)
            ui = app.UI;
            if isempty(app.Parameters)
                ui.Equation.Interpreter = 'none';
                ui.Equation.Text = 'Add or import a component.';
                ui.Model.ValueIndex = 1;
                ui.Inspect.Data = cell(0,4);
            else
                k = ui.Selected.ValueIndex;
                if isempty(ui.Components.Selection) || ui.Components.Selection(1,1)~=k
                    ui.Components.Selection = [k 1];
                    scroll(ui.Components,'row',k);
                end
                ui.Model.ValueIndex = app.Parameters(1,k);
                [names,units,meaning,formula] = aim.fit.isofit_parameters(ui.Model.Value,'Pa','mol/kg');
                ui.Equation.Text = formula;
                ui.Equation.Interpreter = 'latex';
                n = numel(names);
                values = app.Parameters(2:n+1,k);
                cells = num2cell(values);
                cells(isnan(values)) = {[]};
                ui.Inspect.Data = [names,cells,units,meaning];
            end
        end

        function inputs = mixture_inputs(app)
            ui = app.UI;
            inputs = {app.Parameters,ui.Components.Data(:,[1 3]),ui.Method.Value, ...
                ui.Spacing.Value,ui.Start.Value,ui.End.Value,ui.Count.Value};
        end

        function issue = parameter_issue(app)
            issue = '';
            data = app.UI.Components.Data;
            models = app.UI.Model.Items;
            for k = 1:size(data,1)
                info = iso_params_parsing(models{app.Parameters(1,k)},[]);
                for j = 1:info.num_params
                    name = info.name_params{j};
                    value = app.Parameters(j+1,k);
                    if ~isreal(value) || ~isfinite(value)
                        requirement = 'a finite value';
                    elseif value<=0 && (startsWith(name,'n') || strcmp(name,'q_sat') || strcmp(name,'b'))
                        requirement = 'a positive value';
                    elseif value<0 && ~strcmp(name,'theta')
                        requirement = 'a nonnegative value';
                    else
                        continue
                    end
                    issue = sprintf('In Data, enter %s for %s (%s).',requirement,name,data{k,1});
                    return
                end
            end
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
            issue = app.parameter_issue();
            if ~isempty(issue)
                app.status(issue,ui.red);
            elseif n<2
                app.status('Add at least two components to predict a mixture.',ui.muted);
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
