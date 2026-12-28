classdef AIMModulePreview < matlab.apps.AppBase
    %AIMMODULEPREVIEW Shared window, file dialogs, plots and result controls.
    properties (SetAccess = protected)
        UIFigure
        UI
        Result = []
        ResultInputs = []
        Running = false
        SaveFigure = []
        WorkDir
    end

    properties (Access = protected)
        Dirty = false
    end

    methods
        function app = AIMModulePreview(module, action)
            app.UIFigure = uifigure('Visible','off','Position',[100 100 1146 753]);
            ui = aim.ui.workspace(app.UIFigure, module, action);
            ui.Views = uitabgroup(ui.Main);
            bottom = aim.ui.make_grid(ui.Main, {24,'1x'});
            bottom.Padding = [8 6 8 6];
            ui.Summary = uilabel(bottom,'Text','Results','FontWeight','bold','FontSize',14);
            ui.Results = uitabgroup(bottom);
            ui.MessageTab = uitab(ui.Results,'Title','Messages');
            ui.Messages = uitextarea(aim.ui.make_grid(ui.MessageTab,{'1x'}),'Editable','off');
            ui.Workspace.ButtonPushedFcn = @(~,~) app.choose_workspace();
            ui.Reset.ButtonPushedFcn = @(~,~) app.reset_request();
            ui.Run.ButtonPushedFcn = @(~,~) app.run();
            ui.Export.ButtonPushedFcn = @(~,~) app.export_request();
            app.UIFigure.CloseRequestFcn = @(~,~) app.close_request();
            app.UI = ui;
            app.set_workspace(pwd);
        end

        function delete(app)
            if isgraphics(app.SaveFigure)
                delete(app.SaveFigure);
            end
            delete(app.UIFigure);
        end

        function set_workspace(app, path)
            app.WorkDir = path;
            app.UI.Folder.Text = path;
            app.UI.Folder.Tooltip = path;
            app.UI.Workspace.Tooltip = path;
        end
    end

    methods (Access = protected)
        function show(app, visible)
            aim.ui.finish_layout(app.UIFigure, app.UI);
            movegui(app.UIFigure,'center');
            registerApp(app, app.UIFigure);
            app.UIFigure.UserData = app;
            app.UIFigure.Visible = visible;
        end

        function panel = tab(~, group, title, heights)
            tab = uitab(group,'Title',title);
            panel = aim.ui.make_grid(tab,heights);
            panel.Padding = [6 4 6 4];
        end

        function field = input(~, parent, label, type, varargin)
            row = aim.ui.make_grid(parent,{'1x'},{119,'1x'});
            uilabel(row,'Text',label);
            switch type
                case 'dropdown'
                    field = uidropdown(row,varargin{:});
                case 'spinner'
                    field = uispinner(row,'RoundFractionalValues','on',varargin{:});
                otherwise
                    field = uieditfield(row,type,varargin{:});
            end
        end

        function view = plot_tab(app, title, band)
            panel = app.tab(app.UI.Views, title, {'1x',28});
            view.Tab = panel.Parent;
            view.Axes = uiaxes(panel);
            row = aim.ui.make_grid(panel,{'1x'},{62,62,'1x',79,108});
            view.X = uicheckbox(row,'Text','Log X');
            view.Y = uicheckbox(row,'Text','Log Y');
            view.Band = uicheckbox(row,'Text','95% Confidence Band','Visible',band, ...
                'Value',true,'Enable','off','Tooltip','Pointwise limits for the fitted mean.');
            view.Legend = uicheckbox(row,'Text','Legend','Value',true);
            view.Export = uibutton(row,'Text','Export plot...','Enable','off');
            view.Export.ButtonPushedFcn = @(~,~) app.save_plot(view.Axes);
            controls = {view.X,view.Y,view.Legend,view.Band};
            for k = 1:numel(controls)
                controls{k}.ValueChangedFcn = @(~,~) app.display_plot(view);
            end
        end

        function display_plot(app, view)
            ax = view.Axes;
            ax.FontName = app.UI.font;
            ax.FontSize = 13;
            ax.FontWeight = 'normal';
            set([ax.XLabel,ax.YLabel,ax.Title],'FontName',app.UI.font,'FontSize',14);
            set(findobj(ax,'Type','scatter'),'SizeData',30);
            scales = {'linear','log'};
            ax.XScale = scales{1+view.X.Value};
            ax.YScale = scales{1+view.Y.Value};
            patches = findobj(ax,'Type','patch');
            view.Band.Enable = ~isempty(patches);
            for k = 1:numel(patches)
                patches(k).Visible = view.Band.Value;
                if contains(patches(k).DisplayName,'Confidence Band')
                    patches(k).Annotation.LegendInformation.IconDisplayStyle = char(patches(k).Visible);
                end
            end
            if ~isempty(ax.Legend)
                ax.Legend.FontName = app.UI.font;
                ax.Legend.FontSize = 11;
                ax.Legend.Visible = view.Legend.Value;
            end
            view.Export.Enable = ~isempty(ax.Children);
        end

        function clear_plot(~, view)
            cla(view.Axes,'reset');
            legend(view.Axes,'off');
            view.Export.Enable = 'off';
            view.Band.Enable = 'off';
        end

        function clear_result(app)
            app.Result = [];
            app.ResultInputs = [];
            aim.ui.result_state(app.UI);
            app.UI.Export.Enable = 'off';
            app.UI.Summary.Text = 'Results';
        end

        function status(app, text, color)
            app.UI.Status.Text = text;
            app.UI.Status.Tooltip = text;
            app.UI.Status.FontColor = color;
        end

        function log_message(app, message)
            app.UI.Messages.Value = [app.UI.Messages.Value(:); {char(message)}];
            scroll(app.UI.Messages,'bottom');
        end

        function report(app, err)
            app.status(err.message, app.UI.red);
            app.log_message(err.message);
            app.UI.Results.SelectedTab = app.UI.MessageTab;
        end

        function [cleanup,dialog] = progress(app, message)
            app.Running = true;
            app.UI.Run.Enable = 'off';
            app.status(message,app.UI.blue);
            dialog = struct('CancelRequested',false);
            if app.UIFigure.Visible
                dialog = uiprogressdlg(app.UIFigure,'Title',app.UI.Run.Text, ...
                    'Message',message,'Indeterminate','on','Cancelable',nargout>1,'CancelText','Stop');
            end
            cleanup = onCleanup(@() app.finish_progress(dialog));
        end

        function finish_progress(app,dialog)
            if ~isstruct(dialog) && isvalid(dialog)
                close(dialog);
            end
            if isvalid(app)
                app.Running = false;
                app.UI.Run.Enable = 'on';
            end
        end

        function files = open_files(app, filter, caption, multi)
            cleanup = aim.ui.file_dialog(app.UIFigure); %#ok<NASGU>
            [file,folder] = uigetfile(filter,caption,app.WorkDir,'MultiSelect',multi);
            clear cleanup
            files = {};
            if ~isequal(file,0)
                files = fullfile(folder,cellstr(file));
            end
        end

        function path = save_path(app, filter, name)
            cleanup = aim.ui.file_dialog(app.UIFigure); %#ok<NASGU>
            [file,folder] = uiputfile(filter,'Export',fullfile(app.WorkDir,name));
            clear cleanup
            path = '';
            if ~isequal(file,0)
                path = fullfile(folder,file);
            end
        end

        function save_plot(app, ax)
            path = app.save_path({'*.png','PNG';'*.pdf','PDF';'*.jpg','JPEG'},'plot.png');
            if isempty(path)
                return
            end
            try
                exportgraphics(ax,path);
                app.status('Plot exported.',app.UI.green);
            catch err
                app.report(err);
            end
        end

        function discard = confirm(app,replaceInputs)
            if nargin<2
                replaceInputs = false;
            end
            discard = true;
            if app.Dirty || (~replaceInputs && ~isempty(app.Result))
                if replaceInputs
                    title = 'Replace inputs?';
                    message = 'This replaces the current inputs. Results from your last run stay available.';
                    action = 'Replace';
                else
                    title = 'Discard current work?';
                    message = 'This clears the current inputs and results. Unsaved changes will be lost.';
                    action = 'Discard';
                end
                answer = uiconfirm(app.UIFigure,message,title,'Options',{action,'Cancel'}, ...
                    'DefaultOption',2,'CancelOption',2);
                discard = strcmp(answer,action);
            end
        end

        function close_request(app)
            if app.confirm()
                delete(app);
            end
        end

        function reset_request(app)
            if app.confirm()
                app.reset();
            end
        end

        function choose_workspace(app)
            cleanup = aim.ui.file_dialog(app.UIFigure); %#ok<NASGU>
            folder = uigetdir(app.WorkDir,'Choose the folder for imports and exports');
            clear cleanup
            if ~isequal(folder,0)
                app.set_workspace(folder);
            end
        end

    end
end
