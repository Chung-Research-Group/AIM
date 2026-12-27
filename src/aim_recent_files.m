function entries = aim_recent_files(module, files)
%AIM_RECENT_FILES Keep up to eight input selections in this MATLAB session.
%   Keep a multi-file selection together, in the order chosen by the user.
    key = 'AIMRecentFiles';
    entries = getappdata(groot,key);
    if isempty(entries)
        entries = struct('Module',{},'Files',{},'Label',{});
    end
    if nargin == 0
        return
    end

    if strcmp(module,'clear')
        entries = entries([]);
    else
        files = reshape(cellstr(files),1,[]);
        [~,name,ext] = fileparts(files{1});
        label = module;
        if numel(files)>1
            label = sprintf('%s (%d files)',module,numel(files));
        end
        label = [label '  |  ' name ext];
        entry = struct('Module',module,'Files',{files},'Label',label);
        entries(arrayfun(@(item) isequal(item,entry),entries)) = [];
        entries = [entry, entries(1:min(7,end))];
    end
    setappdata(groot,key,entries);

    % The launcher may have been closed while the module was in use.
    launcher = findall(groot,'Type','figure','Tag','AIM.Launcher');
    if ~isempty(launcher)
        refresh = getappdata(launcher(1),'RefreshRecentFiles');
        refresh();
    end
end
