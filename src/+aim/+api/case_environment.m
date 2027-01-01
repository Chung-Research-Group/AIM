function [info,support] = case_environment(settings)
%CASE_ENVIRONMENT Check solver availability without starting a calculation.
    info.matlab = version;
    fitting = isfield(settings,'solver');
    multi = fitting && settings.solver.multistart;
    if fitting || nargout>1
        info.optimization = toolbox_version('optim','lsqnonlin','Optimization_Toolbox', ...
            'Optimization Toolbox',fitting);
    end
    if multi || nargout>1
        info.global_optimization = toolbox_version('globaloptim','MultiStart','GADS_Toolbox', ...
            'Global Optimization Toolbox',multi);
    end
    if nargout>1
        support.fitting = ~isempty(info.optimization);
        support.multistart = support.fitting && ~isempty(info.global_optimization);
    end
    info.aim_revision = 'unknown';
    info.local_changes = [];
    folders = aim.paths();
    if isfolder(fullfile(folders.root,'.git')) || isfile(fullfile(folders.root,'.git'))
        try
            repo = gitrepo(folders.root);
            info.aim_revision = char(repo.LastCommit.ID);
            info.local_changes = ~isempty(repo.ModifiedFiles) || ~isempty(repo.UntrackedFiles);
        catch
            % A source distribution or read-only checkout can lack Git metadata.
        end
    end
end

function value = toolbox_version(id,solver,feature,name,required)
    installed = ver(id);
    if isempty(installed) || isempty(which(solver)) || ~license('test',feature)
        if required
            error('AIM:MissingToolbox','The selected solver requires %s.',name)
        end
        value = '';
        return
    end
    value = installed.Version;
end
