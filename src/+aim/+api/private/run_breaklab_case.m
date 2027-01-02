function [result,solution] = run_breaklab_case(result,settings,job,stop,logfile)
%RUN_BREAKLAB_CASE Report the achieved time and retain only a small restart state.
    if isempty(stop)
        stop = struct('CancelRequested',false);
    end
    s = settings.config;
    fprintf(logfile,'%s, %s, %g s requested\n',settings.data.operation,settings.method,s.NumPar(2));
    [solution,completed,checkpoint] = aim.breaklab.simulate_breakthrough(s,stop,job.restart);
    [outlet,headers] = outlet_samples(solution,s.CompNames);
    if ~isempty(job.restart)
        result.resume = settings.resume;
        % The first point in a resumed segment repeats the last accepted step.
        outlet = [job.previous_outlet;outlet(2:end,:)];
    end
    if any(~isfinite(outlet),'all') || ~isreal(outlet) || any(diff(outlet(:,1))<=0)
        error('AIM:InvalidSimulation','Check the outlet data and sample times.')
    end
    info.requested_s = s.NumPar(2);
    info.achieved_s = solution.t(end);
    info.segment_start_s = solution.t(1);
    info.samples = size(outlet,1);
    info.can_resume = false;
    result.status = 'partial';
    if completed && abs(info.achieved_s-info.requested_s)<=16*eps(info.requested_s)
        result.status = 'completed';
        info.termination = 'completed';
    elseif ~isempty(checkpoint)
        info.termination = 'manual_stop';
    else
        info.termination = 'solver_stopped';
        result.warnings{end+1} = 'The solver stopped early. The available outlet samples are partial.';
    end
    fprintf(logfile,'%s at %.17g s, %d samples\n',info.termination,info.achieved_s,info.samples);
    result.files.outlet = 'outlet.csv';
    folder = result.run_directory;
    csv = fullfile(folder,result.files.outlet);
    aim.io.write_table(csv,outlet,headers)
    if strcmp(info.termination,'manual_stop')
        result.files.checkpoint = 'checkpoint.bin';
        path = fullfile(folder,result.files.checkpoint);
        save_checkpoint(path,checkpoint)
        info.checkpoint_sha256 = aim.api.case_file_checksum(path);
        info.outlet_sha256 = aim.api.case_file_checksum(csv);
        info.can_resume = true;
    end
    result.simulation = info;
    if ismember('profiles',settings.outputs)
        % Profiles stay with their segment. A resume never reloads full history.
        result.files.profiles = 'profiles.mat';
        save(fullfile(folder,result.files.profiles),'solution','-v7.3')
    end
end

function [values,headers] = outlet_samples(solution,names)
    n = numel(names);
    order = [5,1:n-1];  % The solver stores the carrier last.
    y = zeros(numel(solution.t),n);
    q = zeros(numel(solution.t),n-1);
    for k = 1:n
        y(:,k) = solution.(sprintf('C%d',order(k)))(:,end);
        if k<n
            q(:,k) = solution.(sprintf('x%dC%d',k,k))(:,end);
        end
    end
    values = [solution.t y q solution.P(:,end) solution.T(:,end) solution.Tw(:,end)];
    headers = [{'time_s'},strcat('y_',names),strcat('q_',names(2:end),' (mol/kg)'), ...
        {'pressure_Pa','gas_K','wall_K'}];
end

function save_checkpoint(path,checkpoint)
    [fid,message] = fopen(path,'wb','ieee-le');
    if fid < 0
        error('AIM:CannotExport','Cannot write a checkpoint. %s',message)
    end
    cleanup = onCleanup(@() fclose(fid));
    values = [checkpoint.time;checkpoint.state;checkpoint.pressure_guess(:)];
    if any(~isfinite(values)) || fwrite(fid,values,'double')~=numel(values)
        error('AIM:CannotExport','Cannot save the complete restart state.')
    end
end
