function [resume,restart,outlet] = read_breaklab_restart(id,output,settings)
%READ_BREAKLAB_RESTART Only accept a stopped run and its matching numeric state.
    [summary,folder] = aim.api.read_run_summary(id,output);
    if ~strcmp(summary.module,'BreakLab') || ~strcmp(summary.status,'partial') || ...
            ~summary.simulation.can_resume || ~strcmp(summary.simulation.termination,'manual_stop')
        error('AIM:InvalidRestart','Only manually stopped simulations can resume.')
    end
    if ~strcmp(summary.data.input_id,settings.data.input_id)
        error('AIM:ResumeInputsChanged','Restore the original configuration, duration and MATLAB version.')
    end
    state_file = aim.api.case_path('checkpoint.bin',folder);
    csv = aim.api.case_path('outlet.csv',folder);
    resume.run_id = id;
    resume.checkpoint_sha256 = aim.api.case_file_checksum(state_file);
    resume.outlet_sha256 = aim.api.case_file_checksum(csv);
    if ~strcmp(resume.checkpoint_sha256,summary.simulation.checkpoint_sha256) || ...
            ~strcmp(resume.outlet_sha256,summary.simulation.outlet_sha256)
        error('AIM:InvalidRestart','The checkpoint or outlet history has changed.')
    end
    % Read plain doubles with fixed dimensions. Never load a user-supplied object.
    s = settings.config;
    width = s.NumPar(1)+2;
    states = width*(10+2*s.CalcMode);
    guesses = width*(s.CompNum-1)*s.MixtureMode;
    [fid,message] = fopen(state_file,'rb','ieee-le');
    if fid < 0
        error('AIM:InvalidRestart','Cannot read the checkpoint. %s',message)
    end
    cleanup = onCleanup(@() fclose(fid));
    values = fread(fid,states+guesses+2,'*double');
    if numel(values)~=states+guesses+1 || any(~isfinite(values))
        error('AIM:InvalidRestart','Check the number and values of the saved solver variables.')
    end
    restart.inputs = s;
    restart.time = values(1);
    restart.state = values(2:states+1);
    restart.pressure_guess = [];
    if s.MixtureMode
        restart.pressure_guess = reshape(values(states+2:end),width,s.CompNum-1);
    end
    params = ProcessInputParameters(s);
    resume.time_s = restart.time*params(2)/params(7);
    outlet = readmatrix(csv,'NumHeaderLines',1);
    if size(outlet,2)~=2*s.CompNum+3 || size(outlet,1)<2 || any(~isfinite(outlet),'all') || ...
            outlet(1,1)~=0 || any(diff(outlet(:,1))<=0) || resume.time_s>=s.NumPar(2) || ...
            abs(resume.time_s-outlet(end,1))>16*eps(resume.time_s)
        error('AIM:InvalidRestart','The checkpoint and outlet times are inconsistent.')
    end
end
