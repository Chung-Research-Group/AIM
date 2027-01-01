function [summary,folder] = read_run_summary(id,output)
%READ_RUN_SUMMARY Resolve a saved run under this study's output directory.
    id = aim.api.CaseInput.text(id,'run_id');
    if isempty(regexp(id,'^[0-9a-f]{8}(-[0-9a-f]{4}){3}-[0-9a-f]{12}$','once'))
        error('AIM:InvalidRun','Use a run_id from this study.')
    end
    folder = aim.api.case_path(id,output);
    summary = jsondecode(fileread(aim.api.case_path('summary.json',folder)));
    if ~isscalar(summary) || ~all(isfield(summary,{'schema_version','module','run_id','status'})) || ...
            ~strcmp(summary.run_id,id) || ~isequal(summary.schema_version,1)
        error('AIM:InvalidRun','Check the version and ID of the saved run.')
    end
end
