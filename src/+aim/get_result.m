function result = get_result(run_id,study_folder)
%GET_RESULT Read a saved AIM summary and locate its files without solving.
%   result = aim.get_result(run_id) looks in aim-runs under the current folder.
%   result = aim.get_result(run_id,study_folder) uses a specified study.
    if nargin<2
        study_folder = pwd;
    end
    study_folder = aim.api.CaseInput.text(study_folder,'study_folder');
    root = aim.api.case_path(study_folder);
    output = aim.api.case_path('aim-runs',root);
    [result,folder] = aim.api.read_run_summary(run_id,output);
    result.run_directory = folder;
    if isfield(result,'models') && iscell(result.models)
        result.models = [result.models{:}];
    end
end
