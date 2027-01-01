function [result, fits] = run_case(request, review_id, stop_requested)
%RUN_CASE Run a saved AIM case or an equivalent MATLAB structure.
%   result = aim.run_case(request) validates the case and writes a new run.
%   result = aim.run_case(request,review.review_id) also checks that the
%   case and observations still match a previous aim.validate_case review.
%   [result,fits] returns numerical results in a cell array, in request order.
%   MixPred returns one prediction. BreakLab returns the latest segment and
%   saves the combined outlet history in the run directory.
%   Workflow results link to the separate runs for each step.
%   For BreakLab, pass a stop predicate as the third argument. It receives
%   elapsed simulation seconds. A manual stop can produce a restart file.
%   See also aim.validate_case.
    % An omitted review ID and an explicitly empty ID have different meanings.
    args = {request};
    if nargin>1
        args{2} = review_id;
    end
    if nargin>2
        args{3} = stop_requested;
    end
    if nargout>1
        [result,fits] = aim.api.run_request(args{:});
    else
        result = aim.api.run_request(args{:});
    end
end
