function [result,fits] = run_request(request,review_id,stop_requested)
%RUN_REQUEST Recheck the inputs and any supplied review before execution.
    [review,job] = aim.api.prepare_case(request);
    if nargin<3
        stop_requested = [];
    end
    if review.valid && nargin>1
        can_stop = strcmp(review.resolved.module,'BreakLab') || ...
            (strcmp(review.resolved.module,'Workflow') && isfield(review.resolved,'breakthrough'));
        valid_id = (ischar(review_id) && isrow(review_id)) || isStringScalar(review_id);
        if ~valid_id || ~strcmp(review_id,review.review_id)
            review.valid = false;
            review.issues = struct('field','review_id','code','AIM:StaleReview', ...
                'message','The case, data or settings changed. Review the case again before running.');
        elseif nargin==3 && (~isa(stop_requested,'function_handle') || ~can_stop)
            review.valid = false;
            review.issues = struct('field','stop_requested','code','AIM:InvalidStop', ...
                'message','A stop callback is supported only for a BreakLab run.');
        end
    end
    [result,fits] = execute_case(review,job,stop_requested,nargout>1);
end
