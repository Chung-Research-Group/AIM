function review = validate_case(request)
%VALIDATE_CASE Check an AIM case file or structure without solving or writing.
%   review = aim.validate_case(fullfile('examples','api','isofit-example.json'))
%   Review the resolved settings and any issues before running the case.
%   See also aim.run_case.
    review = aim.api.prepare_case(request);
end
