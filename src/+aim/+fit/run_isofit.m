function fit = run_isofit(model, data, models, options, weighting, algorithm, p0, multi)
%RUN_ISOFIT Pack the settings used by both the workspace and saved cases.
    guess = zeros(6, numel(models));
    lb = guess;
    ub = guess;
    for i = 1:numel(models)
        n = size(options{i}, 1);
        guess(1:n,i) = options{i}(:,1);
        lb(1:n,i) = options{i}(:,2);
        ub(1:n,i) = options{i}(:,3);
    end
    fit = Isotherm_fitting(model, data(:,1), data(:,2), guess, lb, ub, ...
        weighting, 'false', algorithm, models, p0, multi);
end
