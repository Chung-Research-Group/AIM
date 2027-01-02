function isotherm_struc = Isotherm_fitting(isotherm_model, pressure_data, loading_data, guess_matrix, ...
                                           lb_matrix, ub_matrix, weight_assigment, plot_res,...
                                           algorithm_id, iso_models_available, P_saturation, use_multi)
%ISOTHERM_FITTING Fit a single isotherm or compare candidates in Auto mode.
%   Set P_saturation to the saturation pressure in the data units or pass 1
%   for P/P0 data. Auto skips models requiring an unavailable pressure scale.
    %% Function Variables
    pressure_data = pressure_data(:);
    loading_data = loading_data(:);
    N = numel(pressure_data);
    if N == 0 || N ~= numel(loading_data) || any(~isfinite(pressure_data) | ~isfinite(loading_data))
        error('AIM:InvalidIsothermData', 'Provide matching, finite pressure and loading values.')
    end

    if ~isreal(pressure_data) || any(pressure_data < 0)
        error('AIM:InvalidPressure','Pressure must be real and nonnegative.')
    end

    % A missing scale must not turn absolute pressures into relative pressures.
    if nargin < 11
        P_saturation = [];
    end
    pressure_issue = aim.fit.check_isofit_pressure(pressure_data, P_saturation);
    if nargin < 12
        use_multi = 0;
    end

    % Weights assignments correponding to the data points
    switch(weight_assigment)
        case 'Uniform'
            weight_vector = ones(size(pressure_data));
        case 'Biased'
            % Higher weight values for smaller loadings
            weight_vector = ones(size(pressure_data)) .* mean(loading_data) ./ loading_data;
            if any(~isfinite(weight_vector) | weight_vector == 0)
                error('AIM:InvalidWeights', ...
                    'Biased weighting requires nonzero loadings and a nonzero mean. Check the data or use Uniform weighting.')
            end
        otherwise
            error("Please use the valid weight assignment method...")
    end
    
    if strcmpi(isotherm_model, 'auto')
        isotherm_fitting_mode = 1;
        iso_model_array = iso_models_available;
    else
        isotherm_fitting_mode = 0;
        if isempty(isotherm_model)
            isotherm_model = 'SS-Langmuir';
        end
        iso_model_array = {isotherm_model};
    end

    % Checking if all fitting algorithms are to be used
    [algorithms_available, num_trials] = aim.fit.isofit_algorithms();
    if strcmpi(algorithm_id, 'auto')
        fitting_algorithm_array = algorithms_available;
    else
        fitting_algorithm_array = algorithms_available(str2double(algorithm_id));
    end

    % Initialize and problem and multistart object structures if multistart is used
    if use_multi
        multi_problem = createOptimProblem('lsqnonlin');
        multistart_object = MultiStart("UseParallel", false, "Display","final",...
                                   "FunctionTolerance",1e-10, "MaxTime", Inf,...
                                   "StartPointsToRun", "all", "XTolerance", 1e-10);
    end
    %% Isotherm Fitting
    % Keep the residual sum of squares with the selected fit.
    RMSE_diff_iso = NaN(1, numel(iso_model_array));
    r2_diff_iso = NaN(1, numel(iso_model_array));
    exitflag_diff_iso = NaN(1, numel(iso_model_array));
    skipped = false(1, numel(iso_model_array));
    best_fit = [];
    % Keep each algorithm's own stopping reason, including unsuccessful trials.
    trials = cell(numel(fitting_algorithm_array),numel(iso_model_array));

    for i = 1:numel(iso_model_array)
        current_model = char(iso_model_array(i));
        isotherm_opt = isotherm_fit_opt(current_model, loading_data);
        if isotherm_opt.p_sat && ~isempty(pressure_issue)
            % Keep the original column indices for guesses and model comparison.
            skipped(i) = true;
            continue
        end
        idx = find(strcmpi(iso_models_available, current_model));
        num_params = isotherm_opt.num_params;
        isotherm_opt.guess = guess_matrix(1:num_params, idx)';
        isotherm_opt.lb = lb_matrix(1:num_params, idx)';
        isotherm_opt.ub = ub_matrix(1:num_params, idx)';

        current_fit = fit_isotherm_diff_algo(isotherm_opt,i);
        RMSE_diff_iso(i) = current_fit.RMSE;
        r2_diff_iso(i) = current_fit.r2;
        exitflag_diff_iso(i) = current_fit.exitflag;

        % Prefer a model with residual degrees of freedom in automatic mode.
        if isempty(best_fit) || (current_fit.exitflag > 0 && ...
                (best_fit.exitflag < 0 || isnan(best_fit.RMSE) || current_fit.RMSE < best_fit.RMSE))
            best_fit = current_fit;
            best_opt = isotherm_opt;
        end
    end

    if isempty(best_fit)
        error('AIM:InvalidSaturationPressure', ...
            '%s. Supply a positive saturation pressure in the data units, or pass 1 for P/P0 data.', ...
            pressure_issue)
    end
    trials = [trials{:}];
    if best_fit.exitflag < 0
        failure = MException('AIM:IsoFitFailed','No algorithm converged. Check the model and initial guesses.');
        for t = trials
            failure = addCause(failure,MException(t.code,'%s (%s)\n%s',t.model,t.algorithm,t.message));
        end
        throw(failure)
    end

    %% Confidence bands at the measured pressures
    pressure_fit = pressure_data;
    if best_opt.p_sat
        pressure_fit = pressure_data ./ P_saturation;
    end

    params = best_fit.params;
    loading_pred = best_opt.fun(params, pressure_fit);

    % Differentiate the weighted residuals at the selected solution.
    G = isotherm_derivatives(best_opt.name, params, pressure_fit);
    J = -weight_vector .* G;

    %% Organizing output
    isotherm_struc = calculate_fit_uncertainty(J, best_fit.resnorm, weight_vector);
    isotherm_struc.name = best_opt.name;
    isotherm_struc.fun = best_opt.fun;
    isotherm_struc.fitted_params = params;
    isotherm_struc.RMSE = best_fit.RMSE;
    isotherm_struc.r2 = best_fit.r2;
    isotherm_struc.EF = best_fit.exitflag;
    isotherm_struc.algorithm = best_fit.algorithm;
    isotherm_struc.trials = trials;
    isotherm_struc.T_flag = best_opt.T_flag;
    isotherm_struc.p_sat = best_opt.p_sat;
    if best_opt.p_sat
        isotherm_struc.P_saturation = P_saturation;
    end
    isotherm_struc.weight_assignment = weight_assigment;
    isotherm_struc.ci_predictor = pressure_fit;
    [isotherm_struc.CI_lower, isotherm_struc.CI_upper, isotherm_struc.confidence_level] = ...
        confidence_limits(loading_pred, isotherm_struc.prediction_se);

    if isotherm_fitting_mode
        isotherm_struc.RMSE_all = RMSE_diff_iso;
        isotherm_struc.r2_all = r2_diff_iso;
        isotherm_struc.EF_all = exitflag_diff_iso;
        isotherm_struc.skipped = skipped;
        if any(skipped)
            isotherm_struc.skip_reason = pressure_issue;
        end
    end
    %
    %% Plotting
    if strcmpi(plot_res, "True")

        scatter(pressure_data, loading_data);
        hold on
        
        plot(pressure_data, loading_pred)
        legend({'Data', best_opt.name})
        hold off
    end
    %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                                            %% MISCELLENEOUS FUNCTIONS
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %% Residual Function
    function residual = residual_func(params, isotherm_fun, pressure, loading, weights)    
        pred = isotherm_fun(params, pressure);
        % residual = weights .* (loading - pred).^2;
         residual = (weights .* (loading - pred));
    end

    %% Isotherm Fitting Function
    function [fitted_params, resnorm, exitflag, RMSE, r2, info] = fit_isotherm(isotherm_opt, current_options, current_algo)
        
        % Extracting data from isotherm options structure
        current_model = isotherm_opt.name;
        isotherm_fun = isotherm_opt.fun;
        params_lb = isotherm_opt.lb;
        params_ub = isotherm_opt.ub;
        initial_guess = isotherm_opt.guess;
        p_sat_flag = isotherm_opt.p_sat;

        % Residual function handle
        if p_sat_flag
            % If p_sat_flag is required the pressure will be normalized
            % using P_saturation. Applicable to Klotz, Dubinin-Astakhov,
            % and Do-Do models.
            fit_function = @(x)residual_func(x, isotherm_fun, pressure_data./P_saturation, loading_data, weight_vector);
        else
            fit_function = @(x)residual_func(x, isotherm_fun, pressure_data, loading_data, weight_vector);
        end

        info = struct('model',current_model,'algorithm',current_algo, ...
            'exitflag',NaN,'code','','message','');
        try
            if ~use_multi
                [fitted_params, resnorm, ~, exitflag, output] = ...
                    lsqnonlin(fit_function, initial_guess, params_lb, params_ub, current_options);
            
            else
                % Update problem structure with new options, if multistart is used
                multi_problem.objective = fit_function;
                multi_problem.x0 = initial_guess;
                multi_problem.lb = params_lb;
                multi_problem.ub = params_ub;
                multi_problem.options = current_options;

                [fitted_params, resnorm, exitflag, output] = run(multistart_object, multi_problem, num_trials);
            end

            info.exitflag = exitflag;
            info.message = output.message;
            if isfield(output,'algorithm')
                info.algorithm = output.algorithm;
            end
            if exitflag == 0
                error('AIM:SolverLimit','%s (%s) reached the solver limit.',current_model,current_algo)
            elseif exitflag < 0
                error('AIM:SolverFailed','%s (%s) failed to converge.',current_model,current_algo)
            end

            % Root Mean Square Error
            RMSE = NaN;
            if N > isotherm_opt.num_params
                RMSE = sqrt(resnorm / (N-isotherm_opt.num_params));
            end

            % Coefficient of Determination
            ss_residual = resnorm;
            % ss_residual = sum(fit_function(fitted_params).^2);
            sq_var = sum((loading_data-mean(loading_data, 1)).^2);
            r2 = NaN;
            if sq_var > 0
                r2 = 1 - ss_residual/sq_var;
            end
            
        catch ME1
            info.code = ME1.identifier;
            if isempty(info.code)
                info.code = 'AIM:SolverFailed';
            end
            if isempty(info.message)
                info.message = ME1.message;
            end
            disp(ME1.message);
            fitted_params = NaN(size(initial_guess));
            RMSE = 1e05;
            resnorm = 1e05;
            r2 = 0;
            exitflag = -2;
            % error('%s:\n%s', ME1.identifier, ME1.message);
        end
    end
    
    %% Fitting using the selected algorithms
    function result = fit_isotherm_diff_algo(opt,model_index)
        for k = 1:numel(fitting_algorithm_array)
            algorithm = fitting_algorithm_array{k};
            options = optimset('Display', 'off', 'Diagnostics', 'off', 'MaxIter', 100000, ...
                               'Algorithm', algorithm, 'TolFun', 1e-12, 'TolX', 1e-12, ...
                               'MaxFunEvals', 10000);
            [trial.params, trial.resnorm, trial.exitflag, trial.RMSE, trial.r2, info] = ...
                fit_isotherm(opt, options, algorithm);
            trials{k,model_index} = info;
            trial.algorithm = info.algorithm;

            if k == 1 || (trial.exitflag > 0 && ...
                    (result.exitflag < 0 || trial.resnorm < result.resnorm))
                result = trial;
            end
        end
    end
end
