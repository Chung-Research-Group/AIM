function [dH, dH_inf, isotherm_struc] = Virial_fitting(pressure_data,...
                                                loading_data, temperature_data, guess_matrix, lb_matrix, ub_matrix, ...
                                                num_a_params, weight_assignment, plot_res, plot_heat, use_multi)
    %% Data Preparation
    temperature_data = temperature_data(:).';
    if ~isequal(size(pressure_data), size(loading_data)) || size(loading_data, 2) ~= numel(temperature_data)
        error('Pressure and loading data are required for every temperature.')
    end
    validateattributes(temperature_data, {'numeric'}, {'real', 'finite', 'positive'});

    % One mask keeps pressure, loading and temperature paired, including
    % columns with missing observations. Both logarithms require positive data.
    valid = isfinite(pressure_data) & pressure_data > 0 & ...
            isfinite(loading_data) & loading_data > 0;
    if ~any(valid, 'all')
        error('AIM:InvalidIsothermData', 'The Virial fit requires positive pressure and loading pairs.')
    end
    temperatures = repmat(temperature_data, size(pressure_data, 1), 1);
    log_pressure = log(pressure_data(valid));
    loading = loading_data(valid);
    loading = loading(:);
    temperature = temperatures(valid);
    temperature = temperature(:);
    isotherm_data = [log_pressure(:), loading, temperature];
    N = size(isotherm_data, 1);
    R = 8.314;

    % Weights assignments correponding to the data points
    switch(weight_assignment)
        case 'Uniform'
            weight_vector = ones(N, 1);
        case 'Biased'
            % Higher weight values for smaller loadings
            % weight_vector = ones(N, 1) .* mean(isotherm_data(: ,2)) ./ isotherm_data(: ,2);
            weight_vector = ones(N, 1) .* 1./(1+isotherm_data(: ,2));
        otherwise
            error("Please use the valid weight assignment method...")
    end

    % Checking if all fitting algorithms are to be used
    algorithms_available = {'trust-region-reflective', 'levenberg-marquardt', 'interior-point'};
    fitting_algo_mode = 1;
    fitting_algorithm_array = algorithms_available;
    
    % Calling Isotherm options
    isotherm_model = 'Virial';
    isotherm_opt = isotherm_fit_opt(isotherm_model, 1);
    
    % Handling multistart flag if not specified in input arguments
    if nargin < 11
        use_multi = 0;    
        % use_multi = 1;    
    end

    % Changing the default values of initial guesses/upper and
    % lower bounds to user specified values. The initial guess will be override if 
    % the user chooses multistart 
    isotherm_opt.num_params = size(guess_matrix, 1);
    validateattributes(num_a_params, {'numeric'}, ...
        {'scalar', 'integer', 'nonnegative', '<=', isotherm_opt.num_params});
    isotherm_opt.num_a = num_a_params;
    isotherm_opt.guess = guess_matrix(1:isotherm_opt.num_params, 1)';
    isotherm_opt.lb = lb_matrix(1:isotherm_opt.num_params, 1)';
    isotherm_opt.ub = ub_matrix(1:isotherm_opt.num_params, 1)';
    
    % Initialize and problem and multistart object structures if multistart is used
    if use_multi
        num_trials = 1000;
        multi_problem = createOptimProblem('lsqnonlin');
        multistart_object = MultiStart("UseParallel", false, "Display","final",...
                                   "FunctionTolerance",1e-10, "MaxTime", Inf,...
                                   "StartPointsToRun", "all", "XTolerance", 1e-10);
    end

    %% Fitting using lsqnonlin different algorithms and GA
    % [fitted_params_lsq, RMSE_lsq, r2_lsq, exitflag_lsq, ~] = fit_isotherm_diff_algo(isotherm_opt, fitting_algo_mode, fitting_algorithm_array);

    % Using GA to improve the solution
    % [fitted_params_ga, RMSE_ga, r2_ga, exitflag_ga] = run_ga(isotherm_opt, []);
    %
    % isotherm_opt.guess = fitted_params_ga;
    [fitted_params_lsq, RMSE_lsq, r2_lsq, exitflag_lsq, algorithm, flags] = fit_isotherm_diff_algo(isotherm_opt, fitting_algo_mode, fitting_algorithm_array);

    % if RMSE_ga < RMSE_lsq
    %     best_exitflag = exitflag_ga;
    %     best_r2 = r2_ga;
    %     best_fitted_params = fitted_params_ga;
    %     best_RMSE = RMSE_ga;
    % 
    % else
    %     best_exitflag = exitflag_lsq;
    %     best_r2 = r2_lsq;
    %     best_fitted_params = fitted_params_lsq;
    %     best_RMSE = RMSE_lsq;
    % end
    best_exitflag = exitflag_lsq;
    best_r2 = r2_lsq;
    best_fitted_params = fitted_params_lsq;
    best_RMSE = RMSE_lsq;
    %
    if best_exitflag < 0
        error(['Failed to fit the isotherm. Try another isotherm model or ' ...
               'use better initial guesses...!']);
    end

    %% Confidence bands for the Virial equation
    % ln(P) = ln(q) + A(q)/T + B(q). The columns are the exact derivatives
    % with respect to a0, a1, ..., b0, b1, ... in the fitted parameter order.
    num_b_params = isotherm_opt.num_params - num_a_params;
    A = loading .^ (0:num_a_params-1);
    B = loading .^ (0:num_b_params-1);
    G = [A ./ temperature, B];
    J = -weight_vector .* G;
    log_pressure = isotherm_opt.fun(best_fitted_params, loading, temperature, num_a_params);
    residual = weight_vector .* (isotherm_data(:,1) - log_pressure);

    isotherm_struc = calculate_fit_uncertainty(J, sum(residual.^2), weight_vector);
    log_pressure_se = isotherm_struc.prediction_se;
    [lower, upper, isotherm_struc.confidence_level] = confidence_limits(log_pressure, log_pressure_se);

    % Keep the original row and temperature indices for the horizontal bands.
    % The standard error is in ln(P), while the limits are in pressure units.
    isotherm_struc.ci_predictor = loading_data;
    isotherm_struc.ci_temperature = temperature_data;
    isotherm_struc.num_a = num_a_params;
    isotherm_struc.prediction_se = NaN(size(loading_data));
    isotherm_struc.prediction_se(valid) = log_pressure_se;
    isotherm_struc.CI_lower = NaN(size(loading_data));
    isotherm_struc.CI_upper = NaN(size(loading_data));
    isotherm_struc.CI_lower(valid) = exp(lower);
    isotherm_struc.CI_upper(valid) = exp(upper);

    %% Organizing output
    isotherm_struc.name = isotherm_opt.name;
    isotherm_struc.fun = isotherm_opt.fun;
    isotherm_struc.fitted_params = best_fitted_params;
    isotherm_struc.RMSE = best_RMSE;
    isotherm_struc.r2 = best_r2;
    isotherm_struc.EF = best_exitflag;
    isotherm_struc.algorithm = algorithm;
    trials = struct('model','Virial','algorithm',fitting_algorithm_array, ...
        'exitflag',num2cell(flags),'code','','message','');
    for k = find(flags <= 0)
        trials(k).code = 'AIM:SolverFailed';
        trials(k).message = 'The Virial trial did not converge.';
    end
    isotherm_struc.trials = trials;
    isotherm_struc.T_flag = isotherm_opt.T_flag;
    isotherm_struc.p_sat = isotherm_opt.p_sat;
    isotherm_struc.weight_assignment = weight_assignment;

    %% Isosteric heat of adsorption and its confidence limits
    % At one temperature only the combination A(q)/T + B(q) is observed.
    % Keep the pressure fit, but do not report heat from ambiguous coefficients.
    dH = NaN(size(loading));
    dH_inf = NaN;
    dH_std_error = NaN(size(loading));
    isotherm_struc.dH_inf_std_error = NaN;
    if num_a_params == 0
        warning('AIM:NoHeatCoefficients', ...
            'The Virial equation requires at least one temperature-dependent coefficient to estimate heat.')
    elseif numel(unique(temperature)) < 2
        warning('AIM:InsufficientTemperatures', ...
            'Heat of adsorption requires data at two or more distinct temperatures.')
    elseif isotherm_struc.jacobian_rank == isotherm_opt.num_params
        dH = R .* polyval(flip(best_fitted_params(1:num_a_params)), loading);
        dH_inf = R * best_fitted_params(1);
        cov_a = isotherm_struc.covariance(1:num_a_params, 1:num_a_params);
        dH_variance = sum((A * cov_a) .* A, 2);
        dH_variance(dH_variance < 0) = NaN;
        dH_std_error = R .* sqrt(dH_variance);
        isotherm_struc.dH_inf_std_error = R * isotherm_struc.std_error(1);
    end

    isotherm_struc.dH = dH;
    isotherm_struc.dH_loading = loading;
    isotherm_struc.dH_inf = dH_inf;
    [isotherm_struc.dH_lower, isotherm_struc.dH_upper] = confidence_limits(dH, dH_std_error);

    %% Plotting
    if strcmpi(plot_res, "True")
        figure(1);
        cla;
        hold on
        legend_str = cell(1, 2*numel(temperature_data));
        for k=1:length(temperature_data)
            current_loading = loading_data(valid(:,k), k);
            current_temperature = temperature_data(k);
            pressure_pred = exp(isotherm_struc.fun(isotherm_struc.fitted_params, current_loading, current_temperature, num_a_params));
            
            plot(pressure_pred, current_loading); % Plots for predicted pressures
            scatter(pressure_data(valid(:,k), k), current_loading, 'red', 'filled');      % Plots using actual data
            legend_str{2*k-1} = sprintf('Prediction T = %.2f', temperature_data(k));
            legend_str{2*k} = sprintf('Data T = %.2f', temperature_data(k));
        end

        hold off
        legend(legend_str);
        xlabel('Pressure (Pa)');
        ylabel('Adsorption Loading (mol/kg)');
    end
    
    if plot_heat && any(isfinite(dH))
        figure(2);
        cla;
        scatter(isotherm_data(:, 2), dH);
        xlim([0, 5]);
        ylim([3.5, 6.5]);
        xlabel('Adsorption Loading (mol/kg)');
        ylabel('Heat of Adsorption (kJ/mol)');
    end
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                                                %% MISCELLENEOUS FUNCTIONS
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %% Residual Function
    function residual = residual_func(params, isotherm_fun, pressure, loading, temperatures, num_a_params, weights)    
        pred = isotherm_fun(params, loading, temperatures, num_a_params);
        % pred = exp(isotherm_fun(params, loading, temperatures, num_a_params));
        % residual = weights .* (pressure - pred).^2;
        residual = weights .* (pressure - pred);
    end

    %% Isotherm Fitting Function
    function [fitted_params, resnorm, exitflag, RMSE, r2] = fit_isotherm(isotherm_opt, current_options, current_algo)
        
        % Extracting data from isotherm options structure
        % current_model = isotherm_opt.name;
        isotherm_fun = isotherm_opt.fun;
        params_lb = isotherm_opt.lb;
        params_ub = isotherm_opt.ub;
        initial_guess = isotherm_opt.guess;
        num_a = isotherm_opt.num_a;

        % Residual function handle
        fit_function = @(x)residual_func(x, isotherm_fun, isotherm_data(:, 1), ...
                                        isotherm_data(:, 2), isotherm_data(:, 3), num_a, weight_vector);
        try
            if ~use_multi
                [fitted_params, resnorm, ~, exitflag] = lsqnonlin(fit_function, initial_guess, params_lb, params_ub, current_options);
            
            else
                % Update problem structure with new options, if multistart is used
                multi_problem.objective = fit_function;
                multi_problem.x0 = initial_guess;
                multi_problem.lb = params_lb;
                multi_problem.ub = params_ub;
                multi_problem.options = current_options;

                [fitted_params, resnorm, exitflag, ~] = run(multistart_object, multi_problem, num_trials);
            end

            if exitflag == 0
                error("Maximum Iterations for isotherm model %s and algorithm %s reached! Terminating the solution...", ...
                        "Virial", current_algo);
            elseif exitflag < 0
                error("Solver failed to find the isotherm parameters for isotherm model %s and algorithm %s",...
                        "Virial", current_algo);
            end

            % Root Mean Square Error
            RMSE = NaN;
            if N > isotherm_opt.num_params
                RMSE = sqrt(resnorm / (N-isotherm_opt.num_params));
            end

            % Coefficient of Determination
            ss_residual = resnorm;
            % ss_residual = sum(residual);
            % ss_residual = sum(fit_function(fitted_params).^2);
            sq_var = sum((isotherm_data(:, 1)-mean(isotherm_data(:, 1), 1)).^2);
            r2 = NaN;
            if sq_var > 0
                r2 = 1 - ss_residual/sq_var;
            end
            
        catch ME1
            disp(ME1.message);
            fitted_params = NaN(size(initial_guess));
            RMSE = 1e05;
            resnorm = 1e05;
            r2 = 0;
            exitflag = -2;
            % error('%s:\n%s', ME1.identifier, ME1.message);
        end
    end
    
    %% Function for fitting isotherms using different fitting algorithm
    function [fitted_params_current_iso, min_RMSE_current_iso, r2_value_current_iso, exitflag_current_iso, best_algorithm, exit_flag_diff_algo] = fit_isotherm_diff_algo(isotherm_opt, fitting_algo_mode, fitting_algorithm_array)
        % Fitting using different algorithms
        if fitting_algo_mode   
            r2_value_diff_algo = zeros(1, length(fitting_algorithm_array));
            RMSE_diff_algo = zeros(1, length(fitting_algorithm_array));
            resnorm_diff_algo = Inf(1, length(fitting_algorithm_array));
            exit_flag_diff_algo = ones(1, length(fitting_algorithm_array));
            fitted_param_struc_diff_algo = struct;
            
            for j=1:length(fitting_algorithm_array)
                current_algo = char(fitting_algorithm_array(j));
                % Fitting options
                options = optimset('Display', 'off', 'Diagnostics', 'off', 'MaxIter', 10000000,...
                                   'Algorithm', current_algo, 'TolFun', 1e-12, 'TolX', 1e-12,...
                                   'MaxFunEvals', 10000);
                [fitted_params, resnorm, exitflag, RMSE, r2_value] = fit_isotherm(isotherm_opt, options, current_algo);
                
                if exitflag > 0
                    resnorm_diff_algo(j) = resnorm;
                end
                RMSE_diff_algo(j) = RMSE;
                r2_value_diff_algo(j) = r2_value;
                exit_flag_diff_algo(j)= exitflag;
                fitted_param_struc_diff_algo.(strrep(current_algo, '-','_')) = fitted_params;
            end
        
            % Choosing the best algorithm
            % Residuals still allow comparison when N equals the parameter count.
            [~, idxmin] = min(resnorm_diff_algo);
            algo_min_RMSE = char(fitting_algorithm_array(idxmin));
            fitted_params_current_iso = fitted_param_struc_diff_algo.(strrep(algo_min_RMSE, '-','_'));
            min_RMSE_current_iso = RMSE_diff_algo(idxmin);
            exitflag_current_iso = exit_flag_diff_algo(idxmin);
            r2_value_current_iso = r2_value_diff_algo(idxmin);
            best_algorithm = algo_min_RMSE;            
        end
    end
    %
    %% GA optimization function
    %% Residual Function for GA
    function residual = residual_func_ga(params, isotherm_fun, pressure, loading, temperatures, num_a_params, weights)    
        pred = isotherm_fun(params, loading, temperatures, num_a_params);
        % pred = exp(isotherm_fun(params, loading, temperatures, num_a_params));
        residual = sum(weights .* (pressure - pred).^2);
        
    end
    function [fitted_params, RMSE, r2, exitflag] = run_ga(isotherm_opt, params)
        % Extracting data from isotherm options structure
        current_model = isotherm_opt.name;
        isotherm_fun = isotherm_opt.fun;
        params_lb = isotherm_opt.lb;
        params_ub = isotherm_opt.ub;
        num_a = isotherm_opt.num_a;
        num_params = isotherm_opt.num_params;
        
        % Fitness function handle
        fit_function = @(x)residual_func_ga(x, isotherm_fun, isotherm_data(:, 1), ...
                                        isotherm_data(:, 2), isotherm_data(:, 3), num_a, weight_vector);
        
        % options = optimoptions("ga", "Display", "off", "FunctionTolerance", 1e-14,...
        %                     "InitialPopulationMatrix", params, "MaxTime", 500);
        options = optimoptions("ga", "Display", "off", "FunctionTolerance", 1e-14,...
                                "MaxTime", 5000, "MaxGenerations", 1000000);
        try
            [fitted_params, residual, exitflag] = ga(fit_function, num_params, [], [], [], [], params_lb, params_ub,...
                 [], options);
           
            if exitflag == 0
                error("Maximum Generations for isotherm model %s reached! Terminating the solution...", ...
                        current_model);
            elseif exitflag < -1
                error("Solver failed to find the isotherm parameters for isotherm model %s",...
                        current_model);
            end

            % Root Mean Square Error
            residual_value = residual;  % Already summed errors
            
            RMSE = sqrt(residual_value./(N-isotherm_opt.num_params));

            % Coefficient of Determination
            ss_residual = residual;
            sq_var = sum((isotherm_data(:, 1)-mean(isotherm_data(:, 1), 1)).^2);
            r2 = 1 - ss_residual/sq_var;
        catch ME1
            disp(ME1.message);
            fitted_params = NaN(size(params_lb));
            RMSE = 1e05;
            r2 = 0;
            exitflag = -2;
        end
    end
end
