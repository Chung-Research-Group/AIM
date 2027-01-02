function [dH, dH_RMSE, theta_iso_array, theta_RMSE_array, Isotherm_struc_ref_2] = Isotherm_fitting_diffT(isotherm_model, ...
                            pressure_data, loading_data, temperature_data, ID_T_ref, guess_matrix, lb_matrix, ub_matrix, ...
                            algorithm_id, weight_assignment, plot_diffT_curves, plot_theta_cuvre, iso_models_available, use_multi)
    %% Function Variables
    % theta_ub = 1000;
    % theta_lb = 0;
    % theta_guess = 1;

    % dH_ub = 50e3;
    % dH_lb = -50e3;
    % dH_guess = 0;

    dH_guess = guess_matrix(end-1, 1);
    dH_lb = lb_matrix(end-1, 1);
    dH_ub = ub_matrix(end-1, 1);

    theta_guess = guess_matrix(end, 1);
    theta_lb = lb_matrix(end, 1);
    theta_ub = ub_matrix(end, 1);
    
    % Reference variables
    temperature_data = temperature_data(:).';
    if ~isequal(size(pressure_data), size(loading_data)) || size(loading_data, 2) ~= numel(temperature_data)
        error('Pressure and loading data are required for every temperature.')
    end
    validateattributes(temperature_data, {'numeric'}, {'real', 'finite', 'positive'});
    validateattributes(ID_T_ref, {'numeric'}, {'scalar', 'integer', '>=', 1, '<=', numel(temperature_data)});
    valid = isfinite(pressure_data) & isfinite(loading_data);
    has_data = any(valid, 1);
    if ~has_data(ID_T_ref)
        error('The reference temperature requires at least one pressure and loading pair.')
    end
    pressure_ref = pressure_data(valid(:, ID_T_ref), ID_T_ref);
    loading_ref = loading_data(valid(:, ID_T_ref), ID_T_ref);
    T_ref = temperature_data(ID_T_ref);

    % Checking if all fitting algorithms are to be used
    algorithms_available = {'trust-region-reflective', 'levenberg-marquardt', 'interior-point'};
    if strcmpi(algorithm_id, 'auto')
        fitting_algo_mode = 1;
        fitting_algorithm_array = algorithms_available;
    else
        fitting_algo_mode = 0;
        fitting_algorithm_array = algorithms_available(str2double(algorithm_id)); 
    end
    
    % Handling multistart flag if not specified in input arguments
    if nargin < 14
        use_multi = 0;    
        % use_multi = 1;
    end
    %% Isotherm function fitted for reference temperature
    Isotherm_struc_ref = Isotherm_fitting(isotherm_model, pressure_ref, loading_ref, guess_matrix, lb_matrix, ub_matrix, weight_assignment, 'false', 'auto', iso_models_available, 1.0, use_multi);
    
    %% Predict theta
    theta_iso_array = ones(1, length(temperature_data));
    theta_RMSE_array = zeros(1, length(temperature_data));
    theta_iso_array(~has_data) = NaN;
    theta_RMSE_array(~has_data) = NaN;

    fitting_quantity = 'theta';
    T_array = temperature_data;
    multipliers = struct('temperature_K',num2cell(T_array),'algorithm','fixed', ...
        'exitflag',[],'trial_flags',[]);
    heat = [];
    for i = 1:length(temperature_data)
        current_T = temperature_data(i);
        if ~has_data(i) || current_T == T_ref
            continue
        end
        current_pressure = pressure_data(valid(:,i), i);
        current_loading = loading_data(valid(:,i), i);
        [final_fit,final_RMSE,exitflag,algorithm,flags] = ...
            fit_diff_algo(fitting_algo_mode,fitting_algorithm_array,fitting_quantity);
        multipliers(i).algorithm = algorithm;
        multipliers(i).exitflag = exitflag;
        multipliers(i).trial_flags = flags;
        if exitflag <= 0 || ~isfinite(final_fit)
            error('AIM:MultiplierFitFailed', ...
                'Could not fit the pressure multiplier at %g K. Check its initial guess and bounds or try Auto.', current_T)
        end
        theta_iso_array(i) = final_fit;
        theta_RMSE_array(i) = final_RMSE;
    end

    %% Predict dH
    % At the reference temperature theta is one for every possible dH.
    if any(T_array(has_data) ~= T_ref)
        [dH,dH_RMSE,flag,algorithm,flags] = fit_diff_algo(fitting_algo_mode,fitting_algorithm_array,'dH');
        heat = struct('algorithm',algorithm,'exitflag',flag,'trial_flags',flags);
    else
        warning('AIM:InsufficientTemperatures', ...
            'Heat of adsorption requires data at two or more distinct temperatures.')
        dH = NaN;
        dH_RMSE = NaN;
    end
    
    %% Fitting the isotherm parameters again using reference temperature function using normalized pressure and loadings
    norm_pressure = pressure_data .* theta_iso_array;
    norm_pressure = norm_pressure(valid);
    norm_loadings = loading_data(valid);

    % Using the best isotherm model from reference temperature fitting results
    isotherm_model_ref = Isotherm_struc_ref.name;
    Isotherm_struc_ref_2 = Isotherm_fitting(isotherm_model_ref, norm_pressure, norm_loadings, guess_matrix, lb_matrix, ub_matrix, weight_assignment, 'false', 'auto', iso_models_available, 1.0, use_multi);
    
    % Appending dH to isotherm structure array
    Isotherm_struc_ref_2.dH = dH;
    Isotherm_struc_ref_2.dH_RMSE = dH_RMSE;
    Isotherm_struc_ref_2.T_ref = T_ref;
    % Retain the algorithms used at each stage of the sequential fit.
    reference.algorithm = Isotherm_struc_ref.algorithm;
    reference.exitflag = Isotherm_struc_ref.EF;
    reference.rank = Isotherm_struc_ref.jacobian_rank;
    reference.trials = Isotherm_struc_ref.trials;
    Isotherm_struc_ref_2.reference = reference;
    Isotherm_struc_ref_2.multipliers = multipliers;
    Isotherm_struc_ref_2.heat_solver = heat;
    Isotherm_struc_ref_2.stage_algorithms = fitting_algorithm_array;
    
    %% Confidence limits for the fitted isotherms and heat of adsorption
    % The model bounds follow the selected column. Heat and theta use column one.
    idx = strcmpi(iso_models_available, isotherm_model_ref);
    num_params = numel(Isotherm_struc_ref_2.fitted_params);
    lb = [lb_matrix(1:num_params, idx); dH_lb; theta_lb];
    ub = [ub_matrix(1:num_params, idx); dH_ub; theta_ub];
    [Isotherm_struc_ref_2, theta_pred] = calculate_heatfit_uncertainty( ...
        Isotherm_struc_ref_2, Isotherm_struc_ref, pressure_data, loading_data, ...
        T_array, ID_T_ref, theta_iso_array, lb, ub);

    % Appending the RMSE and r2 values for all isotherm model only when user selects auto isotherm model 
    if strcmpi(isotherm_model, 'Auto')
        Isotherm_struc_ref_2.RMSE_all = Isotherm_struc_ref.RMSE_all;
        Isotherm_struc_ref_2.r2_all = Isotherm_struc_ref.r2_all;
        Isotherm_struc_ref_2.EF_all = Isotherm_struc_ref.EF_all;
    end
    %% Plotting
    if plot_diffT_curves
        % Extracting data from isotherm options structure
        norm_pressure_data = Isotherm_struc_ref_2.ci_predictor;
        isotherm_fun_ref = Isotherm_struc_ref_2.fun;
        params_ref = Isotherm_struc_ref_2.fitted_params;
        predicted_loadings = zeros(size(pressure_data, 1), size(temperature_data, 2));
        % isotherm_fun_ref = Isotherm_struc_ref.fun;
        % params_ref = Isotherm_struc_ref.fitted_params;
    
        colors = ["blue", "green", "red"];

        for k=1:length(T_array)      
            predicted_loadings(:, k) = isotherm_fun_ref(params_ref, norm_pressure_data(:, k)); 
            figure(1)
            scatter(pressure_data(:, k), loading_data(:, k), colors(k));
            hold on
            plot(pressure_data(:, k), predicted_loadings(:, k), colors(k)); 
        end
        hold off
    end

    if plot_theta_cuvre && isfinite(dH)
        figure(2)
        scatter(T_array, theta_iso_array);
        hold on
        plot(T_array, theta_pred);
        hold off
    end
    %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                                           %% MISCELLENEOUS FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% dH residual Function
    function residual = dH_residual_func(dH, T_ref, T_array, theta_iso_array)        
        % Calculating theta_cc from dH
        theta_cc = exp(-1.0 * dH/8.3144 * (1./T_array - 1/T_ref));       
        % residual = (theta_iso_array - theta_cc).^2;
        residual = (theta_iso_array - theta_cc);
    end
    
    %% Theta residual Function
    function residual = theta_residual_func(theta, isotherm_fun_ref, params_ref, pressure, loading)
        
        % Normalizing the pressure data
        pressure_norm = pressure .* theta;
        loading_pred = isotherm_fun_ref(params_ref, pressure_norm);
        % residual = (loading - loading_pred).^2;
        residual = (loading - loading_pred);
    end
    %% Theta fitting function
    function [fitted_theta_current_algo, resnorm, exitflag, RMSE] = fit_theta(current_options, current_algo)
        
        % Extracting data from isotherm options structure
        isotherm_fun_ref = Isotherm_struc_ref.fun;
        params_ref = Isotherm_struc_ref.fitted_params;

        % Use one scale per series so the stopping tolerance is independent of uptake units.
        loading_scale = max(abs(current_loading));
        if loading_scale == 0
            loading_scale = 1;
        end
        fit_function = @(x)theta_residual_func(x, isotherm_fun_ref, params_ref, current_pressure, current_loading);
        if strcmp(current_algo, 'levenberg-marquardt')
            % Scale the Jacobian and start with damping 1 to avoid a zero first step.
            current_options = optimset(current_options, 'Algorithm', {current_algo, 1}, 'ScaleProblem', 'jacobian');
        end
        try
            [fitted_theta_current_algo, resnorm, ~, exitflag] = lsqnonlin( ...
                @(x) fit_function(x) ./ loading_scale, theta_guess, theta_lb, theta_ub, current_options);
            resnorm = resnorm * loading_scale^2;  % Restore the original uptake units.
        
            if exitflag == 0
                error("Maximum Iterations for algorithm %s reached! Terminating the solution...", ...
                        current_algo);
            elseif exitflag < 0
                error("Solver failed to find the isotherm parameters for algorithm %s", ...
                        current_algo);
            end

            % A positive exit flag can still leave theta at a nonoptimal starting value.
            if fitted_theta_current_algo == theta_guess && resnorm > 0
                step = eps^(1/3) * max(1, abs(theta_guess));
                for trial = [max(theta_lb, theta_guess-step), min(theta_ub, theta_guess+step)]
                    if sum(fit_function(trial).^2) < resnorm * (1-sqrt(eps))
                        error('AIM:MultiplierStalled', 'The pressure multiplier stopped at its initial guess.')
                    end
                end
            end

            RMSE = sqrt(resnorm/nnz(has_data));

        catch ME1
            disp(ME1.message);
            fitted_theta_current_algo = NaN;
            RMSE = Inf;
            resnorm = Inf;
            exitflag = -2;
            % error('%s:\n%s', ME1.identifier, ME1.message);
        end
    end

    %% dH fitting function
    function [fitted_dH_current_algo, resnorm, exitflag, RMSE] = fit_dH(current_options, current_algo)
        
        % Residual function handle
        fit_function = @(x)dH_residual_func(x, T_ref, T_array(has_data), theta_iso_array(has_data));
        try
            [fitted_dH_current_algo, resnorm, ~, exitflag] = lsqnonlin(fit_function, dH_guess, dH_lb, dH_ub, current_options);
        
            if exitflag == 0
                error("Maximum Iterations for algorithm %s reached! Terminating the solution...", ...
                        current_algo);
            elseif exitflag < 0
                error("Solver failed to find the isotherm parameters for algorithm %s",...
                        current_algo);
            end

            % Root Mean Squared Error
            % residual_value = sum(residual); 
            residual_value = resnorm; 
            RMSE = sqrt(residual_value/nnz(has_data));
            

        catch ME1
            disp(ME1.message);
            fitted_dH_current_algo = NaN;
            RMSE = 1e05;
            resnorm = 1e05;
            exitflag = -2;
            % error('%s:\n%s', ME1.identifier, ME1.message);
        end
    end
    
    %% Function for fitting theta/dH for different fitting algorithm
    function [final_fit, min_RMSE, exitflag_best, best_algorithm, exit_flag_diff_algo] = fit_diff_algo(fitting_algo_mode, fitting_algorithm_array, fitting_quantity)
        % Fitting using different algorithms
        if fitting_algo_mode  
            RMSE_diff_algo = zeros(1, length(fitting_algorithm_array));
            exit_flag_diff_algo = ones(1, length(fitting_algorithm_array));
            fitted_quantity_diff_algo = zeros(1, length(fitting_algorithm_array));

            for j=1:length(fitting_algorithm_array)
                current_algo = char(fitting_algorithm_array(j));
                % Fitting options
                options = optimset('Display', 'off', 'Diagnostics', 'off', 'MaxIter', 100000,...
                                    'Algorithm', current_algo, 'TolFun', 1e-12, 'TolX', 1e-12,...
                                    'MaxFunEvals', 10000);
                if strcmpi(fitting_quantity, 'theta')
                    [fitted_quantity_current_algo, ~, exitflag, RMSE] = fit_theta(options, current_algo);
                else
                    [fitted_quantity_current_algo, ~, exitflag, RMSE] = fit_dH(options, current_algo);
                end

                RMSE_diff_algo(j) = RMSE;
                exit_flag_diff_algo(j)= exitflag;
                fitted_quantity_diff_algo(j) = fitted_quantity_current_algo;
            end
            
            % Choosing the best algorithm
            [min_RMSE, idxmin] = min(RMSE_diff_algo);
            algo_min_RMSE = char(fitting_algorithm_array(idxmin));
            final_fit = fitted_quantity_diff_algo(idxmin);
            exitflag_best = exit_flag_diff_algo(idxmin);
            best_algorithm = algo_min_RMSE;

        else 
            current_algo = char(fitting_algorithm_array);
            % Fitting options
            options = optimset('Display', 'off', 'Diagnostics', 'off', 'MaxIter', 100000,...
                               'Algorithm', current_algo, 'TolFun', 1e-12, 'TolX', 1e-12,...
                               'MaxFunEvals', 10000);
            if strcmpi(fitting_quantity, 'theta')
                [fitted_quantity_current_algo, ~, exitflag, RMSE] = fit_theta(options, current_algo);
            else
                [fitted_quantity_current_algo, ~, exitflag, RMSE] = fit_dH(options, current_algo);
            end
            
            min_RMSE = RMSE;
            final_fit = fitted_quantity_current_algo;
            exitflag_best = exitflag;
            best_algorithm = current_algo;
            exit_flag_diff_algo = exitflag;
        end
    end
end
