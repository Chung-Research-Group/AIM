function uncertainty = calculate_fit_uncertainty(J, resnorm, weights)
    %% Standard errors at the observations used for fitting
    % J is the Jacobian of the weighted residuals, in the original data order.
    [N, num_params] = size(J);
    weights = weights(:);
    dof = N - num_params;

    % Keep the fit available even when the uncertainty cannot be estimated.
    uncertainty.covariance = NaN(num_params);
    uncertainty.std_error = NaN(num_params, 1);
    uncertainty.prediction_se = NaN(N, 1);
    uncertainty.degrees_of_freedom = dof;
    uncertainty.jacobian_rank = NaN;

    if ~isreal(J) || any(~isfinite(J), 'all')
        warning('AIM:InvalidJacobian', ...
                'The fit Jacobian contains nonfinite or complex derivatives. Confidence limits are unavailable.');
        return
    end
    if ~isfinite(resnorm) || resnorm < 0 || numel(weights) ~= N || ...
            any(~isfinite(weights) | weights == 0)
        return
    end

    %% Parameter covariance
    % Scale the columns before QR since capacities and affinities can have
    % very different magnitudes. Undo this scaling in the covariance.
    J = full(J);
    scale = vecnorm(J, 2, 1);
    scale(scale == 0) = 1;
    [Q, R] = qr(J ./ scale, 0);
    uncertainty.jacobian_rank = rank(R);

    if uncertainty.jacobian_rank < num_params
        warning('AIM:RankDeficientFit', ...
                'The fit Jacobian is rank deficient. Confidence limits are unavailable.');
        return
    end
    if dof <= 0
        warning('AIM:InsufficientDegreesOfFreedom', ...
                'Confidence limits require more observations than fitted parameters.');
        return
    end

    MSE = resnorm / dof;
    B = diag(1 ./ scale) / R;
    cov_mat = MSE .* (B * B');
    uncertainty.covariance = cov_mat;
    uncertainty.std_error = sqrt(diag(cov_mat));

    %% Standard error of the fitted response
    % Each row of Q corresponds to a weighted residual. Divide out the
    % weight to obtain the standard error in loading or log pressure.
    uncertainty.prediction_se = sqrt(MSE .* sum(Q.^2, 2)) ./ abs(weights);
end
