function [] = heat_plot(ax, ~, loading_data, ~, T_array, isotherm_struc, ...
                             xlogscale_flag, ylogscale_flag, unit_loading)
%HEAT_PLOT Plot heat of adsorption with a 95% pointwise confidence band.

    line_width = 2.5;
    scatter_marker_size = 60;
    fontsize = 18;
    fontweight = 'bold';
    fontname = 'Calibri';

    % Clear the previous fit, including its legend, before checking the new heat.
    cla(ax, 'reset');
    if isempty(isotherm_struc) || ~isfield(isotherm_struc, 'dH') || ...
            ~any(isfinite(isotherm_struc.dH(:))) || ...
            (~isempty(T_array) && all(T_array == T_array(1)))
        legend(ax, 'off');
        return;
    end

    %% Loadings corresponding to the fitted heat of adsorption
    if isfield(isotherm_struc, 'dH_loading')
        loading_vector = isotherm_struc.dH_loading;
    else
        loading_vector = loading_data(:);
        loading_vector = loading_vector(isfinite(loading_vector) & loading_vector ~= 0);
    end

    dH = isotherm_struc.dH(:);
    if isscalar(dH)
        dH = repmat(dH, size(loading_vector));
    elseif numel(dH) ~= numel(loading_vector)
        error('Inconsistent size of loading and heat of adsorption data.');
    end

    colororder(ax, 'gem12');
    color = ax.ColorOrder(1, :);
    hold(ax, 'on');

    %% Confidence limits calculated during fitting
    ci_lower = NaN(size(dH));
    ci_upper = NaN(size(dH));
    if isfield(isotherm_struc, 'dH_lower') && isfield(isotherm_struc, 'dH_upper')
        ci_lower(:) = isotherm_struc.dH_lower;
        ci_upper(:) = isotherm_struc.dH_upper;
    end

    % Convert signed enthalpy to -dH in kJ/mol, reversing the endpoints.
    [loading_sorted, sort_idx] = sort(loading_vector);
    plotted_heat = -dH(sort_idx) ./ 1e03;
    plotted_lower = -ci_upper(sort_idx) ./ 1e03;
    plotted_upper = -ci_lower(sort_idx) ./ 1e03;

    valid_ci = isfinite(plotted_lower) & isfinite(plotted_upper);
    if nnz(valid_ci) >= 2
        ci_label = sprintf('%g%% Confidence Band', 100 * isotherm_struc.confidence_level);
        fill(ax, ...
            [loading_sorted(valid_ci); flipud(loading_sorted(valid_ci))], ...
            [plotted_lower(valid_ci); flipud(plotted_upper(valid_ci))], ...
            color, 'FaceAlpha', 0.25, 'EdgeColor', 'none', 'DisplayName', ci_label);
    end

    % The line and markers show the same heat values and share one legend entry.
    plot(ax, loading_sorted, plotted_heat, 'Color', color, 'LineWidth', line_width, ...
        'DisplayName', 'Heat of adsorption');
    markers = scatter(ax, loading_sorted, plotted_heat, scatter_marker_size, color, ...
        'filled', 'o', 'MarkerEdgeColor', 'k');
    markers.Annotation.LegendInformation.IconDisplayStyle = 'off';
    legend(ax, 'Location', 'best');

    if xlogscale_flag
        xscale(ax, 'log');
    end
    if ylogscale_flag
        yscale(ax, 'log');
    end

    ax.Box = 'on';
    ax.Color = [1 1 1];
    y_label = strcat(char(8722), '\DeltaH_{ads} (kJ/mol)');
    if ~isempty(unit_loading)
        x_label = sprintf('Gas Uptake (%s)', unit_loading);
    else
        x_label = 'Gas Uptake';
    end

    xlabel(ax, x_label, FontSize=fontsize, FontName=fontname, FontWeight=fontweight);
    ylabel(ax, y_label, 'Interpreter', 'tex', ...
        FontSize=fontsize, FontName=fontname, FontWeight=fontweight);
    grid(ax, 'on');
    ax.GridAlpha = 0.05;
    ytickformat(ax, '%.1f');
    ax.FontName = fontname;
    ax.FontWeight = fontweight;
    ax.FontSize = fontsize;
    hold(ax, 'off');
end
