function [] = isotherm_plots(ax, pressure_data, loading_data, T_flag, T_array, isotherm_struc, ...
                             xlogscale_flag, ylogscale_flag, unit_pressure, unit_loading, unit_temperature, ...
                             P_saturation, vir_flag, vir_num_a)
%ISOTHERM_PLOTS Plot adsorption data, fitted curves, and 95% confidence bands.

    if nargin < 12 || isempty(P_saturation)
        if isfield(isotherm_struc,'P_saturation')
            P_saturation = isotherm_struc.P_saturation;
        else
            P_saturation = 1.0; % Legacy fits with relative pressure inputs.
        end
    end
    if nargin < 13 || isempty(vir_flag)
        vir_flag = false;
    end
    if nargin < 14
        vir_num_a = [];
    end

    line_width = 2.5;
    scatter_marker_size = 90;
    fontsize = 18;
    fontweight = 'bold';
    fontname = 'Calibri';

    if ~T_flag
        pressure_data = pressure_data(:);
        loading_data = loading_data(:);
    elseif ~isequal(size(pressure_data), size(loading_data)) || size(pressure_data, 2) ~= numel(T_array)
        error('The pressure/loading data must be specified for every temperature value.');
    end

    % Skip empty series but keep the original column indices for the fitted limits.
    valid = isfinite(pressure_data) & isfinite(loading_data);
    if T_flag && vir_flag
        valid = valid & pressure_data > 0 & loading_data > 0;
    end
    series = find(any(valid, 1));
    num_series = numel(series);
    if isempty(isotherm_struc)
        legend_array = cell(1, num_series);
    else
        legend_array = cell(1, 2*num_series);
    end

    cla(ax, 'reset');
    colororder(ax, 'gem12');
    colors = ax.ColorOrder;
    hold(ax, 'on');

    for j = 1:num_series
        k = series(j);
        current_color = colors(mod(j-1, size(colors, 1)) + 1, :);
        scatter(ax, pressure_data(:,k), loading_data(:,k), scatter_marker_size, ...
            current_color, 'filled', 'o', 'MarkerEdgeColor', 'k');
        if T_flag
            legend_array{j} = temperature_label('Data', T_array(k), unit_temperature);
        else
            legend_array{j} = 'Data';
        end
    end

    %% Fitted isotherms and confidence bands
    if ~isempty(isotherm_struc) && num_series > 0
        isotherm_fun = isotherm_struc.fun;
        params = isotherm_struc.fitted_params;
        if ~T_flag
            predictor = pressure_data;
            if isotherm_struc.p_sat
                predictor = pressure_data ./ P_saturation;
            end
        elseif vir_flag
            predictor = loading_data;
            if isfield(isotherm_struc, 'num_a')
                vir_num_a = isotherm_struc.num_a;
            end
        else
            R = 8.3144;
            delta_T = 1 ./ T_array(:).' - 1 / isotherm_struc.T_ref;
            theta = exp(-isotherm_struc.dH / R .* delta_T);
            % Reference pressures are unchanged even when dH is unavailable.
            theta(delta_T == 0) = 1;
            predictor = pressure_data .* theta;
        end

        % Older saved fits and different prediction grids have no matching
        % limits. The fitted curve can still be displayed in both cases.
        has_limits = isfield(isotherm_struc, 'ci_predictor') && ...
                     isequaln(isotherm_struc.ci_predictor, predictor) && ...
                     isfield(isotherm_struc, 'CI_lower') && isfield(isotherm_struc, 'CI_upper');
        if T_flag && vir_flag
            has_limits = has_limits && isfield(isotherm_struc, 'ci_temperature') && ...
                         isequal(isotherm_struc.ci_temperature, T_array(:).');
        end

        band_drawn = false;
        for j = 1:num_series
            k = series(j);
            current_color = colors(mod(j-1, size(colors, 1)) + 1, :);
            if T_flag && vir_flag
                grid_data = loading_data(:,k);
            else
                grid_data = pressure_data(:,k);
            end

            % Sort the fitted curve and the two limits in the same order.
            rows = find(valid(:,k));
            [grid_sorted, order] = sort(grid_data(rows));
            rows = rows(order);
            if T_flag && vir_flag
                loading_fit = grid_sorted;
                pressure_fit = exp(isotherm_fun(params, loading_fit, T_array(k), vir_num_a));
            else
                pressure_fit = grid_sorted;
                loading_fit = isotherm_fun(params, predictor(rows,k));
            end

            if has_limits
                lower = isotherm_struc.CI_lower(rows,k);
                upper = isotherm_struc.CI_upper(rows,k);
                if T_flag && vir_flag
                    drawn = add_horizontal_band(ax, grid_sorted, lower, upper, current_color);
                else
                    drawn = add_vertical_band(ax, grid_sorted, lower, upper, current_color);
                end
                band_drawn = band_drawn || drawn;
            end

            plot(ax, pressure_fit, loading_fit, 'Color', current_color, 'LineWidth', line_width);
            if T_flag
                legend_array{num_series+j} = temperature_label('Isotherm Fit', T_array(k), unit_temperature);
            else
                legend_array{num_series+j} = 'Isotherm Fit';
            end
        end

        if band_drawn
            add_ci_legend_proxy(ax, colors(1, :));
            legend_array{end+1} = sprintf('%g%% Confidence Band', 100 * isotherm_struc.confidence_level);
        end
    end

    if xlogscale_flag
        xscale(ax, 'log');
    end
    if ylogscale_flag
        yscale(ax, 'log');
    end

    ax.Box = 'on';
    ax.Color = [1 1 1];
    xlabel(ax, axis_label('Pressure', unit_pressure), ...
        FontSize=fontsize, FontName=fontname, FontWeight=fontweight);
    ylabel(ax, axis_label('Gas Uptake', unit_loading), ...
        FontSize=fontsize, FontName=fontname, FontWeight=fontweight);

    if ~isempty(legend_array)
        legend(ax, legend_array, 'Location', 'best');
    else
        legend(ax, 'off');
    end
    grid(ax, 'on');
    ax.GridAlpha = 0.05;
    ax.FontName = fontname;
    ax.FontWeight = fontweight;
    ax.FontSize = fontsize;
    hold(ax, 'off');
end

function drawn = add_vertical_band(ax, x, lower, upper, color)
    valid = isfinite(x) & isfinite(lower) & isfinite(upper);
    x = x(valid);
    lower = lower(valid);
    upper = upper(valid);
    drawn = numel(x) >= 2;
    if ~drawn
        return;
    end
    band = fill(ax, [x; flipud(x)], [lower; flipud(upper)], color, ...
        'FaceAlpha', 0.25, 'EdgeColor', 'none');
    % Hide only the legend entry so that Reset can clear the patch with cla.
    band.Annotation.LegendInformation.IconDisplayStyle = 'off';
end

function drawn = add_horizontal_band(ax, y, lower_x, upper_x, color)
    valid = isfinite(y) & isfinite(lower_x) & isfinite(upper_x) & lower_x > 0;
    y = y(valid);
    lower_x = lower_x(valid);
    upper_x = upper_x(valid);
    drawn = numel(y) >= 2;
    if ~drawn
        return;
    end
    band = fill(ax, [lower_x; flipud(upper_x)], [y; flipud(y)], color, ...
        'FaceAlpha', 0.25, 'EdgeColor', 'none');
    band.Annotation.LegendInformation.IconDisplayStyle = 'off';
end

function add_ci_legend_proxy(ax, color)
    patch(ax, NaN, NaN, color, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
end

function label = temperature_label(prefix, temperature, unit_temperature)
    if ~isempty(unit_temperature)
        label = sprintf('%s %.1f(%s)', prefix, temperature, unit_temperature);
    else
        label = sprintf('%s %.1f', prefix, temperature);
    end
end

function label = axis_label(quantity, unit)
    if ~isempty(unit)
        label = sprintf('%s (%s)', quantity, unit);
    else
        label = quantity;
    end
end
