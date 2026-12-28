function [names, units, definitions, equation, height] = isofit_parameters(model, pressure, uptake)
%ISOFIT_PARAMETERS Describe the parameters in the order used by the fitter.
    info = iso_params_parsing(model, []);
    names = info.name_params(:);
    units = repmat({'1'}, size(names));
    definitions = cell(size(names));
    if isempty(pressure)
        pressure = 'unspecified';
    end
    if isempty(uptake)
        uptake = 'unspecified';
    end

    for i = 1:numel(names)
        switch names{i}
            case {'q_sat','q_sat_1','q_sat_2','q_NP_sat','q_LP_sat'}
                definitions{i} = 'Saturation uptake';
                units{i} = uptake;
            case {'b','b_1','b_2','b_NP','b_LP'}
                definitions{i} = 'Affinity';
                units{i} = ['1/' pressure];
                if contains(model, 'Freundlich')
                    units{i} = [units{i} '^' names{i+1}];
                end
            case 'c'
                definitions{i} = 'Second coefficient';
                units{i} = ['1/' pressure];
                if strcmp(model, 'Quadratic')
                    units{i} = [units{i} '^2'];
                end
            case 'P_tr'
                definitions{i} = 'Transition pressure';
                units{i} = pressure;
            case 's'
                definitions{i} = 'Transition steepness';
            case 'theta'
                definitions{i} = 'Interaction parameter';
            case 'f'
                definitions{i} = 'Uptake fraction';
            case {'K','C','K_1','K_2'}
                definitions{i} = 'Model constant';
            case {'n','n_1','n_2','alpha','beta'}
                definitions{i} = 'Exponent';
        end
        if contains(units{i}, 'unspecified')
            units{i} = 'Unspecified';
        end
    end

    % Give each line its own math delimiters. Long models use the same
    % intermediate terms as isotherm_fit_opt so they fit the model panel.
    switch model
        case 'Temkin'
            lines = {'x=\frac{bP}{1+bP}', ...
                'q^*(P)=q_{sat}\left[x+\theta x^2(x-1)\right]'};
        case 'Structural-Transition-Adsorption'
            lines = {['y=\left(\frac{1+b_{NP}P_{tr}}{1+b_{NP}P}\right)^{q_{NP,sat}}' ...
                '\!\left(\frac{1+b_{LP}P}{1+b_{LP}P_{tr}}\right)^{q_{LP,sat}}'], ...
                '\sigma=\frac{y^s}{1+y^s},\quad L_i=\frac{q_{i,sat}b_iP}{1+b_iP}', ...
                'q^*(P)=(1-\sigma)L_{NP}+\sigma L_{LP}'};
        case 'Do-Do'
            lines = {'x=\frac{P}{P_0},\quad B=\frac{K_2 x^\alpha}{1+K_2 x^\alpha}', ...
                'A=\frac{K_1 x[1-(1+\beta)x^\beta+\beta x^{\beta+1}]}{(1-x)[1+(K_1-1)x-K_1 x^{\beta+1}]}', ...
                'q^*(x)=q_{sat}\left[fA+(1-f)B\right]'};
        otherwise
            expression = strip(char(info.express), 'both', '$');
            % Inline exponents keep the Sips and Toth fractions within one line.
            expression = strrep(expression, '^{\frac{1}{n}}', '^{1/n}');
            lines = split(strrep(expression, '\times ln', '\ln'), '\\');
    end
    equation = strcat('$$', lines, '$$');
    height = 60 + 42 * (numel(lines) - 1);
end
