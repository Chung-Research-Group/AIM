function [names,units,meanings,formula,height] = heatfit_parameters(model,ui)
%HEATFIT_PARAMETERS Use coefficient counts in the displayed Virial sums.
    scale = '$$\tilde{P}=P\Theta,\quad\Theta=e^{-\frac{\Delta H}{R}(1/T-1/T_{ref})}$$';
    switch model
        case 'Virial'
            if isfield(ui,'num_a')
                a = ui.num_a;
                b = ui.num_b;
                unit = ui.uptake_unit;
            else
                a = ui.NumA.Value;
                b = ui.NumB.Value;
                unit = ui.LoadingUnit.Value;
            end
            names = cellstr([compose("a_%d",(0:a-1)'); compose("b_%d",(0:b-1)')]);
            if isempty(unit)
                unit = 'uptake';
            end
            units = cell(a+b,1);
            units{1} = 'K';
            units{a+1} = '1';
            for i = 1:a-1
                units{i+1} = sprintf('K/(%s)^%d',unit,i);
            end
            for j = 1:b-1
                units{a+j+1} = sprintf('1/(%s)^%d',unit,j);
            end
            meanings = [repmat({'Heat coefficient'},a,1); repmat({'Offset coefficient'},b,1)];
            formula = {sprintf('$$\\ln(P/q)=\\frac{1}{T}\\sum_{i=0}^{%d}a_i q^i+\\sum_{j=0}^{%d}b_j q^j$$',a-1,b-1), ...
                sprintf('$$\\Delta H(q)=R\\sum_{i=0}^{%d}a_i q^i$$',a-1)};
        case 'Heat and multiplier'
            names = {'dH';'Theta'};
            units = {'J/mol';'1'};
            meanings = {'Enthalpy';'Pressure multiplier'};
            formula = {scale};
        otherwise
            [names,units,meanings,formula] = aim.fit.isofit_parameters(model,ui.PressureUnit.Value,ui.LoadingUnit.Value);
            formula = [strrep(formula(:),'P','\tilde{P}'); {scale}];
    end
    height = 60 + 42*(numel(formula)-1);
end
