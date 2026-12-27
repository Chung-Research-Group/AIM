function data = breaklab_overview(s)
%BREAKLAB_OVERVIEW Summarize the configuration in the order of the input sections.
    [rows,sections] = breaklab_settings(s);
    models = aim_isotherm_models();
    modes = {'Isothermal','Nonisothermal'};
    methods = {'Extended Langmuir','IAST'};
    data = cell(0,4);
    section = 'Configuration';
    add('Components',s.CompNum,'');
    add('Mixture model',methods{s.MixtureMode+1},'');
    add('Operation',modes{s.CalcMode+1},'');
    add('Feed flow unit',rows{strcmp(rows(:,2),'Feed flow'),5},'');
    add('Carrier gas',s.CompNames{1},'');
    for index = 1:numel(sections)
        section = sections{index};
        switch section
            case 'Gas components'
                for k = 1:s.CompNum
                    gas = s.CompNames{k};
                    add([gas ' feed fraction'],s.FeedMF(k),'1');
                    add([gas ' molar mass'],s.FeedMM(k),'kg/mol');
                end
                add('Total feed fraction',sum(s.FeedMF),'1');
            case 'Adsorption isotherms'
                for k = 1:s.CompNum-1
                    gas = s.CompNames{k+1};
                    add([gas ' model'],models{s.IsothermParams(1,k)},'');
                    params = breaklab_isotherm(s,k);
                    for j = 1:size(params,1)
                        add([gas ' ' params{j,1}],params{j,2},params{j,3});
                    end
                end
            case 'Mass transfer'
                for k = 1:s.CompNum-1
                    add([s.CompNames{k+1} ' coefficient'],s.MTC(k),'1/s');
                end
            case 'Thermal properties'
                if ~s.CalcMode
                    add('Constant temperature',s.FeedGas(1),'K');
                end
            case 'Initial conditions'
                for k = 1:s.CompNum
                    add([s.CompNames{k} ' initial fraction'],s.InitMF(k),'1');
                end
                add('Total initial fraction',sum(s.InitMF),'1');
        end
        for i = find(strcmp(rows(:,1),section))'
            add(rows{i,2},s.(rows{i,3})(rows{i,4}),rows{i,5});
        end
    end

    function add(label,value,unit)
        if isnumeric(value)
            if isnan(value)
                value = 'Missing';
            else
                value = aim_result_text(value);
            end
        end
        data(end+1,:) = {section,label,value,unit};
    end
end
