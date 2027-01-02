function issues = check_inputs(s,from_fits)
%CHECK_INPUTS Identify the section, field and component to revisit.
    rows = aim.breaklab.settings(s);
    issues = cell(0,4);
    for k = 1:size(rows,1)
        section = rows{k,1};
        label = rows{k,2};
        field = rows{k,3};
        index = rows{k,4};
        value = s.(field)(index);
        if strcmp(field,'ColBed') && index==3 && ~s.CalcMode && ~s.FeedFlowType && isnan(value)
            % Isothermal operation with a specified velocity needs no flow conversion.
            continue
        elseif strcmp(field,'ColBed') && ismember(index,[10 12 17])
            if ~isfinite(value) || value<0
                add(section,label,'Enter a nonnegative value.',0);
            end
        elseif strcmp(field,'NumPar') && index==2
            if ~isfinite(value) || value<1
                add(section,label,'Allow at least one second of output.',0);
            end
        elseif ~isfinite(value) || value<=0
            add(section,label,'Enter a positive value.',0);
        end
    end
    if s.NumPar(1)<2 || s.NumPar(1)~=round(s.NumPar(1))
        add('Numerical settings','Column nodes','Use a whole number of at least two nodes.',0);
    end
    if s.CalcMode && s.ColBed(16)<=s.ColBed(3)
        add('Column geometry','Outer diameter','Enter a value larger than the inner diameter.',0);
    end
    if s.ColBed(9)>=1 || s.ColBed(10)>=1
        add('Adsorbent properties','Porosity','Bed and particle porosity must be below one.',0);
    end
    if any(~isfinite(s.FeedMF) | s.FeedMF<0) || abs(sum(s.FeedMF)-1)>1e-8
        add('Gas components','Feed fractions','Enter nonnegative fractions that sum to one.',0);
    end
    if any(~isfinite(s.InitMF) | s.InitMF<0) || abs(sum(s.InitMF)-1)>1e-8
        add('Initial conditions','Initial fractions','Enter nonnegative fractions that sum to one.',0);
    end
    if any(~isfinite(s.FeedMM) | s.FeedMM<=0)
        add('Gas components','Molar mass','Enter a positive molar mass for each gas.',0);
    end
    if any(~isfinite(s.MTC) | s.MTC<0)
        add('Mass transfer','Mass transfer','Enter a nonnegative coefficient for each adsorbate.',0);
    end
    if nargin>1 && from_fits
        % Check the selected fits after they have been mapped to the bed.
        return
    end
    models = aim.isotherm_models();
    for k = 1:s.CompNum-1
        p = s.IsothermParams(:,k);
        name = s.CompNames{k+1};
        if ~s.MixtureMode && p(1)>2
            add('Adsorption isotherms',name,'Choose SS- or DS-Langmuir, or switch to IAST.',k);
        end
        info = iso_params_parsing(models{p(1)},[]);
        for j = 1:info.num_params
            value = p(j+1);
            param = info.name_params{j};
            if ~isreal(value) || ~isfinite(value)
                add('Adsorption isotherms',name,['Enter a finite real value for ' param '.'],k);
            elseif value<=0 && (startsWith(param,'n') || strcmp(param,'q_sat') || strcmp(param,'b'))
                add('Adsorption isotherms',name,['Enter a positive value for ' param '.'],k);
            elseif value<0 && ~strcmp(param,'theta')
                % Dual-site capacities and affinities, and Quadratic and BET c, may be zero.
                add('Adsorption isotherms',name,['Enter a nonnegative value for ' param '.'],k);
            end
        end
        if s.CalcMode && (~isfinite(p(8)) || ~isfinite(p(9)) || p(9)<=0)
            add('Adsorption isotherms',name,'Enter heat in kJ/mol and a positive reference temperature in K.',k);
        end
    end

    function add(section,field,message,component)
        issues(end+1,:) = {section,field,message,component};
    end
end
