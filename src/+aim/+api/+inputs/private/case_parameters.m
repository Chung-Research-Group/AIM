function [candidates,options,notes] = case_parameters(models,options,meta,edits)
    import aim.api.CaseInput
    notes = cell(2,numel(models));
    if isstruct(edits)
        edits = num2cell(edits);
    end
    if ~iscell(edits)
        error('AIM:InvalidParameters','Supply an array of named parameter settings.')
    end
    candidates = struct('name',models,'names',[],'units',[],'skip_reason','');
    for i = 1:numel(models)
        if ismember(models{i},{'Virial','Heat and multiplier'})
            [names,units] = aim.fit.heatfit_parameters(models{i},meta);
        else
            [names,units] = aim.fit.isofit_parameters(models{i},meta.pressure_unit,meta.uptake_unit);
        end
        candidates(i).names = names;
        candidates(i).units = units;
    end
    used = cell(1,numel(edits));
    for k = 1:numel(edits)
        edit = edits{k};
        fields = {'guess','lower','upper'};
        CaseInput.fields(edit,{'model','name'},fields,'parameters')
        model = CaseInput.text(edit.model,'parameters.model');
        name = CaseInput.text(edit.name,'parameters.name');
        key = [model '.' name];
        i = find(strcmp(models,model));
        if isempty(i) || ~ismember(name,candidates(i).names) || any(strcmp(key,used))
            error('AIM:InvalidParameters','Check the model, parameter name or duplicate entry for %s.',key)
        end
        used{k} = key;
        j = strcmp(candidates(i).names,name);
        for n = 1:numel(fields)
            if isfield(edit,fields{n})
                options{i}(j,n) = CaseInput.number(edit.(fields{n}),key);
            end
        end
        row = options{i}(j,:);
        if numel(fieldnames(edit)) == 2 || row(2) >= row(3) || row(1) < row(2) || row(1) > row(3)
            error('AIM:InvalidBounds','Set a guess within distinct, ordered bounds for %s.',key)
        end
    end
    for i = 1:numel(models)
        values = options{i};
        if any(~isfinite(values(:,1))) || any(isnan(values),'all') || ~isreal(values)
            error('AIM:InvalidGuess','Check the data or specify finite guesses for %s.',models{i})
        end
        if any(values(:,1) < values(:,2) | values(:,1) > values(:,3))
            notes{1,i} = [models{i} ' has a default guess outside its bounds. The solver may adjust it.'];
        end
        if meta.observations <= size(values,1) && ~strcmp(models{i},'Heat and multiplier')
            notes{2,i} = [models{i} ' has no residual degrees of freedom for confidence limits.'];
        end
        candidates(i).guess = values(:,1);
        candidates(i).lower = values(:,2);
        candidates(i).upper = values(:,3);
    end
    notes = reshape(notes(~cellfun(@isempty,notes)),1,[]);
    if isempty(meta.pressure_unit)
        notes{end+1} = 'Pressure unit is unspecified. Check that all pressures use the same scale.';
    end
    if isempty(meta.uptake_unit)
        notes{end+1} = 'Uptake unit is unspecified. Check that all loadings use the same scale.';
    end
    if isfield(meta,'series')
        meta = meta.series(1);
    end
    if strcmp(meta.columns,'P,q,error')
        notes{end+1} = 'The error column was checked. Only pressure and uptake enter the fit and its weights.';
    end
end
