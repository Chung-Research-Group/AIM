function [solver,id,starts] = case_solver(input,auto)
    import aim.api.CaseInput
    CaseInput.fields(input,{}, {'algorithm','weighting','multistart','seed'},'solver')
    [names,multi_starts] = aim.fit.isofit_algorithms();
    solver.algorithm = CaseInput.text(CaseInput.option(input,'algorithm','auto'),'solver.algorithm');
    if strcmp(solver.algorithm,'auto')
        id = 'auto';
        starts = numel(names);
    elseif ismember(solver.algorithm,names)
        id = num2str(find(strcmp(solver.algorithm,names)));
        starts = 1;
    else
        error('AIM:InvalidAlgorithm','Select auto or one of %s.',strjoin(names,', '))
    end
    solver.weighting = CaseInput.text(CaseInput.option(input,'weighting','Uniform'),'solver.weighting');
    if ~ismember(solver.weighting,{'Uniform','Biased'})
        error('AIM:InvalidWeights','Select Uniform or Biased weighting.')
    end
    solver.multistart = CaseInput.option(input,'multistart',false);
    if ~islogical(solver.multistart) || ~isscalar(solver.multistart)
        error('AIM:InvalidMultiStart','Set solver.multistart to true or false.')
    end
    if solver.multistart
        if auto
            error('AIM:InvalidMultiStart','Choose individual models to run MultiStart.')
        end
        solver.seed = CaseInput.number(CaseInput.option(input,'seed',0),'solver.seed');
        if solver.seed < 0 || solver.seed >= 2^32 || fix(solver.seed) ~= solver.seed
            error('AIM:InvalidSeed','Use an integer seed from 0 through 4294967295.')
        end
        starts = starts * multi_starts;
    elseif isfield(input,'seed')
        error('AIM:InvalidSeed','A random seed applies only to MultiStart.')
    end
end
