function [params,model,names] = read_bliso(filename)
%READ_BLISO Read the estimates in a single IsoFit or HeatFit parameter file.
    lines = strip(readlines(filename));
    header = find(startsWith(lines,'Isotherm Model:'),1);
    start = find(lines=="Parameters",1);
    if isempty(header) || isempty(start)
        error('AIM:InvalidParameters','Choose a .bliso file exported by IsoFit or HeatFit.')
    end
    model = char(strip(extractAfter(lines(header),':')));
    index = find(strcmp(aim.isotherm_models(),model),1);
    if isempty(index)
        error('AIM:UnsupportedModel','%s is not supported by the mixture solvers.',model)
    end
    info = iso_params_parsing(model,[]);
    params = NaN(9,1);
    params(1) = index;
    ref = find(startsWith(lines,'Reference Temperature:'),1);
    if ~isempty(ref)
        params(9) = str2double(extractAfter(lines(ref),':'));
    end
    rows = lines(start+1:end);
    rows(rows=="" | startsWith(rows,'*')) = [];
    names = {};
    count = 0;
    for k = 1:numel(rows)
        tokens = split(rows(k));
        if numel(tokens) < 2
            error('AIM:InvalidParameters','Check parameter row %d in %s.',k,filename)
        end
        if tokens(1)=="dH"
            params(8) = str2double(tokens(2));
        else
            count = count+1;
            names{count} = char(tokens(1));
            if count <= info.num_params
                params(count+1) = str2double(tokens(2));
            end
        end
    end
    if any(~isfinite(params(2:1+info.num_params)))
        error('AIM:InvalidParameters','Provide all %d finite parameters for %s.',info.num_params,model)
    end
end
