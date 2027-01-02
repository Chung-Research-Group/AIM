function [s,notes] = read_breaklab_config(filename,from_fits)
%READ_BREAKLAB_CONFIG Read the same flattened 9-by-6 array as Input_Params.
    if nargin<2
        from_fits = false;
    end
    notes = {};
    s = readstruct(filename,'FileType','json','ParsingMode','lenient');
    defaults = Default_Input_Parameters();
    if from_fits && isscalar(s)
        % The workflow supplies all adsorbate columns before simulation.
        s.IsothermParams = defaults.IsothermParams;
    end
    if ~isscalar(s) || ~all(isfield(s,fieldnames(defaults)))
        error('AIM:InvalidConfiguration','Select a complete BreakLab JSON configuration.')
    end
    n = s.CompNum;
    validateattributes(n,{'numeric'},{'scalar','integer','>=',2,'<=',5});
    for name = {'CalcMode','MixtureMode','FeedFlowType'}
        validateattributes(s.(name{1}),{'numeric','logical'},{'scalar','binary'});
    end
    % Only trailing entries can be omitted without shifting other settings.
    if isnumeric(s.NumPar) && ismember(numel(s.NumPar),[2 3])
        s.NumPar(end+1:4) = defaults.NumPar(numel(s.NumPar)+1:4);
        notes{end+1} = sprintf(['Using defaults for missing tolerances. ' ...
            'Absolute tolerance %g, relative tolerance %g.'],s.NumPar(3),s.NumPar(4));
    end
    if ~s.CalcMode && isnumeric(s.ColBed) && numel(s.ColBed)>=10 && numel(s.ColBed)<18
        s.ColBed(end+1:18) = NaN;
        notes{end+1} = 'The isothermal simulation does not use the omitted thermal properties.';
    end
    fields = {'FeedGas','ColBed','NumPar','FeedMF','FeedMM','InitMF','MTC','IsothermParams'};
    lengths = [7 18 4 n n n n-1 54];
    for k = 1:numel(fields)
        values = s.(fields{k});
        validateattributes(values,{'numeric'},{'real','numel',lengths(k)},mfilename,fields{k});
        s.(fields{k}) = values(:)';
    end
    s.CompNames = cellstr(s.CompNames(:))';
    if numel(s.CompNames)~=n || any(strlength(strip(string(s.CompNames)))==0) || ...
            numel(unique(lower(string(s.CompNames))))~=n
        error('AIM:ComponentNames','Give each gas a unique, nonempty name.')
    end
    s.IsothermParams = reshape(s.IsothermParams,9,6);
    if ~all(ismember(s.IsothermParams(1,1:n-1),1:numel(aim.isotherm_models())))
        error('AIM:UnsupportedModel','Check the isotherm model number for each adsorbing component.')
    end
end
