function s = read_breaklab_config(filename)
%READ_BREAKLAB_CONFIG Read the same flattened 9-by-6 array as Input_Params.
    s = readstruct(filename,'FileType','json','ParsingMode','lenient');
    if ~isscalar(s) || ~all(isfield(s,fieldnames(Default_Input_Parameters())))
        error('AIM:InvalidConfiguration','Select a complete BreakLab JSON configuration.')
    end
    n = s.CompNum;
    validateattributes(n,{'numeric'},{'scalar','integer','>=',2,'<=',5});
    for name = {'CalcMode','MixtureMode','FeedFlowType'}
        validateattributes(s.(name{1}),{'numeric','logical'},{'scalar','binary'});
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
