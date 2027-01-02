classdef CaseInput < handle
    %CASEINPUT Shared request checks and the case field being reviewed.
    properties
        field = 'request'
    end
    methods (Static)
        function fields(input,required,optional,field)
            if ~isstruct(input) || ~isscalar(input)
                error('AIM:InvalidCase','Supply one object for %s.',field)
            end
            missing = setdiff(required,fieldnames(input));
            unknown = setdiff(fieldnames(input),[required optional]);
            if ~isempty(missing)
                error('AIM:MissingField','Supply %s.%s.',field,missing{1})
            elseif ~isempty(unknown)
                error('AIM:UnknownField','Remove the unknown field %s.%s.',field,unknown{1})
            end
        end

        function value = option(input,name,default)
            value = default;
            if isfield(input,name)
                value = input.(name);
            end
        end

        function value = text(value,name)
            if ~(ischar(value) && isrow(value) || isstring(value) && isscalar(value) && ~ismissing(value)) ...
                    || strlength(strip(value)) == 0
                error('AIM:InvalidText','Supply one nonempty text value for %s.',name)
            end
            value = char(value);
        end

        function value = number(value,name)
            if ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ~isfinite(value)
                error('AIM:InvalidNumber','Supply a finite real number for %s.',name)
            end
            value = double(value);
        end

        function values = choices(input,allowed,field)
            if ischar(input) || isstring(input)
                input = cellstr(input);
            end
            if ~iscell(input) || isempty(input) || ~isvector(input)
                error('AIM:InvalidList','Supply one or more %s.',field)
            end
            values = reshape(input,1,[]);
            for i = 1:numel(values)
                values{i} = aim.api.CaseInput.text(values{i},field);
                if ~ismember(values{i},allowed) || ismember(values{i},values(1:i-1))
                    error('AIM:InvalidChoice','Unknown or repeated %s entry "%s". Choose from %s.', ...
                        field,values{i},strjoin(allowed,', '))
                end
            end
        end

        function name = component_name(value)
            name = strtrim(aim.api.CaseInput.text(value,'name'));
            if isempty(name) || ~isempty(regexp(name,'^[=+@-]|[,\t\r\n"]','once'))
                error('AIM:InvalidName','Use a component name suitable for a CSV heading.')
            end
        end

        function value = fraction(value)
            value = aim.api.CaseInput.number(value,'feed_fraction');
            if value < 0
                error('AIM:InvalidFraction','Feed fractions must be nonnegative.')
            end
        end

        function value = positive(value,name)
            value = aim.api.CaseInput.number(value,name);
            if value <= 0
                error('AIM:InvalidNumber','%s must be positive.',name)
            end
        end

        function value = count(value,name)
            value = aim.api.CaseInput.positive(value,name);
            if value ~= fix(value)
                error('AIM:InvalidNumber','%s must be a whole number.',name)
            end
        end

        function outputs = outputs(request,allowed)
            selected = aim.api.CaseInput.option(request,'outputs',allowed);
            outputs = aim.api.CaseInput.choices(selected,allowed,'outputs');
        end
    end
end
