function path = case_path(filename, root)
%CASE_PATH Resolve existing file links before checking the study directory.
    if nargin == 2
        if startsWith(filename,{'/','\'}) || contains(filename,':') || ...
                any(strcmp(strsplit(filename,{'/','\'}),'..'))
            error('AIM:InvalidPath','Supply a path relative to the study folder.')
        end
        filename = fullfile(root,filename);
    elseif ~java.io.File(filename).isAbsolute()
        % MATLAB can change folders independently of the Java working directory.
        filename = fullfile(pwd,filename);
    end
    if ~isfile(filename) && ~isfolder(filename)
        error('AIM:MissingFile','Cannot find %s.',filename)
    end
    try
        path = java.io.File(filename).toPath();
        path = char(path.toRealPath(javaArray('java.nio.file.LinkOption',0)));
    catch
        error('AIM:InvalidPath','Check the path and read access for %s.',filename)
    end
    if nargin == 2 && ~startsWith(path,fullfile(root,filesep),'IgnoreCase',ispc)
        error('AIM:InvalidPath','The path must stay inside the study folder.')
    end
end
