function folders = paths()
%PATHS Locate AIM resources relative to the source tree.
    src = fileparts(fileparts(mfilename('fullpath')));
    folders.root = fileparts(src);
    folders.logo = fullfile(src,'AIM_logo.png');
    folders.icons = fullfile(src,'icons');
end
