function folder = seeVRDirectory(path, create)
%SEEVRDIRECTORY Resolve a directory and optionally create missing parents.
if nargin < 2, create = true; end
if ~(ischar(path) && isrow(path) || isstring(path) && isscalar(path)) || ...
        ismissing(string(path)) || strlength(strtrim(string(path))) == 0
    error('seeVR:InvalidDirectory', 'Expected a nonempty directory path.');
end
folder = char(java.io.File(char(path)).getCanonicalPath());
if isfolder(folder)
    return
end
if ~create
    error('seeVR:MissingDirectory', 'Directory does not exist: %s', folder);
end
[ok, message] = mkdir(folder);
if ~ok || ~isfolder(folder)
    error('seeVR:CannotCreateDirectory', 'Cannot create directory "%s": %s', folder, message);
end
end
