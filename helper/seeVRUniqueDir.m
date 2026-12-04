function folder = seeVRUniqueDir(root, prefix)
%SEEVRUNIQUEDIR Allocate a short, exclusive directory for one operation.
if nargin < 2, prefix = 'run_'; end
root = seeVRDirectory(root);
if isempty(regexp(prefix,'^[A-Za-z0-9_-]+$','once'))
    error('seeVR:InvalidDirectoryPrefix','Invalid unique directory prefix.');
end
for attempt = 1:5
    token = strrep(char(java.util.UUID.randomUUID()),'-','');
    folder = fullfile(root,[prefix token(1:12)]);
    if java.io.File(folder).mkdir(), return; end
    if ~isfolder(folder)
        error('seeVR:CannotCreateDirectory','Cannot create directory "%s".',folder);
    end
end
error('seeVR:CannotCreateDirectory','Cannot allocate a unique directory in "%s".',root);
end
