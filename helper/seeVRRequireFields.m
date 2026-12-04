function seeVRRequireFields(opts, names, callerName)
%SEEVRREQUIREFIELDS Validate required explicit option fields.

opts = seeVRInitOpts(opts);
if ischar(names) || isstring(names)
    names = cellstr(names);
end
if nargin < 3 || isempty(callerName)
    callerName = 'seeVR function';
end

missing = names(~cellfun(@(name) ...
    isfield(opts,name) && ~isempty(opts.(name)), names));
if ~isempty(missing)
    error('seeVR:MissingOption', ...
        '%s requires opts.%s.', callerName, strjoin(missing, ', opts.'));
end

end
