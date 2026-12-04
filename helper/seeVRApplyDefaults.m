function opts = seeVRApplyDefaults(opts, defaults)
%SEEVRAPPLYDEFAULTS Add missing or empty option fields.
%
%   opts = seeVRApplyDefaults(opts, defaults)
%
% Existing non-empty fields always win.  Defaults should be a scalar
% struct whose fields belong to the calling function.

opts = seeVRInitOpts(opts);

if ~isstruct(defaults) || ~isscalar(defaults)
    error('seeVR:InvalidDefaults', ...
        'defaults must be a scalar structure.');
end

names = fieldnames(defaults);
for k = 1:numel(names)
    name = names{k};
    if ~isfield(opts, name) || isempty(opts.(name))
        opts.(name) = defaults.(name);
    end
end

end
