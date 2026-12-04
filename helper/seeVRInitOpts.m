function opts = seeVRInitOpts(opts)
%SEEVRINITOPTS Normalize the explicit seeVR options input.
%
%   opts = seeVRInitOpts()
%   opts = seeVRInitOpts(opts)
%
% seeVR functions use an ordinary value struct for configuration and
% metadata.  This helper provides one consistent entry point and prevents
% accidental reliance on variables in the base or global workspace.

if nargin == 0 || isempty(opts)
    opts = struct();
elseif ~isstruct(opts) || ~isscalar(opts)
    error('seeVR:InvalidOptions', ...
        'opts must be empty or a scalar structure.');
end

end
