function cleanup = seeVRSuppressWarnings(varargin)
%SEEVRSUPPRESSWARNINGS Temporarily suppress warnings in one function call.
%
%   cleanup = seeVRSuppressWarnings()
%   cleanup = seeVRSuppressWarnings(id1, id2, ...)
%
% The returned onCleanup restores the caller's warning configuration when
% it goes out of scope.  Keeping it in a local variable prevents seeVR
% functions from permanently changing the MATLAB session.

state = warning;
cleanup = onCleanup(@() warning(state));

if isempty(varargin)
    warning('off');
else
    for k = 1:numel(varargin)
        warning('off', varargin{k});
    end
end

end
