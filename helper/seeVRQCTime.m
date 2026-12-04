function [time, label] = seeVRQCTime(frames, opts)
%SEEVRQCTIME Label traces using physical time when available.
time = 1:frames;
label = 'Volume';
if isfield(opts,'TR') && isnumeric(opts.TR) && isscalar(opts.TR) && ...
        isfinite(opts.TR) && opts.TR > 0
    time = (0:frames-1) * opts.TR;
    label = 'Time (s)';
end
end
