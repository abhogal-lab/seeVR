function [range, requested, interactive] = seeVRFrameRange(data, mask, range, titleText, clipEnd, opts)
%SEEVRFRAMERANGE Resolve an inclusive frame range from input or selection.
interactive = isempty(range);
if interactive && isfield(opts,'interactive') && ~opts.interactive
    error('seeVR:MissingFrameRange','Supply a frame range for this batch call.');
end
if interactive
    fig = figure;
    cleanup = onCleanup(@() closeIfOpen(fig)); %#ok<NASGU>
    plot(meanTimeseries(data,mask));
    seeVRTightXLimits(gca);
    title(titleText);
    [range,~] = ginput(2);
    if numel(range) ~= 2
        error('seeVR:SelectionCancelled', 'Frame selection was cancelled.');
    end
    range = round(range);
end
if ~isnumeric(range) || ~isreal(range) || numel(range) ~= 2 || ...
        any(~isfinite(range(:))) || any(range(:) ~= fix(range(:)))
    error('seeVR:InvalidFrameRange', 'Supply two finite integer frame indices.');
end
requested = reshape(range,1,2);
range = requested;
frames = size(data,ndims(data));
if clipEnd
    range(2) = min(range(2), frames);
end
if range(1) < 1 || range(2) < range(1) || range(2) > frames
    error('seeVR:InvalidFrameRange', 'Frame range must select frames from 1 to %d.', frames);
end
end

function closeIfOpen(fig)
if isgraphics(fig), delete(fig); end
end
