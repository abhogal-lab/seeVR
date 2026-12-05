function seeVRTightXLimits(axesHandles)
%SEEVRTIGHTXLIMITS Use the span of finite samples across the supplied axes.
traces = findobj(axesHandles,'Type','line','-or','Type','scatter');
limits = [Inf -Inf];
for trace = reshape(traces,1,[])
    x = trace.XData(:);
    y = trace.YData(:);
    if strcmp(trace.Visible,'on') && isnumeric(x) && isnumeric(y)
        x = double(x(isfinite(x) & isfinite(y)));
        if ~isempty(x)
            limits = [min(limits(1),min(x)) max(limits(2),max(x))];
        end
    end
end
if limits(1) == limits(2)
    limits = limits + [-0.5 0.5];
end
if limits(1) < limits(2)
    set(axesHandles,'XLim',limits);
end
end
