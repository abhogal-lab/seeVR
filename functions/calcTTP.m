function [ttp_map, opts] = calcTTP(data, probe, mask, opts)
if nargin < 4, opts = struct(); end
opts = seeVRApplyDefaults(opts,struct('plot_qc',true));

seeVRRequireFields(opts,'TR',mfilename);
validateattributes(opts.TR,{'numeric'},{'scalar','finite','positive'});
validateattributes(probe,{'numeric'},{'vector','real','finite','nonempty'});
if numel(probe) < 3 || range(probe) == 0
    error('seeVR:NoTracePeaks','The probe must contain a usable onset and offset.');
end
probe = rescale(probe(:).');
gradientProbe = rescale(gradient(probe),-1,1);
[~,rising] = findpeaks(gradientProbe,'MinPeakHeight',0.4,'NPeaks',1);
[~,falling] = findpeaks(-gradientProbe,'MinPeakHeight',0.4);
if isempty(rising)
    error('seeVR:NoTraceOnset','No usable positive peak in the probe derivative.');
end
falling = falling(find(falling > rising,1));
if isempty(falling)
    error('seeVR:NoTraceOffset','No usable negative peak after probe onset.');
end
threshold = max(gradientProbe)*0.1;
search = max(1,rising-15):rising;
first = find(gradientProbe(search) > threshold,1);
if isempty(first)
    error('seeVR:NoTraceOnset','No usable onset threshold crossing.');
end
onset = max(1,search(first)-1);
window = onset:min(numel(probe),falling+10);
if ismatrix(data)
    coordinates = find(mask(:));
    voxels = double(data);
else
    [voxels,coordinates] = grabTimeseries(double(data),mask,'finite');
end
if size(voxels,1) ~= numel(coordinates) || size(voxels,2) ~= numel(probe)
    error('seeVR:TraceDataSize','Data rows must match masked voxels and data columns must match the probe.');
end
times = zeros(numel(coordinates),1);
parfor k = 1:numel(coordinates)
    [~,peak] = max(interp(voxels(k,window),10));
    times(k) = (peak/10)*opts.TR;
end
ttp_map = zeros(size(mask));
ttp_map(coordinates) = times;
opts.ttp_onset = onset;
opts.ttp_offset = falling;
opts.ttp_window = [window(1),window(end)];

if opts.plot_qc
    [time,label] = seeVRQCTime(numel(probe),opts);
    fig = seeVRQCFigure(opts,'Time-to-peak search');
    layout = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
    ax1 = nexttile(layout);
    plot(ax1,time,probe,'Color',[0.18 0.21 0.24],'LineWidth',1.6);
    ylabel(ax1,'Probe (scaled)');
    ax2 = nexttile(layout);
    plot(ax2,time,gradientProbe,'Color',[0.11 0.42 0.43],'LineWidth',1.6);
    xline(ax2,time(onset),'--','Onset');
    xline(ax2,time(falling),'--','Offset');
    ylabel(ax2,'Derivative (scaled)');
    xlabel(ax2,label);
    linkaxes([ax1 ax2],'x');
    seeVRTightXLimits([ax1 ax2]);
    opts = seeVRExportQC(fig,opts,'time_to_peak');
end
end
