% Copyright (C) Alex A. Bhogal, 2021, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <resampleEndtidalBreathing: resampled breathing data to the time-step defined by TR >
% 
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
% 
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
% 
% You should have received a copy of the GNU General Public License
% along with this program.  If not, see <https://www.gnu.org/licenses/>. 

function [xi,yi,yyi,xi1,yi1,yyi1,rri,opts] = resampleEndtidalBreathing(MRTimes,PCO2mmHg,PO2mmHg,MRTimes1,PCO2mmHg1,PO2mmHg1,MRTimes3,RR,Event,opts)
% This function resamples the end tidal values for gen4 respiract systems.
% extra defines the amount of extra time points before start and end of the
% sequence; there is also an option to remove outliers for breath hold data
% and normal data.
%
% Outputs:
%   xi    = resampled time vector for end-tidal traces
%   yi    = resampled end-tidal CO2
%   yyi   = resampled end-tidal O2
%   xi1   = resampled time vector for RGM traces
%   yi1   = resampled measured RGM CO2
%   yyi1  = resampled measured RGM O2
%   rri   = resampled respiration rate

%% Ensure column vectors
if nargin < 10, opts = struct(); end
opts = seeVRInitOpts(opts);

opts = seeVRApplyDefaults(opts,struct('remOUT',false,'remOUTbh',false, ...
    'remOUTmethod','median','plot_qc',true));
seeVRRequireFields(opts,'TR',mfilename);

MRTimes = MRTimes(:);
MRTimes1 = MRTimes1(:);
PCO2mmHg = PCO2mmHg(:);
PO2mmHg = PO2mmHg(:);
PCO2mmHg1 = PCO2mmHg1(:);
PO2mmHg1 = PO2mmHg1(:);
RR = RR(:);
if numel(MRTimes) ~= numel(PCO2mmHg) || numel(MRTimes) ~= numel(PO2mmHg) || ...
        numel(MRTimes) ~= numel(RR) || numel(MRTimes1) ~= numel(PCO2mmHg1) || ...
        numel(MRTimes1) ~= numel(PO2mmHg1) || isempty(MRTimes) || isempty(MRTimes1)
    error('seeVR:GasChannelLength','Timestamps must match their gas and respiration channels.');
end

% Some recorders write adjacent waveform rows out of chronological order.
reorderedPairs = nnz(diff(MRTimes1) < 0);
[MRTimes1,order] = sort(MRTimes1);
PCO2mmHg1 = PCO2mmHg1(order);
PO2mmHg1 = PO2mmHg1(order);

% Hold measured endpoint values only where the waveform extends beyond them.
nMRTimes = MRTimes;
endtidal = [PCO2mmHg,PO2mmHg,RR];
if MRTimes1(1) < MRTimes(1)
    nMRTimes = [MRTimes1(1);nMRTimes];
    endtidal = [endtidal(1,:);endtidal];
end
if MRTimes1(end) > MRTimes(end)
    nMRTimes = [nMRTimes;MRTimes1(end)];
    endtidal = [endtidal;endtidal(end,:)];
end

removed = false(size(endtidal,1),2);
if opts.remOUT
    flagged = isoutlier(endtidal(:,1),opts.remOUTmethod);
    removed(:,2) = flagged;
    removed(:,1) = flagged;
    if opts.remOUTbh
        baselineFrames = max(1,round(0.10*size(endtidal,1)));
        baseline = mean(endtidal(1:baselineFrames,1));
        removed(:,1) = flagged & endtidal(:,1) < baseline;
    end
    for channel = 1:2
        values = endtidal(:,channel);
        values(removed(:,channel)) = NaN;
        endtidal(:,channel) = inpaint_nans(values);
    end
end

[xi,yi] = resampletoTR(opts.TR,nMRTimes,endtidal(:,1));
[~,yyi] = resampletoTR(opts.TR,nMRTimes,endtidal(:,2));
[~,rri] = resampletoTR(opts.TR,nMRTimes,endtidal(:,3));
[xi1,yi1] = resampletoTR(opts.TR,MRTimes1,PCO2mmHg1);
[~,yyi1] = resampletoTR(opts.TR,MRTimes1,PO2mmHg1);
opts.gas_resampling = struct('sample_interval_seconds',opts.TR, ...
    'endtidal_start_seconds',nMRTimes(1),'endtidal_samples',numel(xi), ...
    'waveform_start_seconds',MRTimes1(1),'waveform_samples',numel(xi1), ...
    'waveform_reordered_pairs',reorderedPairs, ...
    'removed_co2',find(removed(:,1)),'removed_o2',find(removed(:,2)), ...
    'event_times',MRTimes3,'events',{cellstr(string(Event))});

if opts.plot_qc
    origin = min(nMRTimes(1),MRTimes1(1));
    fig = seeVRQCFigure(opts,'Respiratory trace resampling',[1030 620]);
    layout = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
    originals = {PCO2mmHg,PO2mmHg};
    waveform = {PCO2mmHg1,PO2mmHg1};
    sampled = {yi,yyi};
    names = {'CO₂','O₂'};
    axesHandles = gobjects(2,2);
    for channel = 1:2
        ax = nexttile(layout,(channel-1)*2+1);
        axesHandles(channel,1) = ax;
        hold(ax,'on');
        plot(ax,xi+nMRTimes(1)-origin,sampled{channel},'Color',[0.11 0.42 0.43], ...
            'LineWidth',1.7,'DisplayName','Resampled');
        scatter(ax,MRTimes-origin,originals{channel},18,[0.18 0.21 0.24], ...
            'DisplayName','Measured');
        if any(removed(:,channel))
            points = nMRTimes(removed(:,channel));
            raw = interp1(MRTimes,originals{channel},points,'nearest','extrap');
            scatter(ax,points-origin,raw,28,[0.70 0.40 0.11],'x','DisplayName','Replaced');
        end
        title(ax,[names{channel} ' end-tidal pressure']);
        ylabel(ax,'Pressure (mmHg)');
        legend(ax,'Location','best');
        ax = nexttile(layout,(channel-1)*2+2);
        axesHandles(channel,2) = ax;
        plot(ax,MRTimes1-origin,scaleTraceToReferenceRange(waveform{channel},originals{channel}), ...
            'Color',[0.23 0.33 0.43],'LineWidth',1.15);
        title(ax,[names{channel} ' breathing waveform']);
        ylabel(ax,'Display scale');
    end
    for column = 1:2
        linkedAxes = axesHandles(:,column);
        linkaxes(linkedAxes,'x');
        seeVRTightXLimits(linkedAxes);
    end
    xlabel(layout,'Time from recorded start (s)');
    opts = seeVRExportQC(fig,opts,'respiract_resampling_diagnostic');
end
end

function yScaled = scaleTraceToReferenceRange(yRaw, yRef)

% Scale yRaw into the y-range of yRef for visualization only.
% This preserves waveform shape but discards the original RGM y-units.

yRaw = yRaw(:);
yRef = yRef(:);

validRaw = isfinite(yRaw);
validRef = isfinite(yRef);

yScaled = yRaw;

if sum(validRaw) < 2 || sum(validRef) < 2
    return;
end

rawMin = prctile(yRaw(validRaw),1);
rawMax = prctile(yRaw(validRaw),99);

refMin = min(yRef(validRef));
refMax = max(yRef(validRef));

% Add small margins so waveform does not sit exactly on the plot borders
refRange = refMax - refMin;
refMin = refMin - 0.05 * refRange;
refMax = refMax + 0.05 * refRange;

if rawMax == rawMin || refMax == refMin
    yScaled(validRaw) = mean([refMin refMax]);
else
    yScaled(validRaw) = (yRaw(validRaw) - rawMin) ./ (rawMax - rawMin);
    yScaled(validRaw) = yScaled(validRaw) .* (refMax - refMin) + refMin;
end

end
