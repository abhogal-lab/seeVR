function [opts, files] = seeVRNuisanceQC(opts, titleText, stem, original, cleaned, probe, kept, rejected, residual, residualLabel, keptLabels, rejectedLabels)
%SEEVRNUISANCEQC Show the fitted design and its effect on the ROI mean.
files = struct;
if nargin < 11, keptLabels = {}; end
if nargin < 12, rejectedLabels = {}; end
if isfield(opts,'plot_qc') && ~opts.plot_qc, return; end
[time, timeLabel] = seeVRQCTime(numel(original),opts);
fig = seeVRQCFigure(opts,titleText,[920 720]);
tiles = tiledlayout(fig,4+~isempty(rejected),1,'TileSpacing','compact','Padding','compact');
title(tiles,titleText,'FontWeight','bold');
axesHandles = nexttile(tiles);
plot(axesHandles,time,original,'Color',[0.18 0.21 0.24],'LineWidth',1.6,'DisplayName','Original');
hold(axesHandles,'on');
plot(axesHandles,time,cleaned,'--','Color',[0.11 0.42 0.43],'LineWidth',1.7,'DisplayName','Cleaned');
title(axesHandles,'Mean signal in analysis mask');
ylabel(axesHandles,'Signal');
legend(axesHandles,'Location','best','Box','off');
axesHandles(end+1) = regressors(nexttile(tiles),time,probe,'Protected probes',[0.11 0.42 0.43],{});
axesHandles(end+1) = regressors(nexttile(tiles),time,kept,'Nuisance regressors used',[0.21 0.33 0.45],keptLabels);
if ~isempty(rejected)
    axesHandles(end+1) = regressors(nexttile(tiles),time,rejected,'Rejected nuisance regressors',[0.70 0.40 0.11],rejectedLabels);
end
ax = nexttile(tiles);
plot(ax,time,residual,'Color',[0.70 0.40 0.11],'LineWidth',1.6);
title(ax,residualLabel);
ylabel(ax,'Signal');
xlabel(ax,timeLabel);
axesHandles(end+1) = ax;
linkaxes(axesHandles,'x');
if isempty(findobj(axesHandles,'Type','image'))
    seeVRTightXLimits(axesHandles);
elseif numel(time) > 1
    xlim(axesHandles(1),[time(1) time(end)]);
end
[opts,files] = seeVRExportQC(fig,opts,stem);
end

function ax = regressors(ax,time,matrix,name,color,labels)
if isempty(labels), labels = cellstr("Column " + (1:size(matrix,2))); end
if isempty(matrix)
    text(ax,0.5,0.5,'None','Units','normalized','HorizontalAlignment','center');
    axis(ax,'off');
elseif size(matrix,2) > 5
    scale = std(matrix,0,1);
    scale(scale == 0) = 1;
    imagesc(ax,time,1:size(matrix,2),((matrix-mean(matrix,1))./scale).');
    ramp = linspace(0,1,128).';
    neutral = [0.97 0.97 0.97];
    colormap(ax,[color + ramp.*(neutral-color); neutral + ramp.*([0.58 0.31 0.10]-neutral)]);
    bar = colorbar(ax);
    bar.Label.String = 'Within-regressor z score';
    set(ax,'CLim',[-3 3]);
    ylabel(ax,'Regressor');
    if numel(labels) <= 10, yticks(ax,1:numel(labels)); yticklabels(ax,labels); end
else
    hold(ax,'on');
    styles = {'-','--',':','-.','-'};
    for k = 1:size(matrix,2)
        plot(ax,time,matrix(:,k),'Color',color,'LineStyle',styles{k}, ...
            'LineWidth',1.3,'DisplayName',labels{k});
    end
    if size(matrix,2) > 1, legend(ax,'Location','best','Box','off'); end
    ylabel(ax,'Signal');
end
title(ax,name);
end
