function [detrended, opts] = detrendHRF(data, breakPT, opts)
if nargin < 3, opts = struct(); end
opts = seeVRInitOpts(opts);
validateattributes(breakPT,{'numeric'},{'vector','numel',2,'integer','finite','positive'});
frames = size(data,2);
if breakPT(1) > breakPT(2) || breakPT(2) > frames || frames-(diff(breakPT)+1) < 2
    error('seeVR:InvalidDetrendRange','The excluded range must leave at least two fit samples.');
end
detrended = zeros(size(data));

xdata = [1:1:size(data,2)];
xData = xdata';
xData(breakPT(1):breakPT(2)) = [];
for ii=1:size(data,1)
input = data(ii,:)';
input(breakPT(1):breakPT(2)) = [];


%ft = fittype( 'poly1' );
%options = fitoptions( ft );

%[fitresult, ~] = fit( xData, input, ft, options );


%detrended(ii,:) = data(ii,:) - feval(fitresult,xdata)';
P = polyfit(xData,input,1);
yfit = P(1)*xdata+P(2);
detrended(ii,:) = data(ii,:) - yfit;
end
if isfield(opts,'verbose') && opts.verbose && (~isfield(opts,'plot_qc') || opts.plot_qc)
    [time,label] = seeVRQCTime(size(data,2),opts);
    fig = seeVRQCFigure(opts,'Detrending');
    layout = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
    ax1 = nexttile(layout);
    plot(ax1,time,data.','LineWidth',1.25);
    title(ax1,'Original signals'); ylabel(ax1,'Signal');
    ax2 = nexttile(layout);
    plot(ax2,time,detrended.','LineWidth',1.25);
    title(ax2,'Detrended signals'); ylabel(ax2,'Signal'); xlabel(ax2,label);
    linkaxes([ax1 ax2],'x');
    seeVRTightXLimits([ax1 ax2]);
    opts = seeVRExportQC(fig,opts,'detrend_hrf');
end
end
