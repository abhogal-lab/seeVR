% Copyright (C) Alex A. Bhogal, 2021, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <filtRegressor: correlates a series of regressors with a reference signal >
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
%
% *************************************************************************
% This function correlates a series of nuisance regressors (typically
% motion parameters derived from realignment) with the input probe. Based
% on the correlation threshold (opts.motioncorr, nuisance regressors are
% seperated.
%
% nuisance: an array of nuisance regressors (i.e. motion and derivatives,
% HR, respiratory etc.)
%
% probe: timeseries to which nuisance parameters are correlated
%
% opts: options structure containing required variables for this specific
% function; i.e. opts.motioncorr
%
% innuisance: regressors having a correlation lower than the threshold
%
% outnuisance: regressors having a correlation higher than the threshold
function [innuisance, outnuisance, opts] = filtRegressor(nuisance, probe, opts)
if nargin < 3, opts = struct(); end
opts = seeVRInitOpts(opts);

opts = seeVRApplyDefaults(opts,struct('motioncorr',0.3,'plot_nuisance_selection',true));
validateattributes(opts.motioncorr,{'numeric'},{'scalar','real','finite','>=',0,'<=',1});

if isempty(nuisance)
    innuisance = nuisance;
    outnuisance = nuisance;
    opts.nuisance_kept = [];
    opts.nuisance_rejected = [];
    return
end
if isvector(nuisance), nuisance = nuisance(:); end
if isvector(probe) && ~isempty(probe)
    nuisance = seeVRTimeRows(nuisance,numel(probe),'nuisance');
end
probe = seeVRTimeRows(probe,size(nuisance,1),'probe');
varying = any(nuisance ~= nuisance(1,:),1);
protected = any(probe ~= probe(1,:),1);
rejected = ~varying;
if any(varying) && any(protected)
    correlations = abs(corr(probe(:,protected),nuisance(:,varying)));
    rejected(varying) = any(correlations >= opts.motioncorr,1);
end
opts.nuisance_kept = find(~rejected);
opts.nuisance_rejected = find(rejected);
innuisance = nuisance(:,~rejected);
outnuisance = nuisance(:,rejected);

if opts.plot_nuisance_selection && (~isfield(opts,'plot_qc') || opts.plot_qc)
    fig = seeVRQCFigure(opts,'Nuisance selection');
    layout = tiledlayout(fig,3,1,'TileSpacing','compact','Padding','compact');
    [time,label] = seeVRQCTime(size(nuisance,1),opts);
    sets = {probe,innuisance,outnuisance};
    names = {'Protected probes','Accepted nuisance','Rejected nuisance'};
    for k = 1:3
        ax = nexttile(layout);
        if isempty(sets{k})
            text(ax,0.5,0.5,'None','Units','normalized','HorizontalAlignment','center');
            axis(ax,'off');
        else
            plot(ax,time,sets{k},'LineWidth',1.25);
        end
        title(ax,names{k});
    end
    xlabel(layout,label);
    opts = seeVRExportQC(fig,opts,'nuisance_selection');
end
end
