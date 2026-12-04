% Copyright (C) Alex A. Bhogal, 2021, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <loadRAMRgen3: imports GEN3 RespirAct data >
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
% This functions loads respiract endtidal traces from 3rd generation respiract
% system.
%
% opts.seqpath: sequence path pointing to saved GEN3 respiratory data
%
% opts.TR: TR of MRI data - traces are resampled to match
%
% opts.dyn: number of datapoints in MRI timeseries data
%
% corrvec_CO2: the temporally resampled (to opts.TR) end-expired CO2 traces
%
% corrvec_O2: the temporally resampled (to opts.TR) end-expired O2 traces
function [corrvec_CO2, corrvec_O2, opts] = loadRAMRgen3(opts)
if nargin < 1, opts = struct(); end
opts = seeVRApplyDefaults(opts,struct('plot_qc',true));
seeVRRequireFields(opts,{'seqpath','TR','dyn'},mfilename);
opts.seqpath = seeVRDirectory(opts.seqpath,false);
[breaths,corrvec_CO2,corrvec_O2] = resampleGEN3(opts.seqpath,opts.TR,opts.dyn,1);
if opts.plot_qc
    files = dir(fullfile(opts.seqpath,'*raw*'));
    files = files(~[files.isdir]);
    if numel(files) ~= 1
        error('seeVR:GasInput','Expected one raw trace file in %s.',opts.seqpath);
    end
    raw = importRAW(fullfile(files.folder,files.name));
    fig = seeVRQCFigure(opts,'Measured and end-tidal gas traces');
    layout = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
    for k=1:2
        ax = nexttile(layout);
        plot(ax,raw{:,1},raw{:,k+3},'Color',[0.33 0.39 0.43],'LineWidth',1.2);
        hold(ax,'on');
        scatter(ax,breaths.data(:,1),breaths.data(:,k+1),14,[0.11 0.42 0.43],'filled');
        if k == 1, ylabel(ax,'CO₂'); else, ylabel(ax,'O₂'); end
    end
    xlabel(layout,'Source time');
    opts = seeVRExportQC(fig,opts,'endtidal_data');
end
end
