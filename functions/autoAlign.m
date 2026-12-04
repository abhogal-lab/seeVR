% Copyright (C) Alex A. Bhogal, 2023, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <autoAlign: uses a 2-step GLM to search for optimal alignment between signals >
% This function is inspired by the work presented by Liu et al., (2022) https://doi.org/10.1371/journal.pone.0274220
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
% probe1: input to which fMRI time-series is to be aligned with (usually
% end-tidal CO2 trace
%
% probe2: optional second signal for alignment (usually end-tidal O2 or
% some other concurrently acquired physiological signal)
%
% TS: input time-series for alignment (usually grey matter or whole brain
% fMRI signal
%
% *note all signals should be interpolated to the same timing - i.e. to the
% TR of the fMRI scan. The functional ; resampletoTR.m can be used for this

function [probe1a,probe2a,opts] = autoAlign(probe1,probe2,TS,opts)
if nargin < 4, opts = struct; end
opts = seeVRApplyDefaults(opts,struct('plot_qc',true));
varCheck = min(nargin,3);
switch varCheck
    case 3
        if iscolumn(probe1); else; probe1 = probe1'; end
        if iscolumn(probe2); else; probe2 = probe2'; end
        if iscolumn(TS); else; TS = TS'; end
    case 2
        if iscolumn(probe1); else; probe1 = probe1'; end
        TS = probe2;
        if iscolumn(TS); else; TS = TS'; end
 end

% generate sliding window
regr = [];
for ii=1:length(probe1)-length(TS)
    regr(:,ii) = probe1(ii:ii+length(TS)-1,1);
end


%perform initial regression
regr_coef = zeros([size(regr,2) 2]);
for ii=1:size(regr,2)
    A = regr(:,ii);
    C = [ones([length(A) 1]) A];
    regr_coef(ii,:)= C\TS;
end

[M,I] = max(regr_coef(:,2));

try
    
    newprobe1 = probe1(I-8:I+length(TS)+7,1);
    %interpolate trace and data by a factor 10
    newprobe1 = interp(newprobe1,10);
    TS1 = interp(TS,10);
    
    if varCheck == 3
        newprobe2 = probe2(I-8:I+length(TS)+7,1);
        newprobe2 = interp(newprobe2,10);
    else
        probe2a = []; %return empty variable
    end
    
    %setup new regr using sliding window
    regr = [];
    for ii=1:length(newprobe1)-length(TS1)
        regr(:,ii) = newprobe1(ii:ii+length(TS1)-1,1);
    end
    
    regr_coef = zeros([size(regr,2) 2]);
    for ii=1:size(regr,2)
        A = regr(:,ii);
        C = [ones([length(A) 1]) A];
        regr_coef(ii,:)= C\TS1;
    end
    
    %calculate residuals
    
    SSE = zeros([1 size(regr_coef,1)]); SST = zeros([1 size(regr_coef,1)]);  T = zeros([1 size(regr_coef,1)]);
    
    %predictions
    Y = regr_coef(:,2)*TS1' + regr_coef(:,2);
    %data
    X = repmat(TS1,1,size(regr_coef,1));
    
    for ii=1:size(X,2)
        SSE(1,ii) = (norm(X(:,ii) - Y(ii,:)'))^2;
        SST(1,ii) = (norm(X(:,ii)-mean(X(:,ii))))^2;
    end
    
    R2 = 1 - SSE./SST;
    x = [1:1:length(SSE)];
    %p = polyfit(x,SSE,4);
    
    
    slm = slmengine(double(x),double(SSE),'plot','off','knots',20,'increasing','off', ...
    'leftslope',0,'rightslope',0);  
    f = slmeval(x,slm)
    
    % Evaluate the fitted polynomial p and plot:
    %f = polyval(p,x);

    
    [M,I] = min(f);
    if varCheck == 3
        probe1a = newprobe1(I:I+length(TS1)-1,1);
        probe2a = newprobe2(I:I+length(TS1)-1,1);
        %downsample
        probe1a = downsample(probe1a, 10);
        probe2a = downsample(probe2a, 10);
        TS1 =downsample(TS1, 10);

    else
        probe1a = newprobe1(I:I+length(TS1)-1,1);
        %downsample
        probe1a = downsample(probe1a, 10);
        TS1 = downsample(TS1, 10);

    end
catch
    error('seeVR:AutomaticAlignmentFailed','Automatic alignment failed.');
end
opts.alignment_search_index = I;
if opts.plot_qc
    fig = seeVRQCFigure(opts,'Automatic alignment');
    layout = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
    ax = nexttile(layout);
    plot(ax,x,SSE,'o',x,f,'-');
    legend(ax,{'Measured error','Fitted error'});
    xline(ax,I,'--','Selected');
    xlabel(ax,'Search sample'); ylabel(ax,'Sum of squared error');
    ax = nexttile(layout);
    [time,label] = seeVRQCTime(numel(TS1),opts);
    plot(ax,time,rescale(TS1),'Color',[0.18 0.21 0.24],'DisplayName','Reference');
    hold(ax,'on');
    plot(ax,time,rescale(probe1a),'Color',[0.11 0.42 0.43],'DisplayName','Primary probe');
    if ~isempty(probe2a), plot(ax,time,rescale(probe2a),'DisplayName','Secondary probe'); end
    legend(ax,'Location','best'); xlabel(ax,label); ylabel(ax,'Scaled signal');
    opts = seeVRExportQC(fig,opts,'automatic_trace_alignment');
end

end

