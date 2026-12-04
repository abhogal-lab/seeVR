% Copyright (C) Alex A. Bhogal, 2021, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <remLV: removes unwanted signals from large vessels or CSF >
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
% remLV function uses the inverse tSNR (tNSR) to isolate bright signals associated
% with large draining veins. These voxels are removed from the original
% mask and returned for further processing: 1/tSD, tSD, tSNR, tNSR are
% saved
%
% data: input timeseries data (i.e. 4D BOLD MRI dataset)
%
% mask: binary mask defining voxels of interest
%
% opts: options structure containing required variables for this specific
% function; i.e. opts.LVpercentile OR opts.LVthresh, opts.headers.map, opts.resultsdir
%
% mmask: this is the modified mask where voxels above the specified
% threshold have been removed
function [mmask, opts] = remLV(data,mask,opts)
if nargin < 3, opts = struct(); end
opts = seeVRInitOpts(opts);
if isfield(opts,'record_run') && opts.record_run
    [mmask, opts] = seeVRRecordAnalysis(mfilename,{data,mask},opts);
    return
end

data = double(data);
mask = isfinite(mask) & mask ~= 0;
if ndims(data) == 3 && ismatrix(mask)
    data = reshape(data,size(data,1),size(data,2),1,size(data,3));
end
if ~isequal([size(mask,1),size(mask,2),size(mask,3)], ...
        [size(data,1),size(data,2),size(data,3)])
    error('seeVR:MaskSize','Mask size must match the spatial dimensions of the data.');
end
seeVRRequireFields(opts,'info',mfilename);
seeVRRequireFields(opts.info,{'map','mask'},mfilename);
[voxel_ts,coordinates] = grabTimeseries(data,mask,'finite');
SD = std(voxel_ts,0,2);
MN = mean(voxel_ts,2);
valid = SD > 0 & MN ~= 0 & isfinite(SD) & isfinite(MN);
if ~any(valid)
    error('seeVR:EmptyMask','Mask contains no finite time series with nonzero mean and variance.');
end

SDm = zeros(size(mask));
SDm(mask) = NaN;
SDm(coordinates) = SD;
tSNR = zeros(size(mask));
SDinv = tSNR;
tNSR = tSNR;
tSNR(mask) = NaN;
SDinv(mask) = NaN;
tNSR(mask) = NaN;
use = coordinates(valid);
tSNR(use) = MN(valid) ./ SD(valid);
SDinv(use) = 1 ./ SD(valid);
tNSR(use) = SD(valid) ./ MN(valid);

if isfield(opts,'LVpercentile') && ~isempty(opts.LVpercentile)
    percentile = opts.LVpercentile;
elseif isfield(opts,'LVthresh') && ~isempty(opts.LVthresh)
    percentile = [];
else
    percentile = 98;
end
if ~isempty(percentile)
    validateattributes(percentile,{'numeric'},{'scalar','finite','real','>=',0,'<=',100});
    opts.LVthresh = prctile(tNSR(use),percentile);
else
    validateattributes(opts.LVthresh,{'numeric'},{'scalar','finite','real'});
end
mmask = mask & isfinite(tNSR) & tNSR <= opts.LVthresh;
opts.mask_qc = struct('percentile',percentile,'effective_threshold',opts.LVthresh, ...
    'input_voxels',nnz(mask),'valid_voxels',nnz(valid),'retained_voxels',nnz(mmask), ...
    'removed_voxels',nnz(mask & ~mmask));

opts = seeVRResultDir(opts);
saveMap(SDm,opts.resultsdir,'tSD',opts.info.map,opts);
saveMap(tSNR,opts.resultsdir,'tSNR',opts.info.map,opts);
saveMap(SDinv,opts.resultsdir,'SDinv',opts.info.map,opts);
saveMap(tNSR,opts.resultsdir,'tNSR',opts.info.map,opts);
name = ['mWBmask_',strrep(num2str(opts.LVthresh),'.','_')];
saveMap(mmask,opts.resultsdir,name,opts.info.mask,opts);

if ~isfield(opts,'plot_qc') || opts.plot_qc
    removed = mask & ~mmask;
    slice = round(size(mask,3)/2);
    if any(removed(:)) && ~any(removed(:,:,slice),'all')
        [~,slice] = max(reshape(sum(removed,[1 2]),[],1));
    end
    fig = seeVRQCFigure(opts,'Large-vessel mask QC',[1060 420]);
    layout = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
    title(layout,sprintf('Mask review | Slice %d | Threshold %.4g | Removed %d of %d (%.1f%%)', ...
        slice,opts.LVthresh,nnz(removed),nnz(mask),100*nnz(removed)/nnz(mask)));
    masks = {mask,mmask,removed};
    names = {'Input mask','Retained mask','Removed voxels'};
    colors = {[0.25 0.63 0.66],[0.12 0.57 0.55],[0.92 0.56 0.16]};
    for k = 1:numel(masks)
        ax = nexttile(layout);
        imagesc(ax,rot90(masks{k}(:,:,slice)),[0 1]);
        colormap(ax,[0.95 0.96 0.96; colors{k}]);
        axis(ax,'image','off');
        title(ax,names{k});
    end
    opts = seeVRExportQC(fig,opts,'remlv_mask_qc');
end
end
