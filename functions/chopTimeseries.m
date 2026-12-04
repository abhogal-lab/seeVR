% Copyright (C) Alex A. Bhogal, 2021, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <chopTimeseres: shortens timeseries data to within a specified epoch >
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
% chopTimeseries shortens the input data in the temporal dimension as
% specified by either user input or supplied indices.
%
% data: input timeseries data (i.e. 3D (slice) or 4D (volume) MRI dataset)
%
% mask: binary mask defining voxels of interest
%
% idx: this can be either a 2 element vector consisting of start and end
% points. If this vector is not supplied, the user will be promted to
% select the beginning and ending of the desired epoch manually. For manual
% selection, the indices (idx) are returned
%
% rdata: this is the shortened version of the input data
%
% opts.xdata and opts.dyn are updated to reflect the new shortened
function [idx, rdata, opts] = chopTimeseries(data,mask,idx,opts)
if nargin < 3, idx = []; end
if nargin < 4, opts = struct(); end
opts = seeVRApplyDefaults(opts, struct( ...
    'save_rdata', false, 'verbose', false, 'niiwrite', false));

inputClass = class(data);
[idx, requested, interactive] = seeVRFrameRange(data,mask,idx, ...
    'Select start and end point of epoch',true,opts);
timeDim = ndims(data);
opts.epoch_selection = struct('requested',requested,'frames',idx,'interactive',interactive);
opts = seeVRApplyDefaults(opts,struct('epoch_start_frame',1));
opts.epoch_start_frame = opts.epoch_start_frame + idx(1) - 1;
subs = repmat({':'}, 1, timeDim);
subs{timeDim} = idx(1):idx(2);
rdata = data(subs{:});

opts.dyn = size(rdata,timeDim);
if isfield(opts,'TR') && ~isempty(opts.TR)
    opts.xdata = opts.TR:opts.TR:(opts.TR * opts.dyn);
end

if opts.niiwrite && isfield(opts,'info') && isfield(opts.info,'ts')
    opts.info.rts = opts.info.ts;
    if isfield(opts.info.rts,'raw')
        opts.info.rts.raw.dim(5) = opts.dyn;
    end
    opts.info.rts.ImageSize(timeDim) = opts.dyn;
elseif isfield(opts,'headers') && isfield(opts.headers,'ts')
    opts.headers.rts = opts.headers.ts;
    opts.headers.rts.dime.dim(1+timeDim) = opts.dyn;
end

if opts.save_rdata
    opts = seeVRResultDir(opts,'','',true);
    if opts.niiwrite && isfield(opts,'info') && isfield(opts.info,'rts')
        saveMap(rdata, opts.resultsdir, 'rBOLD', opts.info.rts, opts);
    elseif isfield(opts,'headers') && isfield(opts.headers,'rts')
        saveImageData(rdata, opts.headers.rts, opts.resultsdir, 'rBOLD.nii.gz', 64);
    else
        error('seeVR:MissingHeader', ...
            'No NIfTI metadata are available for saving rdata.');
    end
end

if isfield(opts,'tsDatatype') && ~isempty(opts.tsDatatype)
    rdata = cast(rdata, opts.tsDatatype);
else
    rdata = cast(rdata, inputClass);
end
end

