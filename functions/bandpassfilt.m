% Copyright (C) Alex A. Bhogal, 2021, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <bandpassfilt: performs a bandpass filter on input data >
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
function [bpData, bpMeanSignal, opts] = bandpassfilt(data, mask, opts)
if nargin < 3, opts = struct(); end
opts = seeVRInitOpts(opts);
% bandpassfilt performs a bandpass filter on 4D input fMRI data within a given mask.
%
% Inputs:
% - data: 4D BOLD MRI dataset [X,Y,Z,T]
% - mask: binary ROI mask defining voxels to filter
% - opts: options structure with fields:
%       opts.TR - repetition time (s)
%       opts.fpass - frequency pass-band [low high] (Hz)
%       opts.filter_order (optional) - order of Butterworth filter
%
% Outputs:
% - bpData: bandpass-filtered dataset
% - bpMeanSignal: mean filtered signal within the mask
tic;

seeVRRequireFields(opts,'TR',mfilename);
validateattributes(opts.TR,{'numeric'},{'scalar','real','finite','positive'});
opts = seeVRApplyDefaults(opts,struct('fpass',[0.000001 0.1164]));
validateattributes(opts.fpass,{'numeric'},{'vector','numel',2,'finite','real','positive','increasing'});
if opts.fpass(2) >= 1/(2*opts.TR)
    error('seeVR:InvalidPassband','Filter edges must lie strictly inside (0, Nyquist).');
end

% Data dimensions
[xx, yy, zz, N] = size(data);
data = double(data);
mask = double(mask);
% Extract voxels within mask

[voxels_ts, coordinates] = grabTimeseries(data,mask,'finite');
if isempty(coordinates), error('seeVR:EmptyMask','No finite time series in the filter ROI.'); end

% Mean ROI time series
mean_ts = mean(voxels_ts, 1);
Fs = 1 / opts.TR;
Lowf = opts.fpass(1);
Highf = opts.fpass(2);

% Define Butterworth filter
if license('test','signal_toolbox')
    if isfield(opts,'filter_order')
        validateattributes(opts.filter_order,{'numeric'},{'scalar','integer','positive'});
        [b,a] = butter(opts.filter_order, 2*[Lowf, Highf]/Fs);
        if N <= 3*(max(numel(b),numel(a))-1)
            error('seeVR:ShortFilterSignal','Not enough frames for the requested filter order.');
        end
    else
        % Automatically select optimal filter order (1 to 4)
        maxOrder = min(4,floor((N-1)/6));
        if maxOrder < 1
            error('seeVR:ShortFilterSignal','Filtering requires at least seven frames.');
        end
        SSres = zeros(1,maxOrder);
        for order = 1:maxOrder
            [b_temp,a_temp] = butter(order, 2*[Lowf, Highf]/Fs);
            BP_temp = filtfilt(b_temp,a_temp,mean_ts);
            SSres(order) = sum((mean_ts - BP_temp).^2);
        end
        [~, best_order] = min(SSres);
        [b,a] = butter(best_order, 2*[Lowf, Highf]/Fs);
        opts.filter_order = best_order;
    end

    % Bandpass filter voxel time series
    BP_V = nan(size(voxels_ts));
    failures = false(size(voxels_ts,1),1);
    parfor ii = 1:size(voxels_ts,1)
        try
        BP_V(ii,:) = filtfilt(b,a,voxels_ts(ii,:));
        catch
            BP_V(ii,:) = NaN;
            failures(ii) = true;
        end
    end
else
    error('Signal Processing Toolbox is required for Butterworth filtering.');
end

opts.filter_failed_voxels = nnz(failures);
opts.filter_excluded_voxels = nnz(mask)-numel(coordinates);
if opts.filter_failed_voxels
    warning('seeVR:VoxelFilterFailed','Filtering failed for %d voxels.',opts.filter_failed_voxels);
end
% Reconstruct filtered data
bpData = zeros(xx*yy*zz, N);
bpData(logical(mask(:)),:) = NaN;
bpData(coordinates,:) = BP_V;
bpData = reshape(bpData, [xx, yy, zz, N]);

% Output mean filtered signal within mask
bpMeanSignal = filtfilt(b,a,mean(voxels_ts,1));

elapsedTime = toc;
disp(['Finished bandpass filtering in ', num2str(elapsedTime), ' seconds.']);

end
