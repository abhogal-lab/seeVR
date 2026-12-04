% Copyright (C) Alex A. Bhogal, 2021, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <basicCVR: generates a basic CVR map using baseline and stimulus indices >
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
% Using a defined baseline period and stimulus period, this function
% returns a map of the signal change at each voxel between those epochs.
%
% *************************************************************************
% data: absolute timeseries data (i.e. 4D BOLD MRI dataset that is not
% expressed in %signal change)
%
% mask: binary mask defining voxels of interest
%
% base_idx: start and end indices defining the baseline period
%
% base_stim: start and end indices defining the stimulus period
%
% opts: options structure containing required variables for this specific
% function; i.e. opts.smoothmap (if input data is not smoothed,
% opts.headers.map, opts.resultsdir
%
% delta: a map of calculated signal changes from baseline

function [delta, opts] = basicCVR(data, mask, base_idx, stim_idx, opts)
if nargin < 5, opts = struct(); end
opts = seeVRInitOpts(opts);

seeVRRequireFields(opts,'info',mfilename);
seeVRRequireFields(opts.info,'map',mfilename);
opts = seeVRResultDir(opts,'','',true);
[stim_idx,~,~] = seeVRFrameRange(data,mask,stim_idx,'Select stimulus period',false,opts);
opts.stim_idx = stim_idx;

disp('Normalizing to baseline')
[data, opts] = normTimeseries(data,mask,base_idx,opts);
base_idx = opts.norm_idx;
base = mean(data(:,:,:,base_idx(1):base_idx(2)),4,'omitnan');
stim = mean(data(:,:,:,stim_idx(1):stim_idx(2)),4,'omitnan');
delta = stim - base; delta(~mask) = NaN;

delta(delta > 20) = 0; delta(delta < -20) = 0; %remove large BOLD
delta(isnan(delta)) = 0;
disp('Saving CVR map')
saveMap(delta, opts.resultsdir,'basicCVR', opts.info.map, opts);

end

