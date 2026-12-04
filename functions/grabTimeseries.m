% Copyright (C) Alex A. Bhogal, 2021, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <grabTimeseres: extract voxel timeseries data and associated coordinates >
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
% takes 3D or 4D input data and extracts voxel timeseries data defined by
% the input mask
%
% data: input timeseries data (i.e. 4D BOLD MRI dataset)
%
% mask: binary mask defining voxels of interest
%
% voxel_ts: a tall array with each voxel timeseries defined by the input
% mask
%
% coordinates: a tall array of spatial coordinates associated with each
% voxel timeseries
function [voxel_ts, coordinates] = grabTimeseries(data, mask, policy)
% Keep linear indices as doubles, independently of image datatype.
% Legacy screening excludes first-frame zeros and replaces later missing samples.
% Finite screening preserves valid zeros and excludes any nonfinite trace.
if nargin < 3, policy = 'legacy'; end
validateattributes(data,{'numeric'},{'real','nonempty'});
if ~ismember(ndims(data),[3 4])
    error('seeVR:TimeseriesDimensions','Expected X-by-Y-by-time or X-by-Y-by-Z-by-time data.');
end
frames = size(data,ndims(data));
if numel(mask) ~= numel(data)/frames
    error('seeVR:MaskSize','Mask size must match the spatial dimensions of the data.');
end
coordinates = find(isfinite(mask(:)) & mask(:) ~= 0);
flat = reshape(data,[],frames);
voxel_ts = flat(coordinates,:);
switch policy
    case 'legacy'
        valid = isfinite(voxel_ts(:,1)) & voxel_ts(:,1) ~= 0 & ~any(isinf(voxel_ts),2);
        voxel_ts(isnan(voxel_ts)) = 0;
    case 'finite'
        valid = all(isfinite(voxel_ts),2);
    otherwise
        error('seeVR:MissingSamplePolicy','Unknown voxel screening policy: %s',policy);
end
coordinates = coordinates(valid);
voxel_ts = voxel_ts(valid,:);
end
