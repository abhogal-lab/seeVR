% Copyright (C) Alex A. Bhogal, 2021, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <fALFF: calculates (fractional) amplitude of low frequency fluctuations ((f)ALFF) >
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
function [ALFF_map, fALFF_map, rALFF_map, zALFF_map, zfALFF_map, zrALFF_map, opts] = fALFF(data, mask, refmask, opts)
if nargin < 4, opts = struct(); end
opts = seeVRInitOpts(opts);
% fALFF - Computes ALFF, fALFF, and rALFF maps from 4D fMRI data.
%
% Usage:
%   [ALFF_map, fALFF_map, rALFF_map, zALFF_map, zfALFF_map, zrALFF_map] = ...
%       fALFF(data, mask, refmask, opts)
%
% Inputs:
%   data      - 4D fMRI data matrix (X × Y × Z × T), double or single precision.
%   mask      - 3D logical or binary mask defining voxels of interest.
%   refmask   - 3D logical or binary mask for the reference region (e.g., whole brain).
%   opts      - Struct containing processing options with required/optional fields:
%       .TR           - Repetition time in seconds (required).
%       .fpass        - 1x2 vector specifying frequency band [low high] in Hz (default: [0.01 0.15]).
%       .resultsdir   - Directory to save output maps (required).
%       .info         - Template NIfTI header info (required if opts.niiwrite = 1).
%       .headers.map  - Map header info (required if opts.niiwrite = 0).
%       .niiwrite     - Boolean flag to save as NIfTI (.nii) or custom (default: 0 = custom).
%
% Outputs:
%   ALFF_map   - Amplitude of low frequency fluctuations (raw ALFF).
%   fALFF_map  - ALFF normalized by full frequency spectrum (fractional ALFF).
%   rALFF_map  - ALFF normalized by reference region ALFF (relative ALFF).
%   zALFF_map  - Z-transformed ALFF map.
%   zfALFF_map - Z-transformed fALFF map.
%   zrALFF_map - Z-transformed rALFF map.
%
% Description:
%   The function computes three variants of ALFF:
%     1. ALFF: Raw amplitude in a low-frequency band (default 0.01–0.15 Hz).
%     2. fALFF: Fraction of ALFF relative to the full spectral amplitude.
%     3. rALFF: ALFF normalized to the mean ALFF of a reference region.
%
%   It also outputs z-scored versions of all three metrics. Optionally saves maps
%   as NIfTI or using a custom saving function (`saveImageData`).
%
% Example:
%   opts.TR = 2;
%   opts.resultsdir = './results';
%   opts.headers.map = header;
%   opts.niiwrite = 0;
%   [ALFF, fALFF, rALFF, zA, zf, zr] = fALFF(data, brainMask, brainMask, opts);
%
% References:
%   - Zang et al., 2007. Altered baseline brain activity in children with ADHD revealed by resting-state fMRI. Brain & Development.
%   - Zou et al., 2008. An improved approach to detection of amplitude of low-frequency fluctuation (ALFF) for resting-state fMRI. Front Syst Neurosci.
%   - Yang et al., 2007. Amplitude of low frequency fluctuation within visual areas revealed by resting-state functional MRI. NeuroImage.
%
% See also: fft, meanTimeseries, grabTimeseries, saveImageData, niftiwrite

opts = seeVRResultDir(opts,'ALFFdir','ALFF',true);
seeVRRequireFields(opts,{'TR','info'},mfilename);
validateattributes(opts.TR,{'numeric'},{'scalar','real','finite','positive'});
seeVRRequireFields(opts.info,'map',mfilename);
data = double(data);
temp_info = opts.info.map;
temp_info.Datatype = 'double';

if isfield(opts,'niiwrite') == 0, opts.niiwrite = 0; end
if isfield(opts,'fpass') == 0, opts.fpass = [0.01 0.15]; end


[xx, yy, zz, N] = size(data);
Fs = 1 / opts.TR;
validateattributes(opts.fpass,{'numeric'},{'vector','numel',2,'real','finite','nonnegative','increasing'});
if opts.fpass(2) > Fs/2
    error('seeVR:InvalidPassband','The upper passband edge exceeds Nyquist (%g Hz).',Fs/2);
end
[bins, doubleBins] = seeVRFrequencyBins(N);
freq = (bins-1)*Fs/N;
[~, Lowidx] = min(abs(freq - opts.fpass(1)));
[~, Highidx] = min(abs(freq - opts.fpass(2)));

%% Compute reference region ALFF
refdata = meanTimeseries(data, refmask);
xdft = fft(refdata);
xdft = xdft(bins);
psdx = (abs(xdft).^2)/N;
psdx(doubleBins) = 2*psdx(doubleBins);
refALFF = sum(sqrt(psdx(Lowidx:Highidx)));  % reference ALFF for rALFF

%% Voxel-wise ALFF
[voxels, coordinates] = grabTimeseries(data, mask);
xdft = fft(voxels, [], 2);
xdft = xdft(:,bins);
psdx = (abs(xdft).^2)/N;
psdx(:,doubleBins) = 2 * psdx(:,doubleBins);

vALFF = sum(sqrt(psdx(:, Lowidx:Highidx)), 2);  % raw ALFF
fvALFF = sum(sqrt(psdx), 2);                   % full spectrum

% Undefined ratios and z scores remain NaN within the mask.
if isempty(coordinates) || ~any(refmask(:))
    error('seeVR:EmptyMask','ALFF requires a nonempty analysis and reference ROI.');
end
fvALFF(fvALFF == 0) = NaN;
if refALFF == 0, refALFF = NaN; end
fractionalALFF = vALFF ./ fvALFF;
relativeALFF = vALFF ./ refALFF;
zALFF = standardize(vALFF);
zfALFF = standardize(fractionalALFF);
zrALFF = standardize(relativeALFF);

%% Initialize output maps
mapSize = size(mask);
ALFF_map = zeros(mapSize);      zALFF_map = zeros(mapSize);
fALFF_map = zeros(mapSize);     zfALFF_map = zeros(mapSize);
rALFF_map = zeros(mapSize);     zrALFF_map = zeros(mapSize);

ALFF_map(coordinates)   = vALFF;
zALFF_map(coordinates)  = zALFF;

fALFF_map(coordinates)  = fractionalALFF;
zfALFF_map(coordinates) = zfALFF;

rALFF_map(coordinates)  = relativeALFF;
zrALFF_map(coordinates) = zrALFF;

% Reshape to 3D
ALFF_map   = reshape(ALFF_map, mapSize);
zALFF_map  = reshape(zALFF_map, mapSize);
fALFF_map  = reshape(fALFF_map, mapSize);
zfALFF_map = reshape(zfALFF_map, mapSize);
rALFF_map  = reshape(rALFF_map, mapSize);
zrALFF_map = reshape(zrALFF_map, mapSize);

%% Save results
saveMap(ALFF_map, opts.ALFFdir, 'ALFF_map', temp_info, opts);
saveMap(zALFF_map, opts.ALFFdir, 'zALFF_map', temp_info, opts);
saveMap(fALFF_map, opts.ALFFdir, 'fALFF_map', temp_info, opts);
saveMap(zfALFF_map, opts.ALFFdir, 'zfALFF_map', temp_info, opts);
saveMap(rALFF_map, opts.ALFFdir, 'rALFF_map', temp_info, opts);
saveMap(zrALFF_map, opts.ALFFdir, 'zrALFF_map', temp_info, opts);
end

function z = standardize(values)
spread = std(values,'omitnan');
if spread == 0, spread = NaN; end
z = (values - mean(values,'omitnan')) ./ spread;
end


