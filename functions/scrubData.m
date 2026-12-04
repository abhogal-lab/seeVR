% Copyright (C) Alex A. Bhogal, 2021, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <scrubData: GLM based nuisance signal regression >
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
% Linear regression of input probes and nuisance regressors is performed on
% data in regions specified by the mask. Nuisance timeseries defined by
% nuisance regressors and co-efficients are summed and removed. For a
% similar function to determine residual signals after regression, see
% genGS.
%
% data: input timeseries data (i.e. 4D BOLD MRI dataset)
%
% mask: binary mask defining voxels of interest
%
% nuisance: and array of nuisance regressors (or a single regressor) having
% the same number of time-points as the input data. Generally these will be
% the rotations and translations derived from motion correction
%
% probe: an array of data-probes (explanatory variables) having the same
% number of time-points as the input data
%
% opts: options structure containing required variables for this specific
% function; i.e. opts.figdir, opts.headers.ts, opts.resultsdir
%
% OUTPUTS
%
% cleanData: data scrubbed of nuisance signals
%
% np0: nuisance signals used during scrubbing
%
% np0: nuisance signals with high correlation to input that are rejected
%
function [cleanData, np0, np1, opts] = scrubData(data, mask, nuisance, probe, opts)
if nargin < 5, opts = struct(); end
opts = seeVRInitOpts(opts);
if isfield(opts,'record_run') && opts.record_run
    [cleanData, np0, np1, opts] = seeVRRecordAnalysis(mfilename,{data,mask,nuisance,probe},opts);
    return
end
% scrubData2 — GLM-based nuisance removal (preserve probe effects)
%
% Inputs
%   data     : 3D/4D fMRI (x,y,z[,t])
%   mask     : logical ROI mask (x,y,z)
%   nuisance : T×K_n nuisance regressors (or []), T=#timepoints
%   probe    : T×K_p probe regressors used to *preserve* their variance (or [])
%   opts     : struct; fields used:
%              - niiwrite (0/1), save_cleaned (0/1), prep_nuisance (0/1),
%                disperse_probe (0/1), resultsdir, headers.ts / info.ts,
%                headers.map / info.map, figdir
%
% Outputs
%   cleanData : data with ONLY nuisance contribution removed
%   np0       : final nuisance regressors used
%   np1       : rejected/high-correlation nuisance regressors (from prepNuisance)

warningCleanup = seeVRSuppressWarnings('MATLAB:rankDeficientMatrix'); %#ok<NASGU>

% ---- Coerce types / shapes ----------------------------------------------
tf = class(data);
data = double(data);
mask = logical(mask);

if ndims(data) == 4
    [nx, ny, nz, T] = size(data);
else
    [nx, ny, T] = size(data); nz = 1;
    data = reshape(data, nx, ny, 1, T);
end
if ~isequal([size(mask,1),size(mask,2),size(mask,3)],[nx,ny,nz]) || numel(mask) ~= nx*ny*nz
    error('seeVR:MaskSize','Mask size must match data spatial size.');
end
probe = seeVRTimeRows(probe,T,'probe');
nuisance = seeVRTimeRows(nuisance,T,'nuisance');
opts = seeVRApplyDefaults(opts,struct('niiwrite',false,'save_cleaned',false, ...
    'save_qc_maps',true,'disperse_probe',false,'prep_nuisance',true,'plot_qc',true));
if opts.save_cleaned || opts.save_qc_maps
    seeVRRequireFields(opts,'info',mfilename);
    if opts.save_cleaned, seeVRRequireFields(opts.info,'ts',mfilename); end
    if opts.save_qc_maps, seeVRRequireFields(opts.info,'map',mfilename); end
    opts = seeVRResultDir(opts);
end

% ---- Prepare nuisance (filtering, orthogonalization, etc.) --------------
if opts.prep_nuisance && ~isempty(nuisance)
    disp('Preparing nuisance signals...');
    [np0, np1, opts] = prepNuisance(nuisance, probe, opts);
else
    np0 = nuisance;
    np1 = [];
    opts.nuisance_kept = 1:size(np0,2);
    opts.nuisance_rejected = [];
    opts.nuisance_column_labels = cellstr("Input " + (1:size(np0,2)));
end

% ---- Optional probe dispersion (kept compatible with your code) ---------
if opts.disperse_probe && ~isempty(probe)
    disp('Adding dispersion terms to input probe');
    banks = cell(1,size(probe,2));
    for k=1:size(probe,2)
        [~,bank,~,opts] = convHRF(probe(:,k),opts);
        banks{k} = bank.';
    end
    probe = [banks{:}];
end

% ---- Extract masked time series -----------------------------------------
[V_ts, coords] = grabTimeseries(data, mask, 'finite');   % V × T
if isempty(coords)
    error('seeVR:EmptyMask','No usable time series in the analysis mask.');
end
Y = V_ts.';
Y_clean = Y;
if ~isempty(np0)
    % Keep the intercept and protected probes. Subtract the nuisance fit only.
    design = [ones(T,1),probe,np0];
    coefficients = design \ Y;
    Y_clean = Y - np0*coefficients(end-size(np0,2)+1:end,:);
end

cleanData = zeros(nx*ny*nz,T);
cleanData(coords,:) = Y_clean.';
cleanData = reshape(cleanData,[nx,ny,nz,T]);
if ismember(tf,{'single','double'}), cleanData = cast(cleanData,tf); end
opts = seeVRNuisanceQC(opts,'Nuisance removal','scrub_data_nuisance_qc', ...
    mean(Y,2),mean(Y_clean,2),probe,np0,np1,mean(Y-Y_clean,2),'Removed nuisance contribution', ...
    opts.nuisance_column_labels(opts.nuisance_kept),opts.nuisance_column_labels(opts.nuisance_rejected));

if isfield(opts,'record_capture') && opts.record_capture
    opts.run_design = struct('protected_probe',probe,'kept_nuisance',np0,'rejected_nuisance',np1);
end

% ---- Optional saving of cleaned data ------------------------------------
if opts.save_cleaned
    saveMap(cleanData, opts.resultsdir,'cleanData',opts.info.ts, opts);
end

% ---- QC metrics: Euclidean distance & MAPE (per voxel) -------------------
% Original masked series (double)
origY = V_ts.';            % T×V
cleanY= Y_clean;           % T×V
diffY = origY - cleanY;    % T×V (this is the removed nuisance component)

% Euclidean norm per voxel
euclid = sqrt(sum(diffY.^2, 1));          % 1×V

% MAPE per voxel (percent); avoid divide-by-zero using denom = max(|orig|, eps)
denom  = max(abs(origY), eps);
mape_v = mean(abs(diffY) ./ denom, 1) * 100;   % 1×V

% Map to volume
euclid_map = zeros(1, nx*ny*nz);
mape_map   = zeros(1, nx*ny*nz);
euclid_map(1, coords) = euclid;
mape_map(1,   coords) = mape_v;
euclid_map = reshape(euclid_map, [nx, ny, nz]);
mape_map   = reshape(mape_map,   [nx, ny, nz]);

% Save QC maps
if opts.save_qc_maps
    opts = seeVRApplyDefaults(opts,struct('mapDatatype','single'));
    saveMap(cast(euclid_map,opts.mapDatatype),opts.resultsdir,'euclidean_distance',opts.info.map,opts);
    saveMap(cast(mape_map,opts.mapDatatype),opts.resultsdir,'MAPE',opts.info.map,opts);
end

end
