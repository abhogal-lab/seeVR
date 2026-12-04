% Copyright (C) Alex A. Bhogal, 2023, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <optiBET: uses elastix to perform affine + bspline registration of anatomical
% to MNI image. The inverse is then applied and the MNI brain mask is used
% to extract anatomical brain image.
%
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
% Registration relies on elastix. For more information see the Elastix
% hompage at: https://elastix.lumc.nl/
%
% anatImg: full path (i.e. directory AND filename with extention) to anatomical image
%
% opts using T2w image, set opts.T1 = 0;
%
% opts: options structure containing required variables for this specific
% function; i.e. opts.resultsdir and opts.elastixdir
%
% opts.elastixdir: !!!Important: This is where the elastix binaries are
% stored: e.g., /seeVR/registration/elastix

function [mask, anatBET, opts] = optiBET(anatImg, opts)
if nargin < 2, opts = struct(); end
opts = seeVRInitOpts(opts);

seeVRRequireFields(opts,'elastixdir',mfilename);
opts = seeVRApplyDefaults(opts,struct('T1',true,'dilation',4));
validateattributes(opts.dilation,{'numeric'},{'scalar','integer','nonnegative'});
anatImg = char(java.io.File(char(anatImg)).getCanonicalPath());
anatdir = fileparts(anatImg);
if isfield(opts,'resultsdir') && ~isempty(opts.resultsdir)
    opts = seeVRResultDir(opts);
    anatdir = opts.resultsdir;
end
root = seeVRDirectory(fullfile(anatdir,'brain_extraction'));
work = seeVRUniqueDir(root);
opts.brain_extraction_dir = work;
parameters = fullfile(opts.elastixdir,'parameter_files');
if opts.T1, contrast = 'T1'; else, contrast = 'T2'; end
reference = fullfile(opts.elastixdir,'MNI',[contrast '_1mm.nii.gz']);
expected = {'result.1.nii.gz','TransformParameters.0.txt','TransformParameters.1.txt'};
forwardParams = {fullfile(parameters,'ParameterFileAf_BET.txt'),fullfile(parameters,'ParameterFileBs_BET.txt')};
forward = seeVRRegistrationRun(opts,'elastix',work, ...
    seeVRRegistrationArgs(reference,anatImg,forwardParams),expected);
opts.affineTxParamFileToTarget = forward{2};
opts.bsplineTxParamFileToTarget = forward{3};
reverseParams = {fullfile(parameters,'ParameterFileAf_rev_BET.txt'),fullfile(parameters,'ParameterFileBs_rev_BET.txt')};
reverse = seeVRRegistrationRun(opts,'elastix',fullfile(work,'Inverse'), ...
    seeVRRegistrationArgs(anatImg,forward{1},reverseParams),expected);
opts.affineTxParamFileToInput = reverse{2};
opts.bsplineTxParamFileToInput = reverse{3};
mbs = fullfile(work,'mask_transform.txt');
adaptElastixTransFile(reverse{3},mbs, ...
    {'InitialTransformParametersFileName','FinalBSplineInterpolationOrder'},{reverse{2},0});
maskFile = fullfile(anatdir,'anat_brain_mask.nii.gz');
seeVRTransformFile(fullfile(opts.elastixdir,'MNI','brain_mask_1mm.nii.gz'),mbs,maskFile,opts);
mask = niftiread(maskFile) ~= 0;
[image,info,~,opts] = loadDataSeeVR(fileparts(anatImg),stringName(anatImg),opts,'type','anat');
expanded = mask;
if opts.dilation > 0, expanded = imdilate(mask,strel('sphere',opts.dilation)); end
saveMap(image.*cast(expanded,'like',image),anatdir,'anat_brain',info,opts);
anatBET = fullfile(anatdir,'anat_brain.nii.gz');
mask = cast(mask,'like',image);
end

function name = stringName(path)
[~,name,ext] = fileparts(path);
name = [name ext];
end
