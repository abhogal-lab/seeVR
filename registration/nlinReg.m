% Copyright (C) Alex A. Bhogal, 2023, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <nlinReg: uses elastix to perform affine + bspline registration of a
% anatomical to 1mm MNI image. The function returns paths to transformation
% files.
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
% moveImg: path (i.e. directory AND filename with extention) to moving, or
% functional image
%
% moveMask: path (i.e. directory AND filename with extention) to moving, or
% functional mask (binary image)
%
% refImg: path (i.e. directory AND filename with extention) to fixed, or
% anatomical image
%
% refMask: path (i.e. directory AND filename with extention) to fixed, or
% anatomical mask (binary image)
%
% param_af: path to the affine transformation parameter file stored in:
% /seeVR-main/registration/elastix/parameter_files
% this text file can be optimized as needed depending on the data. See the
% elastix manual for details on how this can be done (or contact me)
%
% regdir: path to outputs of affine registration should be saved
%
% opts: options structure containing required variables for this specific
% function; i.e. opts.resultsdir and opts.elastixdir
%
% opts.elastixdir: !!!Important: This is where the elastix binaries are
% stored: e.g., /seeVR/registration/elastix

function [trans_params, opts] = nlinReg(moveImg, moveMask, refImg, refMask, regdir, opts)
if nargin < 6 || isempty(opts)
    opts = struct();
elseif ischar(opts) || isstring(opts)
    opts = struct('elastixdir', char(opts));
end
opts = seeVRApplyDefaults(opts,struct('invert_bspline',true,'usemask',false));
seeVRRequireFields(opts,'elastixdir',mfilename);
root = seeVRDirectory(regdir);
regdir = seeVRUniqueDir(root);
opts.bspline_dir = regdir;
parameters = fullfile(opts.elastixdir,'parameter_files');
forward = {fullfile(parameters,'ParameterFileAf.txt'),fullfile(parameters,'ParameterFileBs.txt')};
if opts.usemask
    args = seeVRRegistrationArgs(refImg,moveImg,forward,refMask,moveMask);
else
    args = seeVRRegistrationArgs(refImg,moveImg,forward);
end
expected = {'result.1.nii.gz','TransformParameters.0.txt','TransformParameters.1.txt'};
files = seeVRRegistrationRun(opts,'elastix',regdir,args,expected);
opts.affineTxParamFileToTarget = files{2};
opts.bsplineTxParamFileToTarget = files{3};
trans_params = struct('affine_to_target',files{2},'bspline_to_target',files{3});
forwardImage = fullfile(regdir,'InputToTarget_nLin.nii.gz');
movefile(files{1},forwardImage);

if opts.invert_bspline
    outputdir = seeVRDirectory(fullfile(regdir,'Inverse'));
    reverse = {fullfile(parameters,'ParameterFileAf_rev.txt'), ...
        fullfile(parameters,'ParameterFileBs_rev.txt')};
    files = seeVRRegistrationRun(opts,'elastix',outputdir, ...
        seeVRRegistrationArgs(moveImg,forwardImage,reverse),expected);
    opts.affineTxParamFileToInput = files{2};
    opts.bsplineTxParamFileToInput = files{3};
    trans_params.affine_to_input = files{2};
    trans_params.bspline_to_input = files{3};
    movefile(files{1},fullfile(outputdir,'TargetToInput_nLin.nii.gz'));
end
end
