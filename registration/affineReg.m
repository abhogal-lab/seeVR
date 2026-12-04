% Copyright (C) Alex A. Bhogal, 2023, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <affineReg: uses elastix to perform affine registration of a functional
% to an anatomical image. The function returns the path to both the forward
% and inverse transformation parameter file >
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
% stored: e.g., /seeVR-main/registration/elastix

function [image, forward_transform, inverse_transform, opts] = affineReg(moveImg, moveMask, refImg, refMask, param_af, regdir, opts)
if nargin < 7 || isempty(opts)
    opts = struct();
elseif ischar(opts) || isstring(opts)
    opts = struct('elastixdir', char(opts));
end
opts = seeVRApplyDefaults(opts,struct('invert_affine',true,'usemask',true));
seeVRRequireFields(opts,'elastixdir',mfilename);

root = seeVRDirectory(regdir);
regdir = seeVRUniqueDir(root);
opts.affine_dir = regdir;
if opts.usemask
    args = seeVRRegistrationArgs(refImg,moveImg,{param_af},refMask,moveMask);
else
    args = seeVRRegistrationArgs(refImg,moveImg,{param_af});
end
files = seeVRRegistrationRun(opts,'elastix',regdir,args, ...
    {'result.0.nii.gz','TransformParameters.0.txt'});
forward_transform = files{2};
inverse_transform = [];
if opts.invert_affine
    invdir = seeVRDirectory(fullfile(regdir,'inverse'));
    reverse = fullfile(opts.elastixdir,'parameter_files','ParameterFileAf_rev.txt');
    inv = seeVRRegistrationRun(opts,'elastix',invdir, ...
        seeVRRegistrationArgs(moveImg,files{1},{reverse}),{'TransformParameters.0.txt'});
    inverse_transform = inv{1};
    [~,opts] = transformixReg(refImg,inverse_transform,invdir,opts);
end
image = niftiread(files{1});
end
