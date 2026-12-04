% Copyright (C) Alex A. Bhogal, 2023, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <structToMNI: uses elastix to perform registration of structural image
% to MNI image.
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
% anatomical image.
%
% moveMask: path (i.e. directory AND filename with extention) to moving, or
% anatomical mask (binary image)
%
% opts: options structure containing required variables for this specific
% function; i.e. opts.resultsdir and opts.elastixdir
%
% opts.elastixdir: !!!Important: This is where the elastix binaries are
% stored: e.g., /seeVR/registration/elastix
%
% parameter files are stored in
% /seeVR/registration/elastix/parameter_files and can be optimized as
% needed. See the elastix manual

function [trans_params, opts] = structToMNI(moveImg, moveMask, opts)
if nargin < 3, opts = struct(); end
opts = seeVRInitOpts(opts);

if isfield(opts,'useBET'); else; opts.useBET = 1; end                      %if this is set to 1, then brain extracted MNI image is used. Input structural image must also be brain extracted.
if isfield(opts,'T1'); else; opts.T1 = 1; end                              %if this is set to 1, then T1w MNI image is used. High resolution functional images can be registered using opts.T1 = 0 - then T2w MNI image is used as target

seeVRRequireFields(opts, 'elastixdir', mfilename);

opts = seeVRResultDir(opts,'bspline_dir','structToMNI',true);
if opts.T1, contrast = 'T1'; else, contrast = 'T2'; end
if opts.useBET, suffix = '_brain'; else, suffix = ''; end
target = fullfile(opts.elastixdir,'MNI',[contrast '_1mm' suffix '.nii.gz']);
refMask = fullfile(opts.elastixdir,'MNI','brain_mask_1mm.nii.gz');
[trans_params,opts] = nlinReg(moveImg,moveMask,target,refMask,opts.bspline_dir,opts);

if isfield(trans_params,'bspline_to_input')
    outputdir = fileparts(trans_params.bspline_to_input);
    mbs = fullfile(outputdir,'mTransformParameters.1.txt');
    adaptElastixTransFile(trans_params.bspline_to_input,mbs, ...
        'InitialTransformParametersFileName',trans_params.affine_to_input);
    seeVRAtlasOutputs(opts,mbs,outputdir,'_toInput');
end
end
