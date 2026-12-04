% Copyright (C) Alex A. Bhogal, 2023, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <funcToMNI: uses elastix to register functional image to MNI image
% via the associated structural image >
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
% moveImg_BET: path (i.e. directory AND filename with extention) to brain extracted moving, or
% functional image
%
% moveMask: path (i.e. directory AND filename with extention) to moving, or
% functional mask (binary image)
%
% refImg: path (i.e. directory AND filename with extention) to fixed, or
% anatomical image
%
% refImg_BET: path (i.e. directory AND filename with extention) to brain extracted fixed, or
% anatomical image
%
% refMask: path (i.e. directory AND filename with extention) to fixed, or
% anatomical mask (binary image)
%
% opts: options structure containing required variables for this specific
% function; i.e. opts.resultsdir and opts.elastixdir
%
% opts.elastixdir: !!!Important: This is where the elastix binaries are
% stored: e.g., /seeVR-main/registration/elastix
%
% parameter files are stored in
% /seeVR-main/registration/elastix/parameter_files and can be optimized as
% needed. See the elastix manual

function opts = funcToMNI(moveImg_BET, moveMask, refImg_BET, refImg, refMask, opts)
if nargin < 6, opts = struct(); end
opts = seeVRInitOpts(opts);
tic
seeVRRequireFields(opts, 'elastixdir', mfilename);

opts = seeVRResultDir(opts,'affine_dir','funcToStruct',true);
param = fullfile(opts.elastixdir,'parameter_files','ParameterFileAf.txt');
[~,forward,inverse,opts] = affineReg(moveImg_BET,moveMask,refImg_BET,refMask,param,opts.affine_dir,opts);
opts.affineTxParamFile = forward;
opts.inverseAffineTxParamFile = inverse;
movefile(fullfile(opts.affine_dir,'result.0.nii.gz'),fullfile(opts.affine_dir,'inputToTarget.nii.gz'));

% Keep the structural reference and mask choices used in the original workflow.
[structural,opts] = structToMNI(refImg_BET,refMask,opts);
opts = seeVRResultDir(opts,'regFuncOutputMNI','funcToMNI',true);
destination = seeVRUniqueDir(opts.regFuncOutputMNI);
opts.regFuncOutputMNI = destination;
opts.affineTxParamFile2 = structural.affine_to_target;
opts.bsplineTxParamFile = structural.bspline_to_target;

chain = {fullfile(destination,'func_to_struct.txt'), ...
    fullfile(destination,'struct_to_atlas_affine.txt'),fullfile(destination,'struct_to_atlas_nonlinear.txt')};
adaptElastixTransFile(forward,chain{1},'FinalBSplineInterpolationOrder',1);
adaptElastixTransFile(structural.affine_to_target,chain{2}, ...
    {'InitialTransformParametersFileName','FinalBSplineInterpolationOrder'},{chain{1},1});
adaptElastixTransFile(structural.bspline_to_target,chain{3}, ...
    {'InitialTransformParametersFileName','FinalBSplineInterpolationOrder'},{chain{2},1});
opts.forward_transform_chain = chain;
seeVRTransformFile(moveImg_BET,chain{3},fullfile(destination,'inputToTarget.nii.gz'),opts);

if ~isempty(inverse) && isfield(structural,'bspline_to_input')
    opts.inverseBsplineTxParamFile = structural.bspline_to_input;
    opts.inverseAffineTxParamFile2 = structural.affine_to_input;
    reverse = {fullfile(destination,'atlas_to_struct_nonlinear.txt'), ...
        fullfile(destination,'atlas_to_struct_affine.txt'),fullfile(destination,'struct_to_func.txt')};
    adaptElastixTransFile(structural.bspline_to_input,reverse{1}, ...
        'InitialTransformParametersFileName','NoInitialTransform');
    adaptElastixTransFile(structural.affine_to_input,reverse{2}, ...
        'InitialTransformParametersFileName',reverse{1});
    adaptElastixTransFile(inverse,reverse{3},'InitialTransformParametersFileName',reverse{2});
    opts.inverse_transform_chain = reverse;
    seeVRAtlasOutputs(opts,reverse{3},destination,'_toFunc');
end
end
