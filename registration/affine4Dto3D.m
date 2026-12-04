function [registeredData, outputFile, opts] = affine4Dto3D(refImg3D,refMask3D,moveImg4D,moveMask3D,opts)
%AFFINE4DTO3D Register the mean functional image once and transform every volume.
% Inputs are NIfTI paths. The returned array uses the fixed image geometry.
if nargin < 5, opts = struct; end
opts = seeVRApplyDefaults(opts,struct('invert_affine',false));
seeVRRequireFields(opts,'elastixdir',mfilename);
[~,base,ext] = fileparts(moveImg4D);
sourceInfo = niftiinfo(moveImg4D);
source = niftiread(moveImg4D);
if ndims(source) ~= 4
    error('seeVR:TimeseriesDimensions','The moving image must contain a 4-D time series.');
end
opts = seeVRResultDir(opts,'affine4d_dir','affine4Dto3D',true);
folder = seeVRUniqueDir(opts.affine4d_dir);
opts.affine4d_dir = folder;
meanImage = single(mean(source,4));
meanInfo = seeVRNiftiInfo(meanImage,sourceInfo);
saveMap(meanImage,folder,'moving_mean',meanInfo,opts);
param = fullfile(opts.elastixdir,'parameter_files','ParameterFileAf.txt');
[~,forward,~,opts] = affineReg(fullfile(folder,'moving_mean.nii.gz'), ...
    moveMask3D,refImg3D,refMask3D,param,folder,opts);
opts.affineTxParamFile = forward;
[registeredData,info] = seeVRTransformVolumes(source,sourceInfo,{forward},folder,opts);
[~,stem] = fileparts([base ext]);
if endsWith(stem,'.nii'), stem = erase(stem,'.nii'); end
saveMap(registeredData,folder,[stem '_registered'],info,opts);
outputFile = fullfile(folder,[stem '_registered.nii.gz']);
end
