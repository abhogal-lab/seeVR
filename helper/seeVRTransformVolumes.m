function [output, info] = seeVRTransformVolumes(source,sourceInfo,transforms,folder,opts)
%SEEVRTRANSFORMVOLUMES Apply one transform or a transform per time point.
frames = size(source,4);
if numel(transforms) ~= 1 && numel(transforms) ~= frames
    error('seeVR:TransformCount','A transform is required for every volume.');
end
scratch = seeVRUniqueDir(folder,'vol_');
output = [];
for k = 1:frames
    input = source(:,:,:,k);
    if ~isfloat(input), input = single(input); end
    inputInfo = seeVRNiftiInfo(input,sourceInfo);
    volume = fullfile(scratch,sprintf('volume_%05d',k));
    saveMap(input,scratch,sprintf('volume_%05d',k),inputInfo,opts);
    transform = transforms{min(k,numel(transforms))};
    outputPath = seeVRTransformFile([volume '.nii.gz'],transform,[volume '_registered.nii.gz'],opts);
    frame = niftiread(outputPath);
    if k == 1
        output = zeros([size(frame,1),size(frame,2),size(frame,3),frames],'like',frame);
        reference = niftiinfo(outputPath);
    end
    output(:,:,:,k) = frame;
end
info = seeVRNiftiInfo(output,reference,sourceInfo);
end
