function seeVRAtlasOutputs(opts, transform, outputDir, suffix)
%SEEVRATLASOUTPUTS Apply discrete and continuous atlas outputs separately.
groups = {'labels','prob'};
orders = [0 2];
for group = 1:numel(groups)
    mapDir = fullfile(opts.elastixdir,'MNI',groups{group});
    maps = dir(fullfile(mapDir,'*.nii.gz'));
    if isempty(maps), continue; end
    parameterPath = fullfile(outputDir,sprintf('atlas_interpolation_%d.txt',orders(group)));
    adaptElastixTransFile(transform,parameterPath,'FinalBSplineInterpolationOrder',orders(group));
    for k = 1:numel(maps)
        source = fullfile(maps(k).folder,maps(k).name);
        stem = erase(maps(k).name,'.nii.gz');
        seeVRTransformFile(source,parameterPath,fullfile(outputDir,[stem suffix '.nii.gz']),opts);
        if group == 1
            labels = fullfile(mapDir,[stem '.txt']);
            if isfile(labels), copyfile(labels,fullfile(outputDir,[stem '_labels.txt'])); end
        end
    end
end
end
