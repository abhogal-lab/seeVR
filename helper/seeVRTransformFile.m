function transformed = seeVRTransformFile(inputImage, transformFile, outputFile, opts)
%SEEVRTRANSFORMFILE Apply a transform with isolated process output.
[outdir,~,~] = fileparts(outputFile);
outdir = seeVRDirectory(outdir);
scratch = seeVRUniqueDir(outdir,'tx_');
files = seeVRRegistrationRun(opts,'transformix',scratch, ...
    {'-in',inputImage,'-tp',transformFile},{'result.nii.gz'});
[ok,message] = movefile(files{1},outputFile,'f');
if ~ok
    error('seeVR:RegistrationOutputMove','Could not store "%s": %s',outputFile,message);
end
transformed = outputFile;
end
