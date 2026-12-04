function [data_out, opts] = applyMotionTransforms(data_in, opts, info, outName)
% applyMotionTransforms
% Apply existing Elastix transform files (from motionCorrection) to a
% secondary 4D dataset (e.g. second echo, phase images, etc.).
%
% INPUTS:
%   data_in : 4D matrix [X Y Z T] to be transformed
%   opts    : struct, must contain at least:
%               - opts.outputdir_mc : motion_corrected directory
%               - opts.info.map     : template NIfTI header (if 'info' omitted)
%               - opts.elastixdir   : for transformixReg (if used)
%   info    : niftiinfo struct for data_in (orientation header).
%             If empty or omitted, opts.info.map is used.
%   outName : (optional) base name for output NIfTI (without extension),
%             e.g. 'E2_mcf'. Default: 'secondary_mcf'.
%
% OUTPUT:
%   data_out : 4D matrix, same size as data_in, motion-corrected.

if nargin < 2, opts = struct; end
opts = seeVRInitOpts(opts);
if nargin < 3 || isempty(info)
    seeVRRequireFields(opts,'info',mfilename);
    seeVRRequireFields(opts.info,'map',mfilename);
    info = opts.info.map;
end
if nargin < 4 || isempty(outName), outName = 'secondary_mcf'; end
if isempty(regexp(char(outName),'^[a-zA-Z0-9_-]+$','once'))
    error('seeVR:InvalidOutputName','Supply a filename stem without path separators.');
end
seeVRRequireFields(opts,{'outputdir_mc','elastixdir'},mfilename);
transdir = seeVRDirectory(fullfile(opts.outputdir_mc,'transformation_files'),false);
transforms = arrayfun(@(k) fullfile(transdir,sprintf('TransformParameters.%d.txt',k)), ...
    1:size(data_in,4),'UniformOutput',false);
missing = find(~cellfun(@isfile,transforms),1);
if ~isempty(missing)
    error('seeVR:MissingRegistrationInput','Missing transform file: %s',transforms{missing});
end
[data_out,outputInfo] = seeVRTransformVolumes(data_in,info,transforms,opts.outputdir_mc,opts);
saveMap(data_out,opts.outputdir_mc,outName,outputInfo,opts);
opts.transformed_path = fullfile(opts.outputdir_mc,[char(outName) '.nii.gz']);
end
