function [data_mcf, motion_params, opts] = motionCorrection(data,opts)
if nargin < 2, opts = struct; end
opts = seeVRApplyDefaults(opts,struct('use_mean',true,'plot_qc',true));
if isfield(opts,'record_run') && opts.record_run
    if ischar(data) || isstring(data)
        [path,name,ext] = fileparts(char(data));
        if isempty(path), path = pwd; end
        [data,~,~,opts] = loadDataSeeVR(path,[name ext],opts,'type','timeseries');
    end
    [data_mcf,motion_params,opts] = seeVRRecordAnalysis(mfilename,{data},opts);
    return
end
if ischar(data) || isstring(data)
    [path,name,ext] = fileparts(char(data));
    if isempty(path), path = pwd; end
    [data,~,~,opts] = loadDataSeeVR(path,[name ext],opts,'type','timeseries');
end
seeVRRequireFields(opts,{'elastixdir','info'},mfilename);
seeVRRequireFields(opts.info,'map',mfilename);
if ndims(data) ~= 4
    error('seeVR:TimeseriesDimensions','Motion correction requires X-by-Y-by-Z-by-time data.');
end
if (~isfield(opts,'resultsdir') || isempty(opts.resultsdir)) && ...
        isfield(opts,'savedir') && ~isempty(opts.savedir)
    opts.resultsdir = opts.savedir; % legacy motion destination
end
opts = seeVRResultDir(opts,'outputdir_mc','motion_corrected');
work = seeVRUniqueDir(opts.outputdir_mc);
opts.outputdir_mc = work;
transDir = seeVRDirectory(fullfile(work,'transformation_files'));
opts.motion_transform_directory = transDir;
parameterFile = fullfile(opts.elastixdir,'parameter_files','ParameterFileAf_mcf.txt');
copiedParameter = fullfile(work,'ParameterFileAf_mcf.txt');
if ~isfile(parameterFile), error('seeVR:MissingRegistrationInput','Missing %s.',parameterFile); end
copyfile(parameterFile,copiedParameter);
if opts.use_mean, reference = mean(data,4); else, reference = data(:,:,:,1); end
if ~isfloat(reference), reference = single(reference); end
refInfo = seeVRNiftiInfo(reference,opts.info.map);
saveMap(reference,work,'reference_image',refInfo,opts);
refImage = fullfile(work,'reference_image.nii.gz');
frames = size(data,4);

for k = 1:frames
    frameDir = seeVRDirectory(fullfile(work,sprintf('frame_%05d',k)));
    moving = data(:,:,:,k);
    if ~isfloat(moving), moving = single(moving); end
    saveMap(moving,frameDir,'moving_image',seeVRNiftiInfo(moving,opts.info.map),opts);
    args = seeVRRegistrationArgs(refImage,fullfile(frameDir,'moving_image.nii.gz'),{copiedParameter});
    files = seeVRRegistrationRun(opts,'elastix',frameDir,args, ...
        {'result.0.nii.gz','TransformParameters.0.txt'});
    image = niftiread(files{1});
    if k == 1
        data_mcf = zeros([size(reference,1),size(reference,2),size(reference,3),frames],'like',image);
        outputInfo = niftiinfo(files{1});
    end
    data_mcf(:,:,:,k) = image;
    transform = fullfile(transDir,sprintf('TransformParameters.%d.txt',k));
    copyfile(files{2},transform);
    line = regexp(fileread(transform),'(?m)^\(TransformParameters\s+([^)]*)\)','tokens','once');
    if isempty(line), error('seeVR:TransformParameters','No motion parameters in %s.',transform); end
    values = sscanf(line{1},'%f').';
    if isempty(values), error('seeVR:TransformParameters','Invalid motion parameters in %s.',transform); end
    if k == 1, motion_params = zeros(frames,numel(values)); end
    motion_params(k,:) = values;
end
if isfield(opts.info,'ts'), timeInfo = opts.info.ts; else, timeInfo = opts.info.map; end
outputInfo = seeVRNiftiInfo(data_mcf,outputInfo,timeInfo);
niftiwrite(data_mcf,fullfile(work,'data_mcf.nii'),outputInfo,'Compressed',false);
writematrix(motion_params,fullfile(work,'motion_params.txt'),'Delimiter','tab');
opts.motion_parameter_file = fullfile(work,'motion_params.txt');

if opts.plot_qc
    [time,label] = seeVRQCTime(frames,opts);
    fig = seeVRQCFigure(opts,'Motion parameters',[880 580]);
    layout = tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
    ax = nexttile(layout);
    if size(motion_params,2) == 12
        plot(ax,time,motion_params(:,1:9),'LineWidth',1.25);
        ylabel(ax,'Matrix coefficient');
        title(ax,'Affine linear component');
        ax = nexttile(layout);
        plot(ax,time,motion_params(:,10:12),'LineWidth',1.4);
        ylabel(ax,'Translation (mm)');
        legend(ax,{'X','Y','Z'},'Location','best');
    else
        plot(ax,time,motion_params,'LineWidth',1.4);
        ylabel(ax,'Transform parameter');
    end
    xlabel(layout,label);
    opts = seeVRExportQC(fig,opts,'motion_parameters');
    close(fig);
end
end
