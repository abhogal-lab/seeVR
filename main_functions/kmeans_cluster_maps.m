function [clusteredVolume, clusterCenters, opts] = kmeans_cluster_maps(maps, numClusters, opts)
if nargin < 3, opts = struct(); end
opts = seeVRInitOpts(opts);
if isfield(opts,'record_run') && opts.record_run
    if ~isfield(opts,'cluster_rng_state'), opts.cluster_rng_state = rng; end
    [clusteredVolume, clusterCenters, opts] = seeVRRecordAnalysis(mfilename,{maps,numClusters},opts);
    return
end
% Copyright (C) Alex A. Bhogal, 2025, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <cluster_maps: performs k-means clustering using input maps

% -------------------------------------------------------------------------
% opts.gpu = 1  -> attempt GPU usage
% opts.gpu = 0  -> CPU only
%
% Notes:
% - GPU execution for kmeans depends on MATLAB/toolbox/version support.
% - If GPU kmeans is not supported, the function falls back to CPU.
% -------------------------------------------------------------------------

opts = seeVRApplyDefaults(opts,struct('gpu',false,'replicates',10,'max_iterations',200));
seeVRRequireFunctions(mfilename,{'kmeans'});
seeVRRequireFields(opts,'info',mfilename);
seeVRRequireFields(opts.info,'map',mfilename);
[features,valid,shape,opts,restoreRNG] = seeVRClusterInputs(maps,numClusters,opts); %#ok<ASGLU>
if ~isequal(opts.info.map.ImageSize(1:numel(shape)),shape)
    error('seeVR:ClusterGeometry','Output metadata must match the feature-map grid.');
end
fitOptions = {'Replicates',opts.replicates,'MaxIter',opts.max_iterations};
opts.cluster_backend = 'cpu';
if opts.gpu
    try
        [labels,clusterCenters] = kmeans(gpuArray(features),numClusters,fitOptions{:});
        labels = gather(labels);
        clusterCenters = gather(clusterCenters);
        opts.cluster_backend = 'gpu';
    catch problem
        warning('seeVR:ClusterGPUFallback','GPU clustering failed. Using CPU.');
        opts.cluster_gpu_fallback = problem.identifier;
    end
end
if strcmp(opts.cluster_backend,'cpu')
    [labels,clusterCenters] = kmeans(features,numClusters,fitOptions{:});
end
clusteredVolume = nan(shape);
clusteredVolume(valid) = labels;
if isfield(opts,'record_capture') && opts.record_capture
    opts.run_design = struct('cluster_centers',clusterCenters,'analysis_mask',reshape(valid,shape));
end
opts = seeVRResultDir(opts,'','',true);
% Keep the historical output stem for existing callers.
saveMap(clusteredVolume,opts.resultsdir,sprintf('gmmClusterMap_%d_clusters',numClusters), ...
    seeVRNiftiInfo(clusteredVolume,opts.info.map),opts);
end
