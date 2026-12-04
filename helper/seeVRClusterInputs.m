function [features, valid, shape, opts, restoreRNG] = seeVRClusterInputs(maps, clusters, opts)
%SEEVRCLUSTERINPUTS Validate common feature grids and optional reproducibility settings.
if ~iscell(maps) || isempty(maps)
    error('seeVR:ClusterMaps','Supply a nonempty cell array of parameter maps.');
end
validateattributes(clusters,{'numeric'},{'scalar','finite','integer','positive'});
shape = size(maps{1});
if numel(shape) > 3, error('seeVR:ClusterMaps','Parameter maps must be 2-D or 3-D.'); end
features = zeros(prod(shape),numel(maps),'like',single(0));
if isa(maps{1},'double'), features = double(features); end
for k=1:numel(maps)
    validateattributes(maps{k},{'numeric'},{'real','size',shape});
    features(:,k) = maps{k}(:);
end
if isfield(opts,'map_info') && ~isempty(opts.map_info)
    if ~iscell(opts.map_info) || numel(opts.map_info) ~= numel(maps)
        error('seeVR:ClusterGeometry','Provide one NIfTI metadata struct per map.');
    end
    ref = opts.map_info{1};
    for k=2:numel(maps)
        info = opts.map_info{k};
        if ~isequal(ref.ImageSize,info.ImageSize) || ...
                ~isequal(ref.PixelDimensions,info.PixelDimensions) || ...
                ~isequaln(ref.Transform.T,info.Transform.T)
            error('seeVR:ClusterGeometry','Feature maps must use the same spatial reference.');
        end
    end
end
valid = all(isfinite(features),2);
if isfield(opts,'roi') && ~isempty(opts.roi)
    if ~isequal(size(opts.roi),shape)
        error('seeVR:MaskSize','The cluster ROI must match the maps.');
    end
    valid = valid & isfinite(opts.roi(:)) & opts.roi(:) ~= 0;
end
features = features(valid,:);
if size(features,1) < clusters
    error('seeVR:ClusterSamples','There must be at least one usable voxel per cluster.');
end
opts.cluster_voxels = nnz(valid);
opts.cluster_count = clusters;
restoreRNG = [];
if isfield(opts,'cluster_rng_state') && ~isempty(opts.cluster_rng_state) && ...
        (~isfield(opts,'seed') || isempty(opts.seed))
    previous = rng;
    restoreRNG = onCleanup(@() rng(previous));
    rng(opts.cluster_rng_state);
end
if isfield(opts,'seed') && ~isempty(opts.seed)
    validateattributes(opts.seed,{'numeric'},{'scalar','integer','finite','>=',0,'<',2^32});
    previous = rng;
    restoreRNG = onCleanup(@() rng(previous));
    rng(opts.seed,'twister');
end
end
