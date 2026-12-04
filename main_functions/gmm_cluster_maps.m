% Copyright (C) Alex A. Bhogal, 2025, University Medical Center Utrecht,
% a.bhogal@umcutrecht.nl
% <gmm_cluster_maps: performs Gaussian Mixture Modeling based clusting using input maps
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
%
% maps: Cell array containing 3D parameter maps {map1, map2, ..., mapN}
%
% numClusters: Number of clusters to segment the volume into
%
% clusteredVolume: 3D volume with voxels labeled by cluster index
%
% posteriorProbs: Posterior probabilities for each voxel
%
% gmmModel: The fitted Gaussian Mixture Model


function [clusteredVolume, posteriorProbs, gmmModel, opts] = gmm_cluster_maps(maps, numClusters, opts)
if nargin < 3, opts = struct(); end
opts = seeVRInitOpts(opts);
if isfield(opts,'record_run') && opts.record_run
    if ~isfield(opts,'cluster_rng_state'), opts.cluster_rng_state = rng; end
    [clusteredVolume, posteriorProbs, gmmModel, opts] = seeVRRecordAnalysis(mfilename,{maps,numClusters},opts);
    return
end

opts = seeVRApplyDefaults(opts,struct('replicates',5,'regularization',1e-6));
seeVRRequireFunctions(mfilename,{'fitgmdist'});
seeVRRequireFields(opts,'info',mfilename);
seeVRRequireFields(opts.info,'map',mfilename);
[features,valid,shape,opts,restoreRNG] = seeVRClusterInputs(maps,numClusters,opts); %#ok<ASGLU>
if ~isequal(opts.info.map.ImageSize(1:numel(shape)),shape)
    error('seeVR:ClusterGeometry','Output metadata must match the feature-map grid.');
end
gmmModel = fitgmdist(double(features),numClusters,'Replicates',opts.replicates, ...
    'RegularizationValue',opts.regularization);
[labels,posteriorProbs] = cluster(gmmModel,double(features));
opts.cluster_backend = 'cpu';
clusteredVolume = nan(shape);
clusteredVolume(valid) = labels;
if isfield(opts,'record_capture') && opts.record_capture
    opts.run_design = struct('cluster_means',gmmModel.mu,'covariances',gmmModel.Sigma, ...
        'component_proportions',gmmModel.ComponentProportion,'analysis_mask',reshape(valid,shape));
end
opts = seeVRResultDir(opts,'','',true);
saveMap(clusteredVolume,opts.resultsdir,sprintf('gmmClusterMap_%d_clusters',numClusters), ...
    seeVRNiftiInfo(clusteredVolume,opts.info.map),opts);
end
