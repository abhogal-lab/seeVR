function [roles, count] = seeVRRecordedStage(tool)
%SEEVRRECORDEDSTAGE Map record roles to the supported MATLAB entry points.
switch tool
    case 'remLV'
        roles = {'timeseries','analysis_mask'};
        count = 2;
    case 'scrubData'
        roles = {'timeseries','analysis_mask','nuisance','protected_probe'};
        count = 4;
    case 'lagCVR'
        roles = {'reference_mask','analysis_mask','timeseries','probe','nuisance'};
        count = 3;
    case {'fitTau','fitTau2'}
        roles = {'probe','timeseries','analysis_mask'};
        count = 3;
    case 'motionCorrection'
        roles = {'timeseries'};
        count = 3;
    case 'kmeans_cluster_maps'
        roles = {'feature_maps','cluster_count'};
        count = 3;
    case 'gmm_cluster_maps'
        roles = {'feature_maps','cluster_count'};
        count = 4;
    otherwise
        error('seeVR:UnsupportedRunStage','No replay contract for %s.',tool);
end
end
