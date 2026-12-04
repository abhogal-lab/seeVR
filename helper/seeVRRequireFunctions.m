function seeVRRequireFunctions(workflow,names)
%SEEVRREQUIREFUNCTIONS Fail at entry when required workflow functions are absent.
missing = names(cellfun(@(name) isempty(which(name)),names));
if ~isempty(missing)
    error('seeVR:MissingDependency','%s requires MATLAB functions: %s.', ...
        workflow,strjoin(missing,', '));
end
end
