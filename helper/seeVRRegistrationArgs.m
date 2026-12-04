function args = seeVRRegistrationArgs(fixed,moving,parameters,fixedMask,movingMask)
%SEEVRREGISTRATIONARGS Build a registration argument list for file inputs.
args = {'-f',fixed,'-m',moving};
if nargin >= 4
    args = [args {'-fMask',fixedMask,'-mMask',movingMask}];
end
for k = 1:numel(parameters)
    args = [args {'-p',parameters{k}}]; %#ok<AGROW>
end
end
