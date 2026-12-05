function root = setup_seeVR
%SETUP_SEEVR Put this toolbox's runtime functions first on the path.
root = fileparts(mfilename('fullpath'));
folders = {'functions','main_functions','main_functions/Carpetplot-main', ...
    'filters','gas_import','registration','read_write','read_write/legacy','read_write/NIFTI', ...
    'plotting/functions','plotting/colormaps/brewer','plotting/colormaps/crameri', ...
    'plotting/colormaps/other_maps','plotting/freezeColors','plotting/sc','plotting/shadedErrorBar', ...
    'helper/bpfilt','helper/Inpaint_nans','helper/legendreP', ...
    'helper/licols','helper/nanconv','helper/prewhiten','helper/SLMtools','helper','seeVieweR'};
switch computer('arch')
    case 'win64'
        folders{end+1} = 'filters/matlab';
    case 'glnxa64'
        folders{end+1} = 'filters/linux';
end
paths = fullfile(root,folders);
paths = paths(cellfun(@isfolder,paths));
addpath(root,paths{:},'-begin');
expected = fullfile(root,'read_write','loadDataSeeVR.m');
if ~strcmpi(which('loadDataSeeVR'),expected)
    error('seeVR:PathSetupFailed','The seeVR loader is not first on the MATLAB path.');
end
fprintf('seeVR active: %s\n',root);
end
