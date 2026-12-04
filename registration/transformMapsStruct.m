function opts = transformMapsStruct(mapdir, TxFile, opts)
if nargin < 3, opts = struct(); end
opts = seeVRInitOpts(opts);

elastixroot = opts.elastixdir;

% Setup OS-dependent paths
if ispc
    elastixrootOS = fullfile(elastixroot, 'windows');
elseif ismac
    elastixrootOS = fullfile(elastixroot, 'mac', 'bin');
else
    elastixrootOS = fullfile(elastixroot, 'linux', 'bin');
end

disp(['Path to parameter maps: ', mapdir])
dirinfo = dir(mapdir);

opts.regOutput = fullfile(mapdir, 'regOutput');
mkdir(opts.regOutput);
disp(['Transformed parameter maps will be saved in: ', opts.regOutput])

% Apply transformix only to NIfTI files
for kk = 1:length(dirinfo)
    if dirinfo(kk).isdir
        continue;
    end

    [~, ~, ext] = fileparts(dirinfo(kk).name);

    % Check for .nii or .nii.gz extension
    isNiiGz = endsWith(dirinfo(kk).name, '.nii.gz');
    isNii = strcmp(ext, '.nii');

    if isNii || isNiiGz
        TxImg = fullfile(dirinfo(kk).folder, dirinfo(kk).name);
        try
            [~, opts] = transformixReg(TxImg, TxFile, opts.regOutput, opts);
        catch
            warning('Could not transform "%s".', TxImg);
        end
    else
        fprintf('Skipping unsupported file: %s\n', dirinfo(kk).name);
    end
end
