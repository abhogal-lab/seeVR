function [image, info, header, opts] = loadDataSeeVR(pathname, filename, opts, varargin)
%LOADDATASEEVR Unified loader for NIfTI timeseries, masks, maps, anatomical images.
%
%   [image, info, header, opts] = loadDataSeeVR(pathname, filename, opts, ...
%       'type', TYPE, 'useUntouch', FLAG)
%
% The legacy name/value form without an opts input remains accepted.  It
% initializes a new options struct, which is available as the fourth output.
%
%   TYPE:
%     'auto'       - default, treat as anatomical/image
%     'timeseries' - fMRI / 4D data, initializes opts.func* and TR/dyn
%     'ts'         - alias for 'timeseries'
%     'mask'       - binary/label mask
%     'map'        - parametric map
%
%   useUntouch:
%     [] (default) - automatically uses load_untouch_nii for int16 data
%     true/false   - force use or non-use of load_untouch_nii
%
%   Design:
%   - Always uses niftiinfo to obtain MATLAB-style INFO structs.
%   - Optionally uses load_untouch_nii just for voxel data when needed.
%   - Forces all scaling (MultiplicativeScaling / scl_slope / scl_inter) to
%     1 (and additive offsets to 0) but stores original values in
%     opts.originalScaling.* so they are not lost.
%   - For timeseries: if TR cannot be determined, prompts user via inputdlg
%     to enter TR in seconds.
%
%   This makes opts.info.* always consistent with MATLAB niftiwrite/niftiinfo
%   expectations, so saving can be unified through niftiwrite.

if nargin < 3 || isempty(opts)
    opts = struct();
elseif ~isstruct(opts)
    % Backward compatibility: the third input used to begin varargin.
    varargin = [{opts}, varargin];
    opts = struct();
end
opts = seeVRInitOpts(opts);

% -------------------- INPUT PARSING -------------------- %
p = inputParser;
p.addParameter('type', 'auto');
p.addParameter('useUntouch', []);
p.addParameter('TR', []);
p.parse(varargin{:});
loadType   = lower(p.Results.type);
useUntouch = p.Results.useUntouch;

% -------------------- BASIC PATH & INFO ---------------- %
% Some systems append newline at end of filename
if ~ispc && ~isempty(filename) && filename(end) == char(10)
    filename(end) = [];
end

pathname = seeVRDirectory(pathname,false);
image_path = fullfile(pathname, filename);

% Always get MATLAB-style info
info = niftiinfo(image_path);

% Decide if we want untouch for voxel data (e.g. int16 quirks)
if isempty(useUntouch)
    useUntouch = strcmpi(info.Datatype, 'int16');
end

% -------------------- LOAD VOXEL DATA ------------------ %
header = [];
if useUntouch
    % Use untouch only for voxel array + raw header
    nii    = load_untouch_nii(image_path);
    image  = double(nii.img);
    %image  = (nii.img);
    header = nii.hdr;
else
    % Standard MATLAB NIfTI reader
    image  = niftiread(image_path);
    header = [];  % not needed for saving, but kept for backwards compatibility
end

% If info somehow failed (very rare), derive minimal structure
if isempty(info) && ~isempty(header) && isfield(header, 'dime')
    info = struct( ...
        'PixelDimensions', header.dime.pixdim(2:5), ...
        'ImageSize',       header.dime.dim(2:5),    ...
        'Datatype',        header.dime.datatype);
end

% Clean infinities
image(isinf(image)) = 0;

% Voxel dimensions (first 3 elements)
voxDim = info.PixelDimensions(1:min(3, numel(info.PixelDimensions)));

% ==============================================================
%   CAPTURE ORIGINAL SCALING + FORCE UNIT SCALING
% ==============================================================

origScale = struct( ...
    'info_MultiplicativeScaling', [], ...
    'info_AdditiveOffset',        [], ...
    'raw_scl_slope',              [], ...
    'raw_scl_inter',              [], ...
    'header_scl_slope',           [], ...
    'header_scl_inter',           []);

% MATLAB info-layer scaling
if isfield(info, 'MultiplicativeScaling')
    origScale.info_MultiplicativeScaling = info.MultiplicativeScaling;
    info.MultiplicativeScaling = 1;
end
if isfield(info, 'AdditiveOffset')
    origScale.info_AdditiveOffset = info.AdditiveOffset;
    info.AdditiveOffset = 0;
end

% Raw NIfTI scaling (scl_slope / scl_inter) inside info.raw
if isfield(info, 'raw')
    if isfield(info.raw, 'scl_slope')
        origScale.raw_scl_slope = info.raw.scl_slope;
        info.raw.scl_slope      = 1;
    end
    if isfield(info.raw, 'scl_inter')
        origScale.raw_scl_inter = info.raw.scl_inter;
        info.raw.scl_inter      = 0;
    end
end

% Header scaling (only meaningful if we used untouch)
if ~isempty(header) && isfield(header, 'dime')
    if isfield(header.dime, 'scl_slope')
        origScale.header_scl_slope = header.dime.scl_slope;
        header.dime.scl_slope      = 1;
    end
    if isfield(header.dime, 'scl_inter')
        origScale.header_scl_inter = header.dime.scl_inter;
        header.dime.scl_inter      = 0;
    end
end

% Ensure opts.originalScaling exists
if ~isfield(opts, 'originalScaling') || isempty(opts.originalScaling)
    opts.originalScaling = struct;
end

% NOTE: we now *always* intend to save via niftiwrite → no need to branch
opts.niiwrite = 1;

% ==============================================================
%   TYPE-SPECIFIC PROCESSING → ALWAYS USING MATLAB-STYLE INFO
% ==============================================================

switch loadType
    %% ----------------- TIMESERIES ----------------- %%
    case {'timeseries','ts'}
        opts.funcpath  = pathname;
        opts.funcfile  = filename;
        opts.voxelsize = voxDim;

        opts.dyn = size(image,4);
        opts.source_files.timeseries = image_path;
        opts.source_reader = 'native';
        if useUntouch, opts.source_reader = 'untouch'; end
        if ~isempty(p.Results.TR)
            opts.TR = p.Results.TR;
            opts.TR_source = 'explicit';
        end
        if isfield(opts,'TR') && ~isempty(opts.TR) && ...
                (~isfield(opts,'TR_source') || strcmp(opts.TR_source,'explicit'))
            validateattributes(opts.TR,{'numeric'},{'scalar','real','finite','positive'});
            opts.TR_source = 'explicit';
        else
            [opts.TR, opts.TR_source] = headerTR(info);
            if isempty(opts.TR)
                if ~usejava('desktop') || (isfield(opts,'interactive') && ~opts.interactive)
                    error('seeVR:MissingTR','Supply opts.TR in seconds for "%s".',image_path);
                end
                answer = inputdlg({'Enter TR (seconds):'},'TR Required',1,{''});
                if isempty(answer), error('seeVR:SelectionCancelled','TR entry was cancelled.'); end
                opts.TR = str2double(answer{1});
                validateattributes(opts.TR,{'numeric'},{'scalar','real','finite','positive'});
                opts.TR_source = 'interactive';
            end
        end

        % Store info in MATLAB-native format
        opts.info.ts    = info;
        opts.tsDatatype = info.Datatype;

        % Initialize map info from timeseries (same structure as niftiinfo)
        opts.info.map = info;
        if isfield(opts.info.map, 'raw')
            opts.info.map.raw.dim(1)    = 3;
            opts.info.map.raw.dim(5)    = 1;
            opts.info.map.raw.pixdim(5) = 0;
        end
        if isfield(opts.info.map, 'PixelDimensions')
            opts.info.map.PixelDimensions = opts.info.ts.PixelDimensions(1:3);
        end
        if isfield(opts.info.map, 'ImageSize')
            opts.info.map.ImageSize = opts.info.ts.ImageSize(1:3);
        end
        opts = seeVRApplyDefaults(opts,struct('mapDatatype',floatingDatatype(info.Datatype)));

        % Store original scaling for ts/map/mask derived from this
        opts.originalScaling.ts   = origScale;
        opts.originalScaling.map  = origScale;
        opts.originalScaling.mask = origScale;

        %% ----------------- MASK ----------------- %%
    case 'mask'
        opts.source_files.mask = image_path;
        opts.info.mask = info;
        if isfield(opts.info.mask, 'MultiplicativeScaling')
            opts.info.mask.MultiplicativeScaling = 1;
        end
        opts.maskDatatype = info.Datatype;

        opts.originalScaling.mask = origScale;

        %% ----------------- MAP ----------------- %%
    case 'map'
        opts.source_files.map = image_path;
        opts.info.map    = info;
        opts = seeVRApplyDefaults(opts,struct('mapDatatype',floatingDatatype(info.Datatype)));

        opts.originalScaling.map = origScale;
        opts.voxelsize = voxDim;

        %% ----------------- IMAGE / ANATOMY / AUTO ------- %%
    otherwise  % {'auto','image','anat'}
        opts.voxelsize = voxDim;
        opts.imagepath       = pathname;
        opts.imagefile       = filename;
        opts.info.image      = info;
        opts.imageDatatype   = info.Datatype;

        opts.info.anat    = info;
        opts.anatDatatype = info.Datatype;

        opts.originalScaling.image = origScale;
        opts.originalScaling.anat  = origScale;
end
end

function [seconds, source] = headerTR(info)
seconds = [];
source = '';
if ~isfield(info,'TimeUnits') || numel(info.PixelDimensions) < 4
    return
end
value = info.PixelDimensions(4);
if ~isfinite(value) || value <= 0, return; end
switch lower(char(info.TimeUnits))
    case {'second','seconds'}
        scale = 1;
    case {'millisecond','milliseconds'}
        scale = 1/1000;
    case {'microsecond','microseconds'}
        scale = 1/1000000;
    otherwise
        return
end
seconds = double(value)*scale;
source = ['header_' lower(char(info.TimeUnits))];
end

function datatype = floatingDatatype(datatype)
if ~ismember(datatype,{'single','double'}), datatype = 'single'; end
end
