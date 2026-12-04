function info = seeVRNiftiInfo(data, info, timeInfo)
%SEEVRNIFTIINFO Match generated data while retaining spatial reference metadata.
info.ImageSize = size(data);
dims = numel(info.ImageSize);
pixel = info.PixelDimensions;
pixel(end+1:dims) = 1;
if dims == 4 && nargin >= 3 && numel(timeInfo.PixelDimensions) >= 4
    pixel(4) = timeInfo.PixelDimensions(4);
    if isfield(timeInfo,'TimeUnits'), info.TimeUnits = timeInfo.TimeUnits; end
end
info.PixelDimensions = pixel(1:dims);
info.Datatype = class(data);
switch class(data)
    case {'double','int64','uint64'}
        info.BitsPerPixel = 64;
    case {'single','int32','uint32'}
        info.BitsPerPixel = 32;
    case {'int16','uint16'}
        info.BitsPerPixel = 16;
    case {'int8','uint8'}
        info.BitsPerPixel = 8;
    otherwise
        error('seeVR:NiftiDatatype','Unsupported NIfTI datatype %s.',class(data));
end
if isfield(info,'raw'), info = rmfield(info,'raw'); end
end
