function [image, info, opts] = loadMask(pathname, filename, opts)
if nargin < 3, opts = struct(); end
opts = seeVRInitOpts(opts);
warningCleanup = seeVRSuppressWarnings(); %#ok<NASGU>
if isfield(opts,'verbose'); else opts.verbose = 0; end
if ~ispc
    if filename(end) == char(10); filename(end) = []; end
end

image_path = fullfile(pathname,filename);
info = niftiinfo(image_path);
image = niftiread(image_path);

%generate mask info
opts.info.mask = info;
opts.info.mask.MultiplicativeScaling = 1;
opts.niiwrite = 1;
opts.maskDatatype = info.Datatype;

end


