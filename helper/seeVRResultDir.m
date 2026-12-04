function opts = seeVRResultDir(opts, outputField, child, requireRoot)
%SEEVRRESULTDIR Resolve the result root and optionally a named subdirectory.
opts = seeVRInitOpts(opts);
if nargin < 4, requireRoot = false; end
if nargin < 2, outputField = ''; end
if ~isfield(opts,'resultsdir') || isempty(opts.resultsdir) || isequal(opts.resultsdir,"")
    if requireRoot
        error('seeVR:MissingResultsDir', 'Supply opts.resultsdir for this workflow.');
    end
    root = pwd;
    if isfield(opts,'savedir') && ~isempty(opts.savedir) && ~isequal(opts.savedir,"")
        root = opts.savedir;
    end
    opts.resultsdir = fullfile(root,'results');
end
opts.resultsdir = seeVRDirectory(opts.resultsdir);
if ~isempty(outputField)
    opts.(outputField) = seeVRDirectory(fullfile(opts.resultsdir,child));
end
end
