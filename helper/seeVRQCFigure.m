function fig = seeVRQCFigure(opts, name, sizePixels)
%SEEVRQCFigure Create an owned figure using the intermediate QC style.
if nargin < 3, sizePixels = [900 500]; end
visibility = get(groot,'DefaultFigureVisible');
if isfield(opts,'qc_visible') && ~isempty(opts.qc_visible)
    if opts.qc_visible, visibility = 'on'; else, visibility = 'off'; end
end
fig = figure('Name',name,'NumberTitle','off','Color','white', ...
    'Units','pixels','Position',[100 100 sizePixels],'Visible',visibility);
end
