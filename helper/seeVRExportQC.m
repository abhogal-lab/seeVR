function [opts, files] = seeVRExportQC(fig, opts, stem, formats)
%SEEVREXPORTQC Style and export an owned intermediate figure.
if nargin < 4, formats = {'png','fig'}; end
if isfield(opts,'qc_pdf') && opts.qc_pdf && ~ismember('pdf',formats)
    formats{end+1} = 'pdf';
end
opts = seeVRResultDir(opts, 'plotdir', 'plotting');
if isfield(opts,'qc_label') && ~isempty(opts.qc_label)
    label = char(opts.qc_label);
    if isempty(regexp(label,'^[a-zA-Z0-9_-]+$','once'))
        error('seeVR:InvalidQCLabel', 'Use letters, numbers, underscores or hyphens in opts.qc_label.');
    end
    stem = [stem '_' label];
end
set(fig,'Color','white');
axesHandles = findall(fig,'Type','axes');
for ax = reshape(axesHandles,1,[])
    set(ax,'FontName','Helvetica','FontSize',10,'Box','off','LineWidth',0.75, ...
        'XColor',[0.18 0.21 0.24],'YColor',[0.18 0.21 0.24],'TickDir','out');
    ax.Title.Color = [0.12 0.16 0.20];
    if isempty(findobj(ax,'Type','image')) && strcmp(ax.Visible,'on')
        if strcmp(ax.XLimMode,'auto') && strcmp(ax.XScale,'linear')
            seeVRTightXLimits(ax);
        end
        ax.YGrid = 'on';
        ax.GridAlpha = 0.13;
    end
end
files = struct;
failures = 0;
for k = 1:numel(formats)
    ext = formats{k};
    path = fullfile(opts.plotdir,[stem '.' ext]);
    try
        switch ext
            case 'fig'
                savefig(fig,path);
            case 'png'
                exportgraphics(fig,path,'Resolution',300,'BackgroundColor','white');
            case 'pdf'
                exportgraphics(fig,path,'ContentType','vector','BackgroundColor','white');
            case 'svg'
                print(fig,path,'-dsvg');
            otherwise
                error('seeVR:InvalidQCFormat','Unsupported figure format: %s',ext);
        end
        files.(ext) = path;
    catch
        failures = failures + 1;
        warning('seeVR:QCExportFailed','Could not save "%s".',path);
    end
end
if ~isfield(opts,'qc_exports'), opts.qc_exports = struct; end
opts.qc_exports.(matlab.lang.makeValidName(stem)) = ...
    struct('saved',numel(fieldnames(files)),'failed',failures);
end
