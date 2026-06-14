function exportCurrentFig(path, filename, fig)
% exportCurrentFig
% Robust exporter for both classic MATLAB figures and App Designer/uifigure
% figures. Uses print/exportgraphics for normal figures and exportapp for
% UI-component figures.

    if nargin < 3 || isempty(fig) || ~isvalid(fig)
        fig = gcf;
    end

    if ~exist(path, 'dir')
        mkdir(path);
    end

    % Remove extension if user accidentally included it
    [~, filenameOnly, ~] = fileparts(filename);

    pngFile = fullfile(path, [filenameOnly '.png']);
    pdfFile = fullfile(path, [filenameOnly '.pdf']);

    drawnow;

    % Detect whether this figure contains UI-style components
    containsUIComponents = false;

    try
        allChildren = findall(fig);
        for ii = 1:numel(allChildren)
            cls = class(allChildren(ii));

            if startsWith(cls, 'matlab.ui.control') || ...
               startsWith(cls, 'matlab.ui.container') || ...
               startsWith(cls, 'matlab.ui.layout') || ...
               isa(allChildren(ii), 'matlab.ui.control.UIAxes')
                containsUIComponents = true;
                break;
            end
        end
    catch
        containsUIComponents = true;
    end

    try
        if containsUIComponents
            % App Designer/uifigure export path
            % Note: exportapp exports what is visually shown on screen.
            exportapp(fig, pngFile);

            % PDF export for uifigure is version-dependent, so try it safely.
            try
                exportapp(fig, pdfFile);
            catch
                warning('PDF export with exportapp failed. PNG was saved successfully.');
            end

        else
            % Classic MATLAB figure export path
            try
                exportgraphics(fig, pngFile, 'Resolution', 600);
                exportgraphics(fig, pdfFile, 'ContentType', 'vector');
            catch
                print(fig, pngFile, '-dpng', '-r600');
                print(fig, pdfFile, '-dpdf', '-bestfit');
            end
        end

        fprintf('Exported figure to:\n  %s\n', pngFile);

    catch ME
        warning('Figure export failed: %s', ME.message);

        % Last-resort fallback: try exportapp even if detection failed
        try
            exportapp(fig, pngFile);
            fprintf('Exported figure using fallback exportapp:\n  %s\n', pngFile);
        catch ME2
            error('Could not export figure. Original error: %s\nFallback error: %s', ...
                ME.message, ME2.message);
        end
    end
end