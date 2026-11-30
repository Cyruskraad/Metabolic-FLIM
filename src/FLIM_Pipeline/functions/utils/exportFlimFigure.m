function exportFlimFigure(fig, outputPath)
%EXPORTFLIMFIGURE Save a 300-DPI analytical figure without UI chrome.

if ~isscalar(fig) || ~isgraphics(fig, 'figure')
    error('exportFlimFigure:InvalidFigure', 'fig must be one valid figure handle.');
end
if ~(ischar(outputPath) || (isstring(outputPath) && isscalar(outputPath)))
    error('exportFlimFigure:InvalidPath', ...
        'outputPath must be a character vector or scalar string.');
end
outputPath = char(outputPath);
outputFolder = fileparts(outputPath);
if ~isempty(outputFolder) && ~isfolder(outputFolder)
    error('exportFlimFigure:OutputFolderMissing', ...
        'The output folder does not exist: %s', outputFolder);
end

axesHandles = findall(fig, 'Type', 'axes');
for idx = 1:numel(axesHandles)
    if isprop(axesHandles(idx), 'Toolbar') && ~isempty(axesHandles(idx).Toolbar)
        axesHandles(idx).Toolbar.Visible = 'off';
    end
end
drawnow;
exportgraphics(fig, outputPath, 'Resolution', 300, 'BackgroundColor', 'white');
end
