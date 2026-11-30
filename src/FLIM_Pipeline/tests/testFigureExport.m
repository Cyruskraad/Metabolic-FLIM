classdef testFigureExport < matlab.unittest.TestCase
    %TESTFIGUREEXPORT Saved analytical figures exclude interactive chrome.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testExportHidesAxesToolbarAndWritesTiff(testCase)
            fig = figure('Visible', 'off');
            testCase.addTeardown(@() close(fig));
            ax = axes(fig);
            plot(ax, 1:3, [1 4 2]);
            ax.Toolbar.Visible = 'on';
            outputRoot = tempname();
            mkdir(outputRoot);
            testCase.addTeardown(@() rmdir(outputRoot, 's'));
            outputPath = fullfile(outputRoot, 'figure.tiff');

            exportFlimFigure(fig, outputPath);

            testCase.verifyEqual(char(ax.Toolbar.Visible), 'off');
            testCase.verifyTrue(isfile(outputPath));
            info = imfinfo(outputPath);
            testCase.verifyGreaterThan(info.Width, 0);
            testCase.verifyGreaterThan(info.Height, 0);
        end
    end
end
