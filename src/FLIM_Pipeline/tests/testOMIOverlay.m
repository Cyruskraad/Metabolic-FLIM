classdef testOMIOverlay < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testMinMaxAnnotationUsesOneMultilineTextObject(testCase)
            mask = zeros(128, 128, 'uint16');
            mask(20:45, 20:45) = 1;
            mask(70:105, 75:110) = 2;
            [x, y] = meshgrid(linspace(0, 1, 128));
            nadh = 100 + 50 .* x;
            fad = 80 + 40 .* y;

            fig = generateOMIOverlay(mask, [0.2, 0.8], nadh, fad, 1, 20);
            cleanup = onCleanup(@() close(fig)); %#ok<NASGU>
            omiAnnotation = findall(fig, 'Type', 'text', ...
                'Tag', 'OMIExtremaAnnotation');
            testCase.verifyNumElements(omiAnnotation, 1, ...
                ['Min/max must share one multiline text object so line spacing ' ...
                 'is renderer-controlled and cannot overlap in small TIFF exports.']);
            lines = string(omiAnnotation.String);
            testCase.verifyNumElements(lines, 2);
            testCase.verifyTrue(startsWith(lines(1), 'Min OMI:'));
            testCase.verifyTrue(startsWith(lines(2), 'Max OMI:'));
            testCase.verifyEqual(omiAnnotation.FontSize, 8);
        end
    end
end
