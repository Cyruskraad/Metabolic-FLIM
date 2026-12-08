classdef testCanonicalRunsIdentical < matlab.unittest.TestCase
    %TESTCANONICALRUNSIDENTICAL Run comparison used by the repeat check (I).
    %   Regression for 8 December 2026: a run folder reached through a
    %   symbolic link was compared on a wrong relative path, because a
    %   recursive DIR returns the resolved folder.

    properties (Constant)
        ToolDir = fileparts(fileparts(mfilename('fullpath')))
    end

    properties
        Root
    end

    methods (TestClassSetup)
        function addPaths(testCase)
            addpath(fullfile(testCase.ToolDir, 'src'));
        end
    end

    methods (TestMethodSetup)
        function makeRuns(testCase)
            testCase.Root = tempname;
            for run = {'a', 'b'}
                d = fullfile(testCase.Root, 'store', 'nested', run{1}, 'Field_1');
                mkdir(d);
                MainTable = table([1; 2], 'VariableNames', {'Value'}); %#ok<NASGU>
                save(fullfile(testCase.Root, 'store', 'nested', run{1}, 'MainTable.mat'), 'MainTable');
                imwrite(uint16([0 1; 2 2]), fullfile(d, 'Field_1_CellLabels.tif'));
            end
            testCase.addTeardown(@() rmdir(testCase.Root, 's'));
        end
    end

    methods (Test)
        function testIdenticalRunsByRealPath(testCase)
            base = fullfile(testCase.Root, 'store', 'nested');
            testCase.verifyTrue(canonicalRunsIdentical(fullfile(base, 'a'), fullfile(base, 'b')));
        end

        function testIdenticalRunsThroughSymbolicLink(testCase)
            testCase.assumeFalse(ispc, 'Symbolic links are created with ln -s.');
            link = fullfile(testCase.Root, 'ln');
            status = system(sprintf('ln -s "%s" "%s"', fullfile(testCase.Root, 'store', 'nested'), link));
            testCase.assumeEqual(status, 0, 'Could not create a symbolic link.');
            testCase.verifyTrue(canonicalRunsIdentical(fullfile(link, 'a'), fullfile(link, 'b')));
        end

        function testChangedLabelIsDetectedThroughSymbolicLink(testCase)
            testCase.assumeFalse(ispc, 'Symbolic links are created with ln -s.');
            imwrite(uint16([0 1; 2 3]), fullfile(testCase.Root, 'store', 'nested', 'b', ...
                'Field_1', 'Field_1_CellLabels.tif'));
            link = fullfile(testCase.Root, 'ln');
            status = system(sprintf('ln -s "%s" "%s"', fullfile(testCase.Root, 'store', 'nested'), link));
            testCase.assumeEqual(status, 0, 'Could not create a symbolic link.');
            testCase.verifyFalse(canonicalRunsIdentical(fullfile(link, 'a'), fullfile(link, 'b')));
        end
    end
end
