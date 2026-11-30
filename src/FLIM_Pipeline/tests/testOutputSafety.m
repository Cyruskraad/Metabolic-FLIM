classdef testOutputSafety < matlab.unittest.TestCase
    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testNonemptyOutputRootRejectsNestedDirectory(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            mkdir(fullfile(fixture.Folder, 'stale_partial_sample'));

            testCase.verifyError(@() validateOutputRootForRun(fixture.Folder, false), ...
                'validateOutputRootForRun:AlreadyInUse');
        end

        function testEmptyOutputRootIsAccepted(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            validateOutputRootForRun(fixture.Folder, false);
        end

        function testExplicitReuseRejectsNonemptyRootWithoutChangingIt(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            staleArtifact = fullfile(fixture.Folder, 'StatisticalResults.mat');
            marker = uint8('historical-result-marker');
            fid = fopen(staleArtifact, 'w');
            testCase.assertGreaterThan(fid, 0);
            cleanup = onCleanup(@() fclose(fid));
            fwrite(fid, marker, 'uint8');
            clear cleanup

            testCase.verifyError(@() validateOutputRootForRun(fixture.Folder, true), ...
                'validateOutputRootForRun:ReuseUnsupported');
            testCase.verifyEqual(fileread(staleArtifact), char(marker));
        end

        function testExplicitReuseStillAcceptsEmptyExistingRoot(testCase)
            import matlab.unittest.fixtures.TemporaryFolderFixture
            fixture = testCase.applyFixture(TemporaryFolderFixture);
            validateOutputRootForRun(fixture.Folder, true);
        end

        function testSanitizedSampleIdentifierCollisionIsRejected(testCase)
            testCase.verifyError(@() assertNoSanitizedIdentifierCollisions( ...
                {'A-B', 'A_B'}, 'sample labels'), ...
                'assertNoSanitizedIdentifierCollisions:Collision');
        end

        function testDistinctSanitizedIdentifiersAreAccepted(testCase)
            assertNoSanitizedIdentifierCollisions({'A-B', 'C_D'}, 'sample labels');
        end
    end
end
