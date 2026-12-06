classdef testBackendGitProvenance < matlab.unittest.TestCase
    %TESTBACKENDGITPROVENANCE Git identity belongs to the backend source.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)
        function testUntrackedExtractInsideUnrelatedRepoHasNoGitCommit(testCase)
            repo = testCase.makeRepository();
            source = fullfile(repo, 'untracked extract', 'FLIM_Pipeline');
            mkdir(source);
            testCase.writeFile(fullfile(source, 'run_flim_analysis.m'));
            testCase.verifyEmpty(getBackendGitCommit(source));
        end

        function testTrackedSourceReportsContainingRepositoryCommit(testCase)
            repo = testCase.makeRepository();
            source = fullfile(repo, 'source with spaces');
            mkdir(source);
            testCase.writeFile(fullfile(source, 'run_flim_analysis.m'));
            [status, ~] = system(sprintf('git -C "%s" add -- "source with spaces/run_flim_analysis.m"', repo));
            testCase.assertEqual(status, 0);
            [status, ~] = system(sprintf(['git -C "%s" -c user.name=Test -c user.email=test@example.invalid ' ...
                'commit -q -m "tracked backend"'], repo));
            testCase.assertEqual(status, 0);
            [status, expected] = system(sprintf('git -C "%s" rev-parse HEAD', repo));
            testCase.assertEqual(status, 0);
            testCase.verifyEqual(getBackendGitCommit(source), strtrim(expected));
        end

        function testNewlyStagedSourceAbsentFromHeadHasNoCommit(testCase)
            repo = testCase.makeRepository();
            source = fullfile(repo, 'staged copy'); mkdir(source);
            testCase.writeFile(fullfile(source, 'run_flim_analysis.m'));
            [status, ~] = system(sprintf('git -C "%s" add -- "staged copy/run_flim_analysis.m"', repo));
            testCase.assertEqual(status, 0);
            testCase.verifyEmpty(getBackendGitCommit(source));
        end

        function testCurrentLinkedWorktreeReportsItsCommit(testCase)
            source = fileparts(fileparts(mfilename('fullpath')));
            [status, expected] = system(sprintf('git -C "%s" rev-parse HEAD', source));
            testCase.assumeEqual(status, 0, 'This test requires a Git checkout.');
            testCase.verifyEqual(getBackendGitCommit(source), strtrim(expected));
        end

        function testUnpackagedSourceWithoutGitHasNoCommit(testCase)
            root = tempname(); mkdir(root);
            testCase.addTeardown(@() rmdir(root, 's'));
            testCase.writeFile(fullfile(root, 'run_flim_analysis.m'));
            testCase.verifyEmpty(getBackendGitCommit(root));
        end
    end

    methods (Access = private)
        function repo = makeRepository(testCase)
            repo = tempname(); mkdir(repo);
            testCase.addTeardown(@() rmdir(repo, 's'));
            [status, ~] = system(sprintf('git init -q "%s"', repo));
            testCase.assumeEqual(status, 0, 'Git is required for this test.');
            testCase.writeFile(fullfile(repo, 'sentinel.txt'));
            [status, ~] = system(sprintf('git -C "%s" add -- sentinel.txt', repo));
            testCase.assertEqual(status, 0);
            [status, ~] = system(sprintf(['git -C "%s" -c user.name=Test -c user.email=test@example.invalid ' ...
                'commit -q -m "fixture"'], repo));
            testCase.assertEqual(status, 0);
        end

        function writeFile(testCase, path)
            file = fopen(path, 'w');
            testCase.assertGreaterThan(file, 0);
            fclose(file);
        end
    end
end
