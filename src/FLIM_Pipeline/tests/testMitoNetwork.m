classdef testMitoNetwork < matlab.unittest.TestCase
    %TESTMITONETWORK Hand-computable regressions for graph-based network metrics.
    %
    % These tests deliberately use skeletons whose physical lengths and
    % topology can be calculated without relying on the implementation.  In
    % particular, they guard against the historical raster proxy in which
    % every skeleton pixel contributed one pixel of length and connected
    % components were reported as branches.

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        function testHorizontalSkeletonUsesEdgeLength(testCase)
            skeleton = false(1, 5);
            skeleton(1, 1:5) = true;
            stats = analyzeMitoNetwork(skeleton, skeleton, skeleton, 2);

            % Five pixels form four axial edges, not five pixel-lengths.
            testCase.verifyEqual(stats.networkLength_um, 8, 'AbsTol', 1e-12);
            testCase.verifyEqual(stats.branchLength_mean_um, 8, 'AbsTol', 1e-12);
            testCase.verifyEqual(stats.branchCount, 1);
            testCase.verifyEqual(stats.fragmentCount, 1);
            testCase.verifyEqual(stats.endpointCount, 2);
            testCase.verifyEqual(stats.junctionCount, 0);
            testCase.verifyTrue(stats.valid);
            testCase.verifyTrue(stats.hasEdges);

            % Historical values remain available only as explicitly marked
            % legacy proxies for direct compatibility comparisons.
            testCase.verifyEqual(stats.networkLength_legacy_um, 10, ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(stats.branchCount_legacy, 1);
        end

        function testDiagonalSkeletonUsesSqrtTwoEdgeLength(testCase)
            skeleton = false(5, 5);
            skeleton(sub2ind(size(skeleton), 1:5, 1:5)) = true;
            stats = analyzeMitoNetwork(skeleton, skeleton, skeleton, 0.5);

            expected = 4 * sqrt(2) * 0.5;
            testCase.verifyEqual(stats.networkLength_um, expected, ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(stats.branchLength_mean_um, expected, ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(stats.branchCount, 1);
            testCase.verifyEqual(stats.endpointCount, 2);
            testCase.verifyEqual(stats.networkLength_legacy_um, 2.5, ...
                'AbsTol', 1e-12);
        end

        function testConnectedYHasOneFragmentButThreeGraphBranches(testCase)
            skeleton = false(7, 7);
            skeleton(2:4, 4) = true;
            skeleton(4, 2:6) = true;
            skeleton(5:6, 4) = true;
            stats = analyzeMitoNetwork(skeleton, skeleton, skeleton, 1);

            % Four arms meet in one junction in this discrete Y/plus
            % skeleton.  It is one connected component but four terminal
            % graph paths; the old component-as-branch definition would
            % report one branch.
            testCase.verifyEqual(stats.fragmentCount, 1);
            testCase.verifyEqual(stats.branchCount, 4);
            testCase.verifyEqual(stats.junctionCount, 1);
            testCase.verifyEqual(stats.endpointCount, 4);
            testCase.verifyEqual(stats.networkLength_um, 8, ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(stats.branchLength_mean_um, 2, ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(stats.branchCount_legacy, 1);
        end

        function testDisconnectedComponentsRemainSeparateFragments(testCase)
            skeleton = false(7, 10);
            skeleton(2, 2:4) = true;
            skeleton(6, 7:10) = true;
            stats = analyzeMitoNetwork(skeleton, skeleton, true(size(skeleton)), 1);

            testCase.verifyEqual(stats.fragmentCount, 2);
            testCase.verifyEqual(stats.branchCount, 2);
            testCase.verifyEqual(stats.endpointCount, 4);
            testCase.verifyEqual(stats.networkLength_um, 5, ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(stats.branchLength_mean_um, 2.5, ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(stats.fragmentationIndex, 2 / 5, ...
                'AbsTol', 1e-12);
        end

        function testAdjacentJunctionPixelsCountAsOneJunctionCluster(testCase)
            % Three degree>=3 pixels form one 8-connected junction cluster
            % around a small 2-by-2 digital junction.  Counting branchpoint
            % pixels would overstate the number of biological junctions.
            skeleton = false(8, 8);
            skeleton(3, 4) = true;       % top arm
            skeleton(4, 3:6) = true;     % left/central/right arms
            skeleton(5, 4:5) = true;     % second junction row
            skeleton(6, 4) = true;       % bottom arm

            stats = analyzeMitoNetwork(skeleton, skeleton, skeleton, 1);

            testCase.verifyEqual(stats.junctionCount, 1);
            testCase.verifyEqual(stats.endpointCount, 4);
            testCase.verifyEqual(stats.fragmentCount, 1);
            testCase.verifyEqual(stats.branchCount, 5);
            testCase.verifyEqual(stats.networkLength_um, 8, ...
                'AbsTol', 1e-12);
        end

        function testTerminalFreeLoopIsOneGraphBranch(testCase)
            % A one-pixel-wide 3-by-3 square has no endpoints or junctions.
            % Its eight axial edges form one closed graph path.
            skeleton = false(5, 5);
            skeleton(2, 2:4) = true;
            skeleton(4, 2:4) = true;
            skeleton(2:4, [2, 4]) = true;

            stats = analyzeMitoNetwork(skeleton, skeleton, skeleton, 1);

            testCase.verifyEqual(stats.networkLength_um, 8, ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(stats.branchCount, 1);
            testCase.verifyEqual(stats.branchLength_mean_um, 8, ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(stats.fragmentCount, 1);
            testCase.verifyEqual(stats.endpointCount, 0);
            testCase.verifyEqual(stats.junctionCount, 0);
        end

        function testEmptySkeletonIsMeasuredButHasNoEdges(testCase)
            skeleton = false(4, 4);
            stats = analyzeMitoNetwork(skeleton, skeleton, true(size(skeleton)), 1);

            testCase.verifyTrue(stats.valid);
            testCase.verifyFalse(stats.hasEdges);
            testCase.verifyEqual(stats.networkLength_um, 0);
            testCase.verifyEqual(stats.branchCount, 0);
            testCase.verifyEqual(stats.fragmentCount, 0);
            testCase.verifyTrue(isnan(stats.branchLength_mean_um));
            testCase.verifyTrue(isnan(stats.fragmentationIndex));
        end

        function testMismatchedMasksFailClosed(testCase)
            testCase.verifyError(@() analyzeMitoNetwork(false(3, 3), ...
                false(3, 4), false(3, 3), 1), ...
                'analyzeMitoNetwork:DimensionMismatch');
        end

        function testSkeletonOutsideMitoMaskFailsClosed(testCase)
            mitoMask = false(3, 3);
            skeleton = false(3, 3);
            skeleton(2, 2) = true;
            testCase.verifyError(@() analyzeMitoNetwork(mitoMask, skeleton, ...
                true(size(mitoMask)), 1), ...
                'analyzeMitoNetwork:SkeletonOutsideMask');
        end

    end
end
