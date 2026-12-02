classdef testSegmentationValidation < matlab.unittest.TestCase
    %TESTSEGMENTATIONVALIDATION Tests for SCORESEGMENTATIONAGAINSTGROUNDTRUTH.m
    %(2026-08-30, external review item 7).
    %
    %   Each case has a hand-computable expected result on small synthetic
    %   masks - see the function's own header for the full metric
    %   definitions and the SCOPE note on what real validation still
    %   requires (real ground-truth annotations, which this test suite
    %   does not and cannot provide).

    methods (TestClassSetup)
        function addPaths(~)
            addPipelinePaths();
        end
    end

    methods (Test)

        function testPerfectMatch(testCase)
            gt = zeros(20, 20);
            gt(1:5, 1:5) = 1;
            gt(10:15, 10:15) = 2;
            pred = gt;
            m = scoreSegmentationAgainstGroundTruth(pred, gt);
            testCase.verifyEqual(m.truePositives, 2);
            testCase.verifyEqual(m.falsePositives, 0);
            testCase.verifyEqual(m.falseNegatives, 0);
            testCase.verifyEqual(m.precision, 1);
            testCase.verifyEqual(m.recall, 1);
            testCase.verifyEqual(m.meanIoU, 1, 'AbsTol', 1e-12);
            testCase.verifyEqual(m.countBias, 0);
        end

        function testSplitErrorDetected(testCase)
            % One 10x10 ground-truth object predicted as 2 non-overlapping
            % halves (50 px each) covering the same total area - a
            % textbook over-segmentation (split) error.
            gt = zeros(20, 20);
            gt(1:10, 1:10) = 1;
            pred = zeros(20, 20);
            pred(1:5, 1:10) = 1;
            pred(6:10, 1:10) = 2;
            m = scoreSegmentationAgainstGroundTruth(pred, gt);
            testCase.verifyEqual(m.numSplitErrors, 1);
            testCase.verifyEqual(m.numMergeErrors, 0);
            testCase.verifyEqual(m.splitErrors(1).groundTruthLabel, 1);
            testCase.verifyEqual(sort(m.splitErrors(1).predictedLabels(:)), [1; 2]);
            % Each half has exactly IoU=0.5 against the whole GT object -
            % the default threshold (0.5) means one qualifies as a match
            % (greedy best-IoU-first), the other is a false positive.
            testCase.verifyEqual(m.truePositives, 1);
            testCase.verifyEqual(m.falsePositives, 1);
            testCase.verifyEqual(m.falseNegatives, 0);
        end

        function testMergeErrorDetected(testCase)
            % Two ground-truth objects predicted as a single merged object
            % - a textbook under-segmentation (merge) error.
            gt = zeros(20, 20);
            gt(1:5, 1:10) = 1;
            gt(6:10, 1:10) = 2;
            pred = zeros(20, 20);
            pred(1:10, 1:10) = 1;
            m = scoreSegmentationAgainstGroundTruth(pred, gt);
            testCase.verifyEqual(m.numSplitErrors, 0);
            testCase.verifyEqual(m.numMergeErrors, 1);
            testCase.verifyEqual(m.mergeErrors(1).predictedLabel, 1);
            testCase.verifyEqual(sort(m.mergeErrors(1).groundTruthLabels(:)), [1; 2]);
        end

        function testSpuriousObjectLowersPrecisionOnly(testCase)
            % One real object correctly matched, plus one spurious
            % (false-positive) predicted object with no ground-truth
            % counterpart - must hurt precision, not recall.
            gt = zeros(20, 20);
            gt(1:5, 1:5) = 1;
            pred = zeros(20, 20);
            pred(1:5, 1:5) = 1;
            pred(15:18, 15:18) = 2;
            m = scoreSegmentationAgainstGroundTruth(pred, gt);
            testCase.verifyEqual(m.countBias, 1.0);
            testCase.verifyEqual(m.precision, 0.5);
            testCase.verifyEqual(m.recall, 1.0);
        end

        function testMissedObjectLowersRecallOnly(testCase)
            % Symmetric to the above: a ground-truth object with no
            % predicted counterpart must hurt recall, not precision.
            gt = zeros(20, 20);
            gt(1:5, 1:5) = 1;
            gt(15:18, 15:18) = 2;
            pred = zeros(20, 20);
            pred(1:5, 1:5) = 1;
            m = scoreSegmentationAgainstGroundTruth(pred, gt);
            testCase.verifyEqual(m.countBias, -0.5);
            testCase.verifyEqual(m.precision, 1.0);
            testCase.verifyEqual(m.recall, 0.5);
        end

        function testMatchedPairsIdentifyLabels(testCase)
            % Labels are deliberately non-consecutive and differ between
            % the two masks, so the pairs must report the original label
            % values, not indices.
            gt = zeros(20, 20);
            gt(1:5, 1:5) = 7;
            gt(10:15, 10:15) = 3;
            pred = zeros(20, 20);
            pred(1:5, 1:5) = 12;
            pred(10:15, 10:14) = 40;
            pred(18:20, 18:20) = 5;
            m = scoreSegmentationAgainstGroundTruth(pred, gt);
            testCase.verifyEqual(size(m.matchedPairs), [2 2]);
            testCase.verifyEqual(sortrows(m.matchedPairs), [3 40; 7 12]);
            testCase.verifyEqual(numel(m.matchedIoU), size(m.matchedPairs, 1));
            empty = scoreSegmentationAgainstGroundTruth(zeros(20, 20), gt);
            testCase.verifyEqual(size(empty.matchedPairs), [0 2]);
        end

        function testEmptyPredictionAllFalseNegatives(testCase)
            gt = zeros(20, 20);
            gt(1:5, 1:5) = 1;
            pred = zeros(20, 20);
            m = scoreSegmentationAgainstGroundTruth(pred, gt);
            testCase.verifyEqual(m.numPredicted, 0);
            testCase.verifyEqual(m.falseNegatives, 1);
            testCase.verifyTrue(isnan(m.precision), 'Precision is undefined (0/0) with no predictions.');
            testCase.verifyEqual(m.recall, 0);
        end

    end

end
