function metrics = scoreSegmentationAgainstGroundTruth(predictedMask, groundTruthMask, iouThreshold)
%SCORESEGMENTATIONAGAINSTGROUNDTRUTH Object-level segmentation accuracy metrics.
%
%   metrics = scoreSegmentationAgainstGroundTruth(predictedMask, groundTruthMask, iouThreshold)
%
%   Compares a predicted instance/labeled mask against a ground-truth
%   instance/labeled mask, object by object - NOT a pixel-level accuracy
%   score. Built (2026-08-30) in response to an external review's item 7
%   ("Segmentation has not been scientifically validated... Publication
%   requires... object-level precision/recall, Dice/IoU, split/merge
%   error, count bias"). This function provides the SCORING machinery;
%   it does not, and cannot, provide the ground-truth annotations
%   themselves - see the "SCOPE" note below.
%
%   METHOD
%     1. Both inputs are relabeled via BWLABEL if not already uniquely
%        labeled (a plain logical mask is treated as one label per
%        connected component).
%     2. The full predicted-x-ground-truth IoU (Intersection-over-Union)
%        matrix is computed.
%     3. Objects are matched via GREEDY best-IoU-first assignment (highest
%        IoU pair first, then the next-highest among remaining
%        unmatched objects, etc.) subject to IOUTHRESHOLD - the standard,
%        widely-used evaluation protocol for instance segmentation
%        benchmarks (e.g. COCO-style, Cellpose's own benchmark), NOT the
%        Hungarian/optimal-assignment algorithm (greedy is simpler,
%        deterministic, and standard practice for this exact use case;
%        differs from optimal assignment only in pathological
%        many-way-tie cases).
%     4. TP = matched pairs (IoU >= IOUTHRESHOLD). FP = predicted objects
%        with no qualifying match (candidate over-segmentation/spurious
%        detections). FN = ground-truth objects with no qualifying match
%        (candidate missed/under-segmented objects).
%     5. SPLIT ERRORS: a ground-truth object that overlaps 2+ predicted
%        objects each by >=50% of the PREDICTED object's own area (i.e.
%        the ground-truth object was split into multiple predicted
%        pieces). MERGE ERRORS: a predicted object that overlaps 2+
%        ground-truth objects each by >=50% of the GROUND-TRUTH object's
%        own area (i.e. multiple ground-truth objects were merged into
%        one predicted piece). These are reported as instance LISTS (not
%        just counts) so a reviewer can inspect exactly which objects.
%
%   SCOPE (what this function does NOT do - read before treating a run of
%   this function as "segmentation validated"): this is scoring
%   machinery only. It requires REAL ground-truth annotations - ideally
%   produced by a human expert BLINDED to which pipeline version/setting
%   produced any given image, with inter-rater agreement checked against
%   a second independent annotator - to mean anything as validation
%   evidence. No such annotation set exists yet for this project; this
%   function was written specifically so that scoring is ready the
%   moment one does, not to imply annotation has happened. See
%   VALIDATION_REPORT.md's "External review response: item 7" section
%   for the current, honest state of what has and has not been done.
%
%   INPUTS
%       predictedMask   - labeled or logical 2-D mask (the pipeline's
%                         segmentation output for one image).
%       groundTruthMask - labeled or logical 2-D mask, same size, the
%                         reference/annotated segmentation for the SAME
%                         image.
%       iouThreshold    - (optional) scalar in (0,1], IoU threshold for a
%                         match to count as a true positive. Default 0.5
%                         (the standard convention).
%
%   OUTPUT METRICS fields:
%       numPredicted, numGroundTruth - object counts.
%       countBias         - (numPredicted - numGroundTruth) / max(numGroundTruth, 1).
%                            Positive = over-counting, negative = under-counting.
%       truePositives, falsePositives, falseNegatives - counts (see METHOD).
%       precision         - truePositives / (truePositives + falsePositives).
%                            NaN if the denominator is 0.
%       recall            - truePositives / (truePositives + falseNegatives).
%                            NaN if the denominator is 0.
%       f1                - harmonic mean of precision/recall. NaN if
%                            either input is NaN or both are 0.
%       matchedIoU        - 1xN vector of IoU values for each matched
%                            (TP) pair, N = truePositives.
%       matchedDice       - 1xN vector of Dice (= 2*IoU/(1+IoU)) for each
%                            matched pair.
%       meanIoU, meanDice - mean of the above (NaN if no matches).
%       matchedPairs      - Nx2 [groundTruthLabel, predictedLabel] for each
%                            matched pair, in the same order as matchedIoU
%                            (added 2026-12-02 so endpoint values can be
%                            compared cell by cell between the two masks).
%       splitErrors       - struct array, one per ground-truth object
%                            split across 2+ predicted objects: fields
%                            .groundTruthLabel, .predictedLabels (vector).
%       mergeErrors       - struct array, one per predicted object merging
%                            2+ ground-truth objects: fields
%                            .predictedLabel, .groundTruthLabels (vector).
%       numSplitErrors, numMergeErrors - convenience counts.
%
%   See also BWLABEL, BWCONNCOMP.

    if nargin < 3 || isempty(iouThreshold)
        iouThreshold = 0.5;
    end

    predLabeled = ensureLabeled(predictedMask);
    gtLabeled = ensureLabeled(groundTruthMask);

    predLabels = setdiff(unique(predLabeled(:)), 0);
    gtLabels = setdiff(unique(gtLabeled(:)), 0);
    nPred = numel(predLabels);
    nGT = numel(gtLabels);

    metrics = struct();
    metrics.numPredicted = nPred;
    metrics.numGroundTruth = nGT;
    metrics.countBias = (nPred - nGT) / max(nGT, 1);

    % ---- IoU matrix (nGT x nPred) ----
    iouMatrix = zeros(nGT, nPred);
    predAreas = zeros(1, nPred);
    gtAreas = zeros(1, nGT);
    for p = 1:nPred
        predAreas(p) = nnz(predLabeled == predLabels(p));
    end
    for g = 1:nGT
        gtMaskG = (gtLabeled == gtLabels(g));
        gtAreas(g) = nnz(gtMaskG);
        for p = 1:nPred
            predMaskP = (predLabeled == predLabels(p));
            inter = nnz(gtMaskG & predMaskP);
            if inter == 0
                continue;
            end
            unionArea = gtAreas(g) + predAreas(p) - inter;
            iouMatrix(g, p) = inter / unionArea;
        end
    end

    % ---- Greedy best-IoU-first matching ----
    % BUG FIX (found via the empty-prediction test case): with nPred==0 or
    % nGT==0, workingIoU(:) is empty, so max(...) returns [] for BOTH
    % outputs - "if maxVal <= 0" on an empty value is itself empty (never
    % true in an `if`), so the loop never terminated and then crashed
    % trying to assign an empty maxVal into matchedIoU. Guarded explicitly
    % - with no objects on one side, there is nothing to match at all.
    matchedGT = false(1, nGT);
    matchedPred = false(1, nPred);
    matchedIoU = [];
    matchedPairs = zeros(0, 2);
    if nGT > 0 && nPred > 0
        workingIoU = iouMatrix;
        workingIoU(workingIoU < iouThreshold) = 0;
        while true
            [maxVal, linIdx] = max(workingIoU(:));
            if isempty(maxVal) || maxVal <= 0
                break;
            end
            [g, p] = ind2sub(size(workingIoU), linIdx);
            matchedGT(g) = true;
            matchedPred(p) = true;
            matchedIoU(end+1) = maxVal; %#ok<AGROW>
            matchedPairs(end+1, :) = [double(gtLabels(g)), double(predLabels(p))]; %#ok<AGROW>
            workingIoU(g, :) = 0;
            workingIoU(:, p) = 0;
        end
    end

    tp = numel(matchedIoU);
    fp = nPred - tp;
    fn = nGT - tp;

    metrics.truePositives = tp;
    metrics.falsePositives = fp;
    metrics.falseNegatives = fn;
    metrics.precision = ratioOrNaN(tp, tp + fp);
    metrics.recall = ratioOrNaN(tp, tp + fn);
    if isnan(metrics.precision) || isnan(metrics.recall) || (metrics.precision + metrics.recall) == 0
        metrics.f1 = NaN;
    else
        metrics.f1 = 2 * metrics.precision * metrics.recall / (metrics.precision + metrics.recall);
    end

    metrics.matchedIoU = matchedIoU;
    metrics.matchedPairs = matchedPairs;
    metrics.matchedDice = 2 * matchedIoU ./ (1 + matchedIoU);
    metrics.meanIoU = meanOrNaN(matchedIoU);
    metrics.meanDice = meanOrNaN(metrics.matchedDice);

    % ---- Split/merge error detection (>=50% overlap rule, see METHOD) ----
    splitErrors = struct('groundTruthLabel', {}, 'predictedLabels', {});
    for g = 1:nGT
        overlappingPred = find(iouMatrix(g, :) > 0);
        contributingPred = overlappingPred(arrayfun(@(p) ...
            nnz((gtLabeled == gtLabels(g)) & (predLabeled == predLabels(p))) >= 0.5 * predAreas(p), ...
            overlappingPred));
        if numel(contributingPred) >= 2
            splitErrors(end+1) = struct('groundTruthLabel', gtLabels(g), ...
                'predictedLabels', predLabels(contributingPred)); %#ok<AGROW>
        end
    end

    mergeErrors = struct('predictedLabel', {}, 'groundTruthLabels', {});
    for p = 1:nPred
        overlappingGT = find(iouMatrix(:, p) > 0)';
        contributingGT = overlappingGT(arrayfun(@(g) ...
            nnz((gtLabeled == gtLabels(g)) & (predLabeled == predLabels(p))) >= 0.5 * gtAreas(g), ...
            overlappingGT));
        if numel(contributingGT) >= 2
            mergeErrors(end+1) = struct('predictedLabel', predLabels(p), ...
                'groundTruthLabels', gtLabels(contributingGT)); %#ok<AGROW>
        end
    end

    metrics.splitErrors = splitErrors;
    metrics.mergeErrors = mergeErrors;
    metrics.numSplitErrors = numel(splitErrors);
    metrics.numMergeErrors = numel(mergeErrors);
end

function labeled = ensureLabeled(mask)
if islogical(mask)
    labeled = bwlabel(mask);
else
    labeled = mask;
end
end

function v = ratioOrNaN(num, denom)
if denom == 0
    v = NaN;
else
    v = num / denom;
end
end

function v = meanOrNaN(x)
if isempty(x)
    v = NaN;
else
    v = mean(x);
end
end
