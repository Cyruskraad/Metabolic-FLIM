function cellField = generateCellField(imageSize_px, pixelSize_um, numCellsRange, cellDiameterRange_um, rngStream)
%GENERATECELLFIELD Lay out synthetic elliptical "cells" on a background.
%
%   CELLFIELD = GENERATECELLFIELD(IMAGESIZE_PX, PIXELSIZE_UM,
%   NUMCELLSRANGE, CELLDIAMETERRANGE_UM, RNGSTREAM) places a random number
%   of non-overlapping elliptical blobs (a simple, fast stand-in for real
%   cell morphology - enough shape/size variability and blob-vs-background
%   contrast to segment cleanly via Otsu thresholding, which is what
%   FLIM_Pipeline's classical segmentation fallback actually needs) inside
%   an IMAGESIZE_PX(1) x IMAGESIZE_PX(2) field, and returns a labeled mask
%   plus per-cell geometry.
%
%   Cell centers are chosen by rejection sampling (a simple Poisson-disc-
%   style approach: reject a candidate center if it is closer than the sum
%   of both cells' typical radii to any already-placed center), so cells
%   do not overlap and are reasonably spread out - this keeps downstream
%   segmentation well-posed (no touching-cell splitting problem, since
%   the classical Otsu+morphology fallback used when Cellpose/U-Net are
%   unavailable cannot separate touching blobs).
%
%   INPUTS
%       imageSize_px          - [rows, cols].
%       pixelSize_um          - scalar, physical pixel size (um/pixel).
%       numCellsRange         - [minCells, maxCells], number of cells to
%                               attempt to place (an integer is drawn
%                               uniformly in this range).
%       cellDiameterRange_um  - [minDiameter, maxDiameter], per-cell
%                               diameter in micrometers.
%       rngStream             - a RandStream, for reproducible placement.
%
%   OUTPUT CELLFIELD fields:
%       labeledMask   - double, same size as imageSize_px; 0 = background,
%                       k = pixels belonging to cell k (1-indexed).
%       numCells      - actual number of cells placed (may be less than
%                       the requested draw if the field fills up).
%       centers_px    - numCells x 2 array of [row, col] centers.
%       radii_px      - numCells x 2 array of [semiMajor, semiMinor] in
%                       pixels.
%
%   See also SIMULATECHANNELPARAMETERS, GENERATESYNTHETICDATASET.

rows = imageSize_px(1);
cols = imageSize_px(2);

targetNumCells = randi(rngStream, numCellsRange);

maxRadius_px = (cellDiameterRange_um(2) / 2) / pixelSize_um;
minRadius_px = (cellDiameterRange_um(1) / 2) / pixelSize_um;

margin = ceil(maxRadius_px) + 1;
maxAttempts = targetNumCells * 200;

centers = zeros(0, 2);
radii   = zeros(0, 2);
attempts = 0;

while size(centers, 1) < targetNumCells && attempts < maxAttempts
    attempts = attempts + 1;

    candidateCenter = [randRange(rngStream, margin, rows - margin), ...
                       randRange(rngStream, margin, cols - margin)];
    candidateSemiMajor = randRange(rngStream, minRadius_px, maxRadius_px);
    candidateSemiMinor = candidateSemiMajor * randRange(rngStream, 0.65, 1.0);

    if isempty(centers)
        farEnough = true;
    else
        dists = sqrt(sum((centers - candidateCenter) .^ 2, 2));
        requiredSpacing = radii(:, 1) + candidateSemiMajor + (0.3 * maxRadius_px);
        farEnough = all(dists > requiredSpacing);
    end

    if farEnough
        centers = [centers; candidateCenter]; %#ok<AGROW>
        radii   = [radii; candidateSemiMajor, candidateSemiMinor]; %#ok<AGROW>
    end
end

numCells = size(centers, 1);
labeledMask = zeros(rows, cols);

[colGrid, rowGrid] = meshgrid(1:cols, 1:rows);
for k = 1:numCells
    theta = randRange(rngStream, 0, pi);
    dr = rowGrid - centers(k, 1);
    dc = colGrid - centers(k, 2);
    rRot =  dr * cos(theta) + dc * sin(theta);
    cRot = -dr * sin(theta) + dc * cos(theta);
    inEllipse = (rRot / radii(k, 1)) .^ 2 + (cRot / radii(k, 2)) .^ 2 <= 1;
    % Later cells never overwrite earlier ones - placement already
    % guarantees no overlap, this is just a defensive guard.
    labeledMask(inEllipse & labeledMask == 0) = k;
end

cellField = struct();
cellField.labeledMask = labeledMask;
cellField.numCells    = numCells;
cellField.centers_px  = centers;
cellField.radii_px    = radii;

end

function v = randRange(rngStream, lo, hi)
v = lo + rand(rngStream) * (hi - lo);
end
