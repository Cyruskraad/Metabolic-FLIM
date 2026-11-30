function cellMask = splitTouchingCellsByNucleus(cellMask, nucleiMask)
%SPLITTOUCHINGCELLSBYNUCLEUS Nucleus-seeded marker-controlled watershed
%split of touching/merged whole-cell blobs into separate instances
%(2026-08-30 - new; no equivalent exists in the original scripts or the
%U-Net segmentation dependency itself, which has no instance-separation
%mechanism of its own - see SEGMENTHIGHRESCELLS.m's header).
%
%   cellMask = splitTouchingCellsByNucleus(cellMask, nucleiMask)
%
%   U-Net's raw CELLMASK output is semantic, not instance-aware: two
%   touching cells are one connected blob unless something splits them
%   afterward. Unlike the low-res branch (SEGMENTLOWRESCELLS.m's
%   restored watershed, which has no per-instance markers to work from
%   and must rely on shape alone via h-minima suppression), high-res
%   already has a separately-segmented NUCLEIMASK - generally far more
%   reliable to separate than whole cells, since nuclei are smaller,
%   rounder, and touch each other far less often. Using each nucleus'
%   connected component as a hard watershed MARKER (via IMIMPOSEMIN,
%   MATLAB's standard marker-controlled-watershed function) is more
%   robust than a blind distance-transform split: the number of markers
%   directly controls the number of resulting basins, with no separate
%   sensitivity parameter to tune the way the low-res branch's HMINIMA
%   is.
%
%   FACTORED OUT (2026-08-30) into its own file from SEGMENTHIGHRESCELLS.m
%   (where it was originally a local helper) so it can be unit-tested
%   directly on synthetic data without requiring the real U-Net
%   dependency - pure refactor, the algorithm itself is unchanged; see
%   TESTWATERSHEDSPLITTING.m.
%
%   IMPLEMENTATION NOTE: uses the SAME boundary-preservation fix
%   discovered and verified for the low-res branch (see
%   FILTERANDPACKAGELOWRESSEGMENTATION.m's header for the full
%   explanation and synthetic-test evidence) - naively zeroing every
%   watershed ridge pixel erodes the mask's TRUE outer boundary, not
%   just the true internal split, since WATERSHED draws a ridge at every
%   basin-to-basin transition including foreground-to-background. Fixed
%   here identically: nearest-neighbor label propagation to restore the
%   true outer boundary, then clearing only pixels adjacent to a
%   DIFFERENT nonzero label (a true internal seam), plus a small
%   stray-fragment cleanup. Verified on a synthetic two-touching-cells-
%   with-separate-nuclei test: correctly splits into 2 (98% area
%   preserved), and a single cell with a single nucleus correctly stays
%   unsplit - see VALIDATION_REPORT.md for the full tuning evidence and
%   real-data results.
%
%   PER-COMPONENT PROCESSING (found necessary via real-data testing, not
%   assumed): running IMIMPOSEMIN/WATERSHED once across the WHOLE image
%   is NOT safe when CELLMASK has multiple, already-separate (non-
%   touching) connected components - real testing found this spuriously
%   merged an entire single-nucleus cell into the BACKGROUND'S basin
%   (background has no marker of its own, so with only foreground
%   nucleus markers supplied, WATERSHED can arbitrarily fold an unrelated
%   disconnected cell into the same basin as the background, corrupting
%   a cell that had nothing to do with the touching-cell case this
%   function exists to fix). Fixed by processing each connected component
%   of CELLMASK INDEPENDENTLY: a component containing FEWER THAN 2
%   nucleus markers is passed through completely unchanged (0 markers =
%   nothing to split against; 1 marker = already a single, correctly-
%   identified cell - not a case a split could help); only a component
%   with 2+ markers is a genuine touching-cell candidate and gets the
%   watershed treatment, fully isolated from every other component so it
%   cannot be affected by (or affect) an unrelated cell elsewhere in the
%   image. Verified: the real ExampleCells_Control2 sample that exposed the
%   global-processing bug (2 separate single-nucleus cells) now comes
%   back with 100% area preservation and exactly 2 components, no
%   spurious split - see VALIDATION_REPORT.md for the full before/after
%   evidence.
%
%   Inputs / outputs: CELLMASK and NUCLEIMASK are logical, same size,
%   whole-image; returns the split CELLMASK (logical), same size.
%
%   See also SEGMENTHIGHRESCELLS, GETDEFAULTCONFIG.

if ~any(cellMask(:)) || ~any(nucleiMask(:))
    return;
end

CC = bwconncomp(cellMask);
outputMask = false(size(cellMask));

for k = 1:CC.NumObjects
    thisComponent = false(size(cellMask));
    thisComponent(CC.PixelIdxList{k}) = true;
    thisNuclei = nucleiMask & thisComponent;

    % Fewer than 2 nucleus markers in this component: nothing to split
    % against (0) or already a single, correctly-identified cell (1) -
    % pass through completely unchanged (see PER-COMPONENT PROCESSING
    % above for why this component must be isolated from every other one
    % rather than processed via one whole-image watershed call).
    if bwconncomp(thisNuclei).NumObjects < 2
        outputMask(thisComponent) = true;
        continue;
    end

    D = -bwdist(~thisComponent);
    D(~thisComponent) = -Inf;
    D = imimposemin(D, thisNuclei);
    Ld = watershed(D);
    Ld(~thisComponent) = 0;

    % Fill ridge-line/boundary pixels back in from their nearest labeled
    % basin - restores the TRUE outer boundary (see IMPLEMENTATION NOTE).
    [~, nearestIdx] = bwdist(Ld > 0);
    propagated = zeros(size(cellMask));
    propagated(thisComponent) = Ld(nearestIdx(thisComponent));

    % A true internal seam is a pixel adjacent to a DIFFERENT nonzero
    % label (never true at the outer boundary).
    up    = [propagated(1,:);   propagated(1:end-1,:)];
    down  = [propagated(2:end,:); propagated(end,:)];
    left  = [propagated(:,1),   propagated(:,1:end-1)];
    right = [propagated(:,2:end), propagated(:,end)];
    isSeam = (propagated > 0) & ( ...
        (up    > 0 & up    ~= propagated) | ...
        (down  > 0 & down  ~= propagated) | ...
        (left  > 0 & left  ~= propagated) | ...
        (right > 0 & right ~= propagated));
    splitMask = propagated;
    splitMask(isSeam) = 0;

    % Small stray-fragment cleanup (watershed-boundary noise).
    splitMask(~bwareaopen(splitMask > 0, 4)) = 0;

    % Zero-nucleus fragment removal (found via real-data testing, not
    % assumed - see VALIDATION_REPORT.md): a jagged watershed seam can
    % occasionally leave a sliver of one basin spatially disconnected from
    % its own main body (same watershed label, but no longer 8-connected
    % to it once seam pixels are cleared above). Such a sliver never
    % contains its own nucleus marker (only the basin's main body does).
    % CELLMASK is a plain binary mask - the watershed label value carries
    % no meaning once collapsed to true/false, so a disconnected sliver
    % cannot be "reassigned" to its neighbor's label; only removing it
    % actually changes its downstream connected-component identity.
    % PROCESSHIGHRESSAMPLE.m's existing "a cell must contain a nucleus"
    % gate would exclude it from analysis either way, but leaving it in
    % CELLMASK still clutters the QC overlay with a spurious extra region -
    % discarded here as watershed-seam noise, the same treatment as the
    % small stray-fragment cleanup just above.
    splitCC = bwconncomp(splitMask > 0);
    for si = 1:splitCC.NumObjects
        subIdx = splitCC.PixelIdxList{si};
        if ~any(thisNuclei(subIdx))
            splitMask(subIdx) = 0;
        end
    end

    outputMask = outputMask | (splitMask > 0);
end

cellMask = outputMask;

end
