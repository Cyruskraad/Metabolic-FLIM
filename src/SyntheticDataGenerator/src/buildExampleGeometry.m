function geom = buildExampleGeometry(config, field, rngStream)
%BUILDEXAMPLEGEOMETRY Reference masks of one synthetic field.
%
%   GEOM = BUILDEXAMPLEGEOMETRY(CONFIG, FIELD, RNGSTREAM) draws the cells
%   (and, at high resolution, nuclei and mitochondria) of one field from
%   CONFIG.geometry with the random stream RNGSTREAM. The returned masks
%   are the reference masks written with the dataset.
%
%   Low resolution: 125-150 non-touching elliptical cells of 25-40 um
%   placed uniformly over the 1-mm field; cells may extend beyond the
%   field edge, as real Large_FOV cells do, and are then truncated.
%
%   High resolution: two elongated cells, each with an elliptical nucleus
%   and non-touching tubular mitochondria (3-pixel-wide polylines with
%   known centreline lengths) in the cytoplasm, mostly near the nucleus.
%   FIELD.edgeCell extends the first cell beyond the field edge.
%
%   GEOM fields
%     cellLabels   double label image, 1..nCells
%     nucleus      logical (high resolution; false otherwise)
%     mito         logical (high resolution; false otherwise)
%     cytoplasm    logical cell minus nucleus (high resolution)
%     cells        struct array: label, area_px, touchesEdge and, at high
%                  resolution, nucleusArea_px, cytoplasmArea_px,
%                  mitoArea_px, mitoFragments, mitoCentrelineLength_um
%
%   See also GETSYNTHETICEXAMPLECONFIG, SIMULATEEXAMPLEMAPS.

switch config.branch
    case 'lowres'
        geom = lowresGeometry(config, rngStream);
    case 'highres'
        geom = highresGeometry(config, field, rngStream);
end
end

%% ------------------------------------------------------------------------
function geom = lowresGeometry(config, s)
g = config.geometry;
rows = config.imageSize_px(1); cols = config.imageSize_px(2);
labels = zeros(rows, cols);
nTarget = randi(s, g.cellsPerField);
dRange_px = g.cellDiameter_um / config.pixelSize_um;
n = 0; attempts = 0;
while n < nTarget && attempts < 200 * nTarget
    attempts = attempts + 1;
    center = [1 + rand(s) * (rows - 1), 1 + rand(s) * (cols - 1)];
    a = (dRange_px(1) + rand(s) * diff(dRange_px)) / 2;
    b = a * (g.cellAspect(1) + rand(s) * diff(g.cellAspect));
    theta = rand(s) * pi;
    % Rasterize in a local box; reject if any labelled pixel lies within
    % minGap_px of the candidate.
    [idx, distIdx] = ellipsePixels([rows cols], center, a, b, theta, g.minGap_px);
    if numel(idx) < 20
        continue;
    end
    if any(labels(distIdx) > 0)
        continue;
    end
    n = n + 1;
    labels(idx) = n;
end
geom = struct('cellLabels', labels, 'nucleus', false(rows, cols), ...
    'mito', false(rows, cols), 'cytoplasm', false(rows, cols));
geom.cells = describeCells(labels, [], [], [], []);
end

%% ------------------------------------------------------------------------
function geom = highresGeometry(config, field, s)
g = config.geometry;
px = config.pixelSize_um;
rows = config.imageSize_px(1); cols = config.imageSize_px(2);
labels = zeros(rows, cols);
nucleus = false(rows, cols);
rowCentres = rows * [0.28 0.72];
cellNuclei = cell(1, g.cellsPerField);
for k = 1:g.cellsPerField
    major = (g.cellMajor_um(1) + rand(s) * diff(g.cellMajor_um)) / px;
    minor = (g.cellMinor_um(1) + rand(s) * diff(g.cellMinor_um)) / px;
    theta = deg2rad(g.cellRotation_deg(1) + rand(s) * diff(g.cellRotation_deg));
    centre = [rowCentres(k) + (rand(s) - 0.5) * 10, cols / 2 + (rand(s) - 0.5) * 16];
    if field.edgeCell && k == 1
        major = 1.55 * major;               % reaches beyond the field edge
        centre(2) = centre(2) + 0.18 * cols;
    end
    cellK = ellipseMask([rows cols], centre, major / 2, minor / 2, theta);
    cellK = cellK & labels == 0 & ~imdilate(labels > 0, strel('disk', 3));
    labels(cellK) = k;
    % Nucleus: concentric ellipse, shifted slightly along the major axis.
    shift = (rand(s) - 0.5) * 0.12 * major;
    nucCentre = centre + shift * [sin(theta), cos(theta)];
    nucA = (g.nucleusMajorFraction(1) + rand(s) * diff(g.nucleusMajorFraction)) * major / 2;
    nucB = (g.nucleusMinorFraction(1) + rand(s) * diff(g.nucleusMinorFraction)) * minor / 2;
    if field.edgeCell && k == 1
        nucA = nucA / 1.55;
        nucCentre(2) = nucCentre(2) - 0.12 * cols;
    end
    nucK = ellipseMask([rows cols], nucCentre, nucA, nucB, theta) & cellK;
    nucK = nucK & imerode(cellK, strel('disk', 4));
    nucleus = nucleus | nucK;
    cellNuclei{k} = nucK;
end
cytoplasm = labels > 0 & ~nucleus;

% Mitochondria: non-touching tubes inside each cell's cytoplasm.
mito = false(rows, cols);
nCells = max(labels(:));
centreline_um = zeros(nCells, 1);
fragments = zeros(nCells, 1);
hw = g.mitoHalfWidth_px;
tubeStrel = strel('disk', hw, 0);
gapStrel = strel('disk', hw + g.mitoMinGap_px, 0);
for k = 1:nCells
    cellK = labels == k;
    allowed = cellK & ~imdilate(cellNuclei{k}, strel('disk', g.mitoNucleusBuffer_px + hw)) ...
        & imerode(cellK, strel('disk', hw + 1));
    if ~any(allowed(:))
        continue;
    end
    nearNucleus = allowed & bwdist(cellNuclei{k}) <= 6 / px;
    allowedIdx = find(allowed);
    nearIdx = find(nearNucleus);
    nTarget = randi(s, g.mitoSegmentsPerCell);
    placed = 0; tries = 0;
    while placed < nTarget && tries < 400 * nTarget
        tries = tries + 1;
        if ~isempty(nearIdx) && rand(s) < g.mitoPerinuclearBias
            seed = nearIdx(randi(s, numel(nearIdx)));
        else
            seed = allowedIdx(randi(s, numel(allowedIdx)));
        end
        [r0, c0] = ind2sub([rows cols], seed);
        lengthPx = (g.mitoSegmentLength_um(1) + rand(s) * diff(g.mitoSegmentLength_um)) / px;
        heading = rand(s) * 2 * pi;
        step = 0.5;
        nSteps = ceil(lengthPx / step);
        pts = zeros(nSteps + 1, 2); pts(1, :) = [r0 c0];
        ok = true;
        for t = 1:nSteps
            heading = heading + 0.12 * randn(s);
            pts(t + 1, :) = pts(t, :) + step * [sin(heading), cos(heading)];
            rr = round(pts(t + 1, 1)); cc = round(pts(t + 1, 2));
            if rr < 1 || rr > rows || cc < 1 || cc > cols || ~allowed(rr, cc)
                ok = false;
                break;
            end
        end
        if ~ok
            continue;
        end
        centrePx = false(rows, cols);
        centrePx(sub2ind([rows cols], round(pts(:, 1)), round(pts(:, 2)))) = true;
        tube = imdilate(centrePx, tubeStrel) & cellK;
        if any(mito(imdilate(centrePx, gapStrel)))
            continue;            % would touch an existing tube
        end
        mito = mito | tube;
        placed = placed + 1;
        centreline_um(k) = centreline_um(k) + nSteps * step * px;
    end
    fragments(k) = placed;
end
geom = struct('cellLabels', labels, 'nucleus', nucleus, 'mito', mito, 'cytoplasm', cytoplasm);
geom.cells = describeCells(labels, nucleus, cytoplasm, mito, struct( ...
    'centreline_um', centreline_um, 'fragments', fragments));
end

%% ------------------------------------------------------------------------
function cells = describeCells(labels, nucleus, cytoplasm, mito, mitoInfo)
[rows, cols] = size(labels);
n = max(labels(:));
cells = struct('label', {}, 'area_px', {}, 'touchesEdge', {}, 'nucleusArea_px', {}, ...
    'cytoplasmArea_px', {}, 'mitoArea_px', {}, 'mitoFragments', {}, 'mitoCentrelineLength_um', {});
edge = false(rows, cols); edge([1 end], :) = true; edge(:, [1 end]) = true;
for k = 1:n
    m = labels == k;
    c = struct('label', k, 'area_px', nnz(m), 'touchesEdge', any(m(edge)), ...
        'nucleusArea_px', NaN, 'cytoplasmArea_px', NaN, 'mitoArea_px', NaN, ...
        'mitoFragments', NaN, 'mitoCentrelineLength_um', NaN);
    if ~isempty(nucleus)
        c.nucleusArea_px = nnz(m & nucleus);
        c.cytoplasmArea_px = nnz(m & cytoplasm);
        c.mitoArea_px = nnz(m & mito);
        c.mitoFragments = mitoInfo.fragments(k);
        c.mitoCentrelineLength_um = mitoInfo.centreline_um(k);
    end
    cells(end + 1) = c; %#ok<AGROW>
end
end

function [idx, nearIdx] = ellipsePixels(sz, centre, a, b, theta, gap)
% Linear indices of the ellipse pixels inside the field, and of all field
% pixels within GAP pixels of the ellipse (including the ellipse).
r = ceil(max(a, b)) + gap + 1;
r0 = max(1, floor(centre(1)) - r); r1 = min(sz(1), ceil(centre(1)) + r);
c0 = max(1, floor(centre(2)) - r); c1 = min(sz(2), ceil(centre(2)) + r);
if r0 > r1 || c0 > c1
    idx = []; nearIdx = [];
    return;
end
[cc, rr] = meshgrid(c0:c1, r0:r1);
dr = rr - centre(1); dc = cc - centre(2);
u = dc * cos(theta) + dr * sin(theta);
v = -dc * sin(theta) + dr * cos(theta);
inside = (u / a) .^ 2 + (v / b) .^ 2 <= 1;
near = imdilate(inside, strel('disk', gap, 0));
idx = sub2ind(sz, rr(inside), cc(inside));
nearIdx = sub2ind(sz, rr(near), cc(near));
end

function mask = ellipseMask(sz, centre, a, b, theta)
[cc, rr] = meshgrid(1:sz(2), 1:sz(1));
dr = rr - centre(1); dc = cc - centre(2);
u = dc * cos(theta) + dr * sin(theta);
v = -dc * sin(theta) + dr * cos(theta);
mask = (u / a) .^ 2 + (v / b) .^ 2 <= 1;
end
