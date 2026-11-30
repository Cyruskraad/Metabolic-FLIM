function networkStats = analyzeMitoNetwork(mitoMask, mitoSkeleton, cellMask, pixelSize_um)
%ANALYZEMITONETWORK Measure mitochondrial morphology on a pixel graph.
%
%   NETWORKSTATS = ANALYZEMITONETWORK(MITOMASK, MITOSKELETON, CELLMASK,
%   PIXELSIZE_UM) computes per-cell mitochondrial morphology metrics.  The
%   publication-facing network metrics are based on the 8-connected graph of
%   the supplied skeleton, rather than treating every skeleton pixel as one
%   unit of physical length:
%
%     * axial edges have length PIXELSIZE_UM;
%     * diagonal edges have length SQRT(2)*PIXELSIZE_UM;
%     * adjacent diagonal pixels are not connected when an orthogonal bridge
%       pixel is present, avoiding a digital 2-by-2 triangle;
%     * branch paths run between endpoint clusters and junction clusters;
%     * a junction cluster is a graph-connected set of graph pixels with
%       degree at least three (and endpoint clusters are defined the same
%       way); and
%     * disconnected skeleton components are reported separately as
%       FRAGMENTCOUNT, not as BRANCHCOUNT.
%
%   The graph length is the sum of unique graph-edge lengths.  A junction's
%   internal pixel edges contribute to networkLength_um but are not assigned
%   to an individual branch path.  A component with no terminal node is a
%   closed loop and is represented by one branch.  An isolated skeleton pixel
%   has zero edge length and no branch; this is a valid measured empty-path
%   case, not an eps-inflated pseudo-length.
%
%   The *_legacy fields are explicit raster proxies retained for comparison
%   with the historical implementation only.  They must not be used as
%   publication morphology endpoints:
%     networkLength_legacy_um       skeleton-pixel count * PIXELSIZE_UM
%     branchLength_mean_legacy_um   legacy length / component count
%     fragmentationIndex_legacy     component count / skeleton-pixel count
%     branchCount_legacy            connected-component count
%     junctionCount_legacy          BWMORPH branchpoint-pixel count
%     endpointCount_legacy          BWMORPH endpoint-pixel count
%
%   Output lengths are in micrometers, areas in square micrometers,
%   fragmentationIndex in 1/micrometer, counts are dimensionless, and
%   networkValid/hasEdges expose whether a valid graph was measured and
%   whether it contained at least one physical edge.

validateattributes(mitoMask, {'logical', 'numeric'}, {'2d'}, mfilename, ...
    'mitoMask', 1);
validateattributes(mitoSkeleton, {'logical', 'numeric'}, {'2d'}, mfilename, ...
    'mitoSkeleton', 2);
validateattributes(cellMask, {'logical', 'numeric'}, {'2d'}, mfilename, ...
    'cellMask', 3);
validateattributes(pixelSize_um, {'numeric'}, {'real', 'finite', 'scalar', ...
    'positive'}, mfilename, 'pixelSize_um', 4);

if ~isequal(size(mitoMask), size(mitoSkeleton), size(cellMask))
    error('analyzeMitoNetwork:DimensionMismatch', ...
        'mitoMask, mitoSkeleton, and cellMask must have identical dimensions.');
end

% Numeric masks are accepted for compatibility, but non-finite values are
% not a meaningful segmentation mask and must fail closed.
if isnumeric(mitoMask) && any(~isfinite(mitoMask(:)))
    error('analyzeMitoNetwork:NonFiniteMask', 'mitoMask contains NaN or Inf.');
end
if isnumeric(mitoSkeleton) && any(~isfinite(mitoSkeleton(:)))
    error('analyzeMitoNetwork:NonFiniteMask', ...
        'mitoSkeleton contains NaN or Inf.');
end
if isnumeric(cellMask) && any(~isfinite(cellMask(:)))
    error('analyzeMitoNetwork:NonFiniteMask', 'cellMask contains NaN or Inf.');
end

mitoMask = logical(mitoMask);
mitoSkeleton = logical(mitoSkeleton);
cellMask = logical(cellMask);

if any(mitoSkeleton(:) & ~mitoMask(:))
    error('analyzeMitoNetwork:SkeletonOutsideMask', ...
        'mitoSkeleton must be a subset of mitoMask.');
end

pixelArea = pixelSize_um^2;
networkArea_px = nnz(mitoMask);
cellArea_px = nnz(cellMask);

if cellArea_px > 0
    networkDensity = networkArea_px / cellArea_px;
else
    networkDensity = NaN;
end

% Build the physical pixel graph and derive terminal-node clusters from its
% degree.  The graph itself is deliberately independent of BWMORPH so that
% physical length and topological branch counts use the same adjacency.
[edgeU, edgeV, edgeWeight_um] = buildSkeletonGraph(mitoSkeleton, pixelSize_um);
nodeCount = nnz(mitoSkeleton);
edgeCount = numel(edgeU);

[junctionClusters, endpointClusters] = ...
    buildTerminalClusters(mitoSkeleton, edgeU, edgeV);
terminalClusters = [junctionClusters; endpointClusters];
terminalClusterOfNode = zeros(nodeCount, 1);
for k = 1:numel(terminalClusters)
    terminalClusterOfNode(terminalClusters{k}) = k;
end

% Trace each terminal-to-terminal path exactly once.  Internal edges in a
% terminal cluster are excluded from branch path lengths but remain in the
% total network edge length.
branchLengths_um = traceGraphBranches(nodeCount, edgeU, edgeV, ...
    edgeWeight_um, terminalClusterOfNode, terminalClusters);

graphNetworkLength_um = sum(edgeWeight_um);
fragmentCount = bwconncomp(mitoSkeleton, 8).NumObjects;
if graphNetworkLength_um > 0
    fragmentationIndex = fragmentCount / graphNetworkLength_um;
else
    fragmentationIndex = NaN;
end

if isempty(branchLengths_um)
    branchLength_mean_um = NaN;
else
    branchLength_mean_um = mean(branchLengths_um);
end

% Explicit historical raster proxies.  These are intentionally calculated
% in parallel rather than silently replacing the old columns with a changed
% definition in a legacy comparison.
legacySkeletonPixelCount = nnz(mitoSkeleton);
legacyNetworkLength_um = legacySkeletonPixelCount * pixelSize_um;
legacyJunctionPixels = bwmorph(mitoSkeleton, 'branchpoints');
legacyEndpointPixels = bwmorph(mitoSkeleton, 'endpoints');
legacyJunctionCount = nnz(legacyJunctionPixels);
legacyEndpointCount = nnz(legacyEndpointPixels);
legacyBranchCount = fragmentCount;
legacyBranchLength_mean_um = legacyNetworkLength_um / max(fragmentCount, 1);
legacyFragmentationIndex = fragmentCount / (legacySkeletonPixelCount + eps);

networkStats = struct();
% Publication-facing graph metrics.
networkStats.networkLength_um = graphNetworkLength_um;
networkStats.branchLength_mean_um = branchLength_mean_um;
networkStats.fragmentationIndex = fragmentationIndex;
networkStats.branchCount = numel(branchLengths_um);
networkStats.junctionCount = numel(junctionClusters);
networkStats.endpointCount = numel(endpointClusters);
networkStats.fragmentCount = fragmentCount;
networkStats.graphEdgeCount = edgeCount;
networkStats.branchLengths_um = branchLengths_um;

% Physical validity/support flags.
networkStats.valid = true;
networkStats.invalidReason = '';
networkStats.hasEdges = edgeCount > 0;

% Area and density metrics.
networkStats.mitoArea_um2 = networkArea_px * pixelArea;
networkStats.mitoDensity_cellArea = networkDensity;
networkStats.cellArea_um2 = cellArea_px * pixelArea;

% Explicit legacy proxies.
networkStats.skeletonPixelCount_legacy = legacySkeletonPixelCount;
networkStats.networkLength_legacy_um = legacyNetworkLength_um;
networkStats.branchLength_mean_legacy_um = legacyBranchLength_mean_um;
networkStats.fragmentationIndex_legacy = legacyFragmentationIndex;
networkStats.branchCount_legacy = legacyBranchCount;
networkStats.junctionCount_legacy = legacyJunctionCount;
networkStats.endpointCount_legacy = legacyEndpointCount;

% Keep the source of the graph definition available in machine-readable form
% for manifests and downstream QC reports.
networkStats.lengthDefinition = '8-neighbor edge graph; axial=1 px, diagonal=sqrt(2) px';
networkStats.branchDefinition = 'paths between endpoint/junction clusters';
networkStats.fragmentDefinition = '8-connected skeleton components';

end

% -------------------------------------------------------------------------
function [edgeU, edgeV, edgeWeight_um] = buildSkeletonGraph(skeleton, pixelSize_um)
%BUILD SKELETON GRAPH with one copy of each undirected 8-neighbor edge.

nodeCount = nnz(skeleton);
nodeIDs = zeros(size(skeleton));
nodeIDs(skeleton) = 1:nodeCount;
[row, col] = find(skeleton);

% Four positive half-neighborhood offsets enumerate every undirected edge
% exactly once.  Four edges per node is a safe upper bound.
edgeU = zeros(4 * nodeCount, 1);
edgeV = zeros(4 * nodeCount, 1);
edgeWeight_um = zeros(4 * nodeCount, 1);
edgeCount = 0;
[nRows, nCols] = size(skeleton);
offsets = [0, 1; 1, 0; 1, 1; 1, -1];

for k = 1:size(offsets, 1)
    dr = offsets(k, 1);
    dc = offsets(k, 2);
    row2 = row + dr;
    col2 = col + dc;
    inBounds = row2 >= 1 & row2 <= nRows & col2 >= 1 & col2 <= nCols;
    candidate = find(inBounds);
    if isempty(candidate)
        continue;
    end

    idx1 = sub2ind([nRows, nCols], row(candidate), col(candidate));
    idx2 = sub2ind([nRows, nCols], row2(candidate), col2(candidate));
    neighborIDs = nodeIDs(idx2);
    keep = neighborIDs > 0;

    % In a digital 2-by-2/L-shaped neighborhood, an explicit diagonal edge
    % would create a triangle and overcount the path.  Retain a diagonal
    % only when neither orthogonal bridge pixel exists.  Pure diagonal lines
    % therefore retain their sqrt(2) edge lengths.
    if dr ~= 0 && dc ~= 0
        bridge1 = sub2ind([nRows, nCols], row(candidate), col(candidate) + dc);
        bridge2 = sub2ind([nRows, nCols], row(candidate) + dr, col(candidate));
        keep = keep & ~nodeIDs(bridge1) & ~nodeIDs(bridge2);
    end

    if ~any(keep)
        continue;
    end
    ids1 = nodeIDs(idx1(keep));
    ids2 = nodeIDs(idx2(keep));
    nNew = numel(ids1);
    edgeU(edgeCount + (1:nNew)) = ids1;
    edgeV(edgeCount + (1:nNew)) = ids2;
    if dr ~= 0 && dc ~= 0
        edgeWeight_um(edgeCount + (1:nNew)) = sqrt(2) * pixelSize_um;
    else
        edgeWeight_um(edgeCount + (1:nNew)) = pixelSize_um;
    end
    edgeCount = edgeCount + nNew;
end

edgeU = edgeU(1:edgeCount);
edgeV = edgeV(1:edgeCount);
edgeWeight_um = edgeWeight_um(1:edgeCount);
end

% -------------------------------------------------------------------------
function [junctionClusters, endpointClusters] = ...
    buildTerminalClusters(skeleton, edgeU, edgeV)
%BUILDTERMINALCLUSTERS Group degree-defined pixels into terminal clusters.

nodeCount = nnz(skeleton);
degree = zeros(nodeCount, 1);
for k = 1:numel(edgeU)
    degree(edgeU(k)) = degree(edgeU(k)) + 1;
    degree(edgeV(k)) = degree(edgeV(k)) + 1;
end

junctionMask = degree >= 3;
endpointMask = degree == 1;

% Cluster terminal pixels through retained graph edges, not merely by
% image-space 8-connectivity.  Two endpoint pixels can touch diagonally
% around a junction while having no graph edge between them; image-space
% connected components would incorrectly merge those two distinct paths.
junctionClusters = clusterGraphNodes(junctionMask, edgeU, edgeV);
endpointClusters = clusterGraphNodes(endpointMask, edgeU, edgeV);
end

% -------------------------------------------------------------------------
function clusters = clusterGraphNodes(nodeMask, edgeU, edgeV)
%CLUSTERGRAPHNODES Connected components of a subset of graph nodes.

nodeCount = numel(nodeMask);
parent = (1:nodeCount)';
rank = zeros(nodeCount, 1);

for k = 1:numel(edgeU)
    u = edgeU(k);
    v = edgeV(k);
    if ~nodeMask(u) || ~nodeMask(v)
        continue;
    end
    [parent, rootU] = findRoot(parent, u);
    [parent, rootV] = findRoot(parent, v);
    if rootU == rootV
        continue;
    end
    if rank(rootU) < rank(rootV)
        parent(rootU) = rootV;
    elseif rank(rootU) > rank(rootV)
        parent(rootV) = rootU;
    else
        parent(rootV) = rootU;
        rank(rootU) = rank(rootU) + 1;
    end
end

active = find(nodeMask);
roots = zeros(size(active));
for k = 1:numel(active)
    [parent, roots(k)] = findRoot(parent, active(k));
end
uniqueRoots = unique(roots);
clusters = cell(numel(uniqueRoots), 1);
for k = 1:numel(uniqueRoots)
    clusters{k} = active(roots == uniqueRoots(k));
end
end

% -------------------------------------------------------------------------
function [parent, root] = findRoot(parent, node)
%FINDROOT Union-find root lookup with path compression.

root = node;
while parent(root) ~= root
    root = parent(root);
end
while parent(node) ~= node
    nextNode = parent(node);
    parent(node) = root;
    node = nextNode;
end
end

% -------------------------------------------------------------------------
function branchLengths_um = traceGraphBranches(nodeCount, edgeU, edgeV, ...
    edgeWeight_um, terminalClusterOfNode, terminalClusters)
%TRACEGRAPHBRANCHES Trace terminal-to-terminal paths and closed loops.

edgeCount = numel(edgeU);
edgeVisited = false(edgeCount, 1);
branchLengths_um = zeros(edgeCount, 1);
branchCount = 0;

% Sparse matrices store neighbor IDs, edge IDs, and weights without a dense
% N-by-N adjacency matrix.  Edge IDs are unique and positive.
edgeIDAdj = sparse([edgeU; edgeV], [edgeV; edgeU], ...
    [(1:edgeCount)'; (1:edgeCount)'], nodeCount, nodeCount);
edgeWeightAdj = sparse([edgeU; edgeV], [edgeV; edgeU], ...
    [edgeWeight_um; edgeWeight_um], nodeCount, nodeCount);

for clusterID = 1:numel(terminalClusters)
    clusterNodes = terminalClusters{clusterID};
    for i = 1:numel(clusterNodes)
        startNode = clusterNodes(i);
        [neighbors, edgeIDs, weights] = graphNeighbors(startNode, ...
            edgeIDAdj, edgeWeightAdj);
        for j = 1:numel(edgeIDs)
            edgeID = edgeIDs(j);
            if edgeVisited(edgeID)
                continue;
            end
            if terminalClusterOfNode(neighbors(j)) == clusterID
                % Internal cluster edge is part of total graph length but
                % does not define a branch between terminal clusters.
                edgeVisited(edgeID) = true;
                continue;
            end
            [pathLength, edgeVisited] = walkPath(startNode, neighbors(j), ...
                edgeID, weights(j), edgeVisited, terminalClusterOfNode, ...
                edgeIDAdj, edgeWeightAdj);
            if pathLength > 0
                branchCount = branchCount + 1;
                branchLengths_um(branchCount) = pathLength;
            end
        end
    end
end

% A terminal-free connected component is a closed loop.  Trace each
% remaining edge from one endpoint until all edges in that loop are visited;
% each loop contributes one branch length.
while any(~edgeVisited)
    firstEdge = find(~edgeVisited, 1, 'first');
    [pathLength, edgeVisited] = walkPath(edgeU(firstEdge), edgeV(firstEdge), ...
        firstEdge, edgeWeight_um(firstEdge), edgeVisited, ...
        terminalClusterOfNode, edgeIDAdj, edgeWeightAdj);
    if pathLength > 0
        branchCount = branchCount + 1;
        branchLengths_um(branchCount) = pathLength;
    end
end

branchLengths_um = branchLengths_um(1:branchCount)';
end

% -------------------------------------------------------------------------
function [neighbors, edgeIDs, weights] = graphNeighbors(node, edgeIDAdj, ...
    edgeWeightAdj)
[~, neighbors, edgeIDs] = find(edgeIDAdj(node, :));
weights = full(edgeWeightAdj(node, neighbors));
neighbors = neighbors(:);
edgeIDs = edgeIDs(:);
weights = weights(:);
end

% -------------------------------------------------------------------------
function [pathLength, edgeVisited] = walkPath(startNode, nextNode, ...
    firstEdge, firstWeight, edgeVisited, terminalClusterOfNode, edgeIDAdj, ...
    edgeWeightAdj)
%WALKPATH Follow unvisited degree-2 pixels until another terminal is reached.

pathLength = firstWeight;
edgeVisited(firstEdge) = true;
previousNode = startNode;
currentNode = nextNode;

while terminalClusterOfNode(currentNode) == 0
    [neighbors, edgeIDs, weights] = graphNeighbors(currentNode, ...
        edgeIDAdj, edgeWeightAdj);
    candidate = ~edgeVisited(edgeIDs) & neighbors ~= previousNode;
    if ~any(candidate)
        break;
    end
    nextIndex = find(candidate, 1, 'first');
    nextEdge = edgeIDs(nextIndex);
    pathLength = pathLength + weights(nextIndex);
    edgeVisited(nextEdge) = true;
    previousNode = currentNode;
    currentNode = neighbors(nextIndex);
end
end
