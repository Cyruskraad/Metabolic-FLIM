function [communities, Q, QHistory] = greedyModularityCommunities(A)
%GREEDYMODULARITYCOMMUNITIES Newman (2004) fast-greedy agglomerative
%modularity-optimization community detection - a standalone,
%toolbox-independent implementation (this repo has no Bioinformatics
%Toolbox, and MATLAB's graph/digraph CONNCOMP/CENTRALITY are class
%methods this feature deliberately sidesteps depending on entirely - see
%the clustering plan).
%
%   [COMMUNITIES, Q, QHISTORY] = GREEDYMODULARITYCOMMUNITIES(A)
%
%   INPUT
%       A - n x n symmetric, nonnegative, zero-diagonal weighted adjacency
%           matrix (n = number of nodes; for this feature, metrics).
%           Symmetry/nonnegativity/zero-diagonal are checked with a small
%           floating-point tolerance (not exact equality), since a
%           caller-computed correlation-based A is not guaranteed
%           bit-exact symmetric.
%
%   OUTPUTS
%       communities - n x 1, community ID (1..k, contiguous) per node,
%                     taken from whichever step of the agglomeration
%                     achieved the MAXIMUM Q over the WHOLE run - not
%                     necessarily the final, fully-merged-to-one step.
%       Q           - scalar, that maximum modularity value.
%       QHistory    - 1 x (number of merges + 1) vector, modularity after
%                     every step; QHistory(1) is the modularity of the
%                     initial singleton partition (before any merge).
%
%   METHOD (standard weighted-modularity fast-greedy, Newman 2004):
%       Starting from every node in its own community, repeatedly merges
%       the pair of currently-connected communities (i,j) with the
%       largest modularity gain
%           dQ_ij = 2*( e_ij/(2m) - a_i*a_j/(2m)^2 )
%       where 2m = sum(A(:)), e_ij = total edge weight between the two
%       communities, a_i/a_j = summed node strength within each
%       community. Merging continues even through a temporary
%       non-positive dQ step (small/dense graphs can have a
%       non-monotonic Q trajectory over the run) until every community
%       has merged into one, or no connected pair remains. Implemented as
%       a direct O(n^3) search (recompute dQ for every currently-alive
%       pair at every one of up to n-1 merge steps) rather than a
%       heap-accelerated O(n^2 log n) fast-greedy - deliberately simpler
%       and easier to verify correct for this feature's node count
%       (metrics per branch, typically well under 100), where the
%       asymptotic difference is immaterial.
%
%   See also COMPUTEMETRICMODULES.

n = size(A, 1);
tol = 1e-9 * max(1, max(abs(A(:))));
if ~isequal(size(A), [n, n]) || any(abs(diag(A)) > tol) || any(A(:) < -tol) || max(max(abs(A - A'))) > tol
    error('greedyModularityCommunities:InvalidAdjacency', ...
        'A must be a square, symmetric, nonnegative, zero-diagonal adjacency matrix (within floating-point tolerance).');
end

commId = (1:n)';
k = sum(A, 2);
m2 = sum(A(:)); % 2m

if n <= 1 || m2 <= 0
    % No edges to merge on (e.g. every candidate pair fell below
    % config.clustering.moduleEdgeThreshold): every node is its own
    % (trivial) community, Q = 0 by convention.
    communities = ones(n, 1);
    Q = 0;
    QHistory = 0;
    return;
end

Ecomm = A;
aComm = k;
alive = true(n, 1);

Q0 = -sum(k.^2) / (m2^2);
QHistory = Q0;
commHistory = {commId};

while nnz(alive) > 1
    aliveIdx = find(alive);
    bestDQ = -Inf;
    bestPair = [0, 0];
    for a = 1:numel(aliveIdx)
        for b = (a+1):numel(aliveIdx)
            i = aliveIdx(a);
            j = aliveIdx(b);
            if Ecomm(i, j) <= 0
                continue;
            end
            dQ = 2 * (Ecomm(i, j) / m2 - (aComm(i) * aComm(j)) / (m2^2));
            if dQ > bestDQ
                bestDQ = dQ;
                bestPair = [i, j];
            end
        end
    end

    if bestPair(1) == 0
        break; % no connected pair remains among the currently-alive communities
    end

    i = bestPair(1);
    j = bestPair(2);

    % Merge community j into community i (kept at row/col index i).
    Ecomm(i, :) = Ecomm(i, :) + Ecomm(j, :);
    Ecomm(:, i) = Ecomm(:, i) + Ecomm(:, j);
    aComm(i) = aComm(i) + aComm(j);
    alive(j) = false;

    commId(commId == j) = i;

    QHistory(end+1) = QHistory(end) + bestDQ; %#ok<AGROW>
    commHistory{end+1} = commId; %#ok<AGROW>
end

[Q, bestStep] = max(QHistory);
[~, ~, communities] = unique(commHistory{bestStep}, 'stable');

end
