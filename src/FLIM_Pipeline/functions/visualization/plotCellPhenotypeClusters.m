function figHandle = plotCellPhenotypeClusters(embedding2D, clusterLabels, groupIDs)
%PLOTCELLPHENOTYPECLUSTERS 2-D scatter of cell-phenotype cluster
%assignments (from CLUSTERCELLPHENOTYPES), faceted by experimental
%condition group.
%
%   FIGHANDLE = PLOTCELLPHENOTYPECLUSTERS(EMBEDDING2D, CLUSTERLABELS, GROUPIDS)
%
%   INPUTS
%     embedding2D   - nCells x 2 (CLUSTERCELLPHENOTYPES's result.embedding2D).
%     clusterLabels - nCells x 1, cluster ID per cell (1..k).
%     groupIDs      - nCells x 1 cellstr (or string), condition-group ID
%                     per cell (e.g. CELLINFO.GroupID from BUILDMETRICMATRIX).
%
%   OUTPUT
%     figHandle - handle to the created figure. NOT saved to disk here -
%                 matches this pipeline's existing visualization
%                 convention (see e.g. generateOMIOverlay.m): "build a
%                 figure, return the handle, caller saves it".
%
%   One "All groups" combined panel, then one subplot per unique group -
%   same axis limits and cluster color mapping across every panel, so
%   panels are visually comparable.
%
%   See also CLUSTERCELLPHENOTYPES, PLOTMETRICMODULENETWORK.

groupIDs = cellstr(groupIDs);
k = max(clusterLabels);
uGroups = unique(groupIDs, 'stable');
nGroups = numel(uGroups);

cmap = lines(max(k, 1));
xLims = [min(embedding2D(:, 1)), max(embedding2D(:, 1))];
yLims = [min(embedding2D(:, 2)), max(embedding2D(:, 2))];
padX = 0.05 * max(diff(xLims), eps);
padY = 0.05 * max(diff(yLims), eps);
xLims = xLims + [-padX, padX];
yLims = yLims + [-padY, padY];

figHandle = figure('Visible', 'off', 'Position', [100, 100, 350 * (nGroups + 1), 350]);

subplot(1, nGroups + 1, 1);
hold on;
for c = 1:k
    mask = clusterLabels == c;
    scatter(embedding2D(mask, 1), embedding2D(mask, 2), 12, cmap(c, :), 'filled', 'MarkerFaceAlpha', 0.6);
end
hold off;
xlim(xLims); ylim(yLims);
xlabel('Dim 1'); ylabel('Dim 2');
title('All groups');
legend(arrayfun(@(c) sprintf('Cluster %d', c), 1:k, 'UniformOutput', false), 'Location', 'bestoutside');

for g = 1:nGroups
    subplot(1, nGroups + 1, g + 1);
    hold on;
    groupMask = strcmp(groupIDs, uGroups{g});
    for c = 1:k
        mask = groupMask & (clusterLabels == c);
        scatter(embedding2D(mask, 1), embedding2D(mask, 2), 12, cmap(c, :), 'filled', 'MarkerFaceAlpha', 0.6);
    end
    hold off;
    xlim(xLims); ylim(yLims);
    xlabel('Dim 1'); ylabel('Dim 2');
    title(uGroups{g}, 'Interpreter', 'none');
end

sgtitle('Cell phenotype clusters');

end
