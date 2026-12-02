function zones = buildIntracellularZones(cellMask, nucleiMask, pixelSize_um, config)
%BUILDINTRACELLULARZONES Perinuclear and peripheral cytoplasmic bands for
%one cell.
%
%   zones = buildIntracellularZones(cellMask, nucleiMask, pixelSize_um, config)
%
%   Distances are Euclidean distance transforms on the pixel grid:
%   dN is the distance to the nearest nuclear pixel and dB the distance to
%   the nearest pixel outside the cell. Band widths come from
%   config.highRes.perinuclearZoneWidth_um and peripheralZoneWidth_um and
%   are converted to pixels with round(width / pixelSize_um).
%
%   config.highRes.zonePartition selects how the two bands relate:
%     'independent' (default, the August 2026 behaviour)
%         perinuclear = cytoplasm & dN <= wN
%         peripheral  = cytoplasm & dB <= wB
%         The bands may share pixels in small or elongated cells.
%     'exclusive'
%         As above, but a pixel inside both bands is kept only in the band
%         whose reference boundary is strictly nearer (dN < dB keeps it
%         perinuclear, dB < dN keeps it peripheral). Equidistant pixels are
%         assigned to neither band. The bands are then disjoint, so paired
%         perinuclear/peripheral contrasts compare different pixels.
%
%   OUTPUT struct: perinuclearMask, peripheralMask, cytoplasmMask,
%   overlapMask (pixels inside both independent bands), partition,
%   perinuclearWidth_px, peripheralWidth_px.
%
%   See also ANALYZEZONALMETABOLISM, ANALYZEMITOZONALDISTRIBUTION, BWDIST.

partition = 'independent';
if isfield(config, 'highRes') && isfield(config.highRes, 'zonePartition') && ...
        ~isempty(config.highRes.zonePartition)
    partition = char(config.highRes.zonePartition);
end
if ~ismember(partition, {'independent', 'exclusive'})
    error('buildIntracellularZones:InvalidPartition', ...
        'config.highRes.zonePartition must be ''independent'' or ''exclusive'' (got ''%s'').', partition);
end

perinuclearWidth_px = round(config.highRes.perinuclearZoneWidth_um / pixelSize_um);
peripheralWidth_px = round(config.highRes.peripheralZoneWidth_um / pixelSize_um);

cytoplasmMask = cellMask & ~nucleiMask;
nucleusDistance = bwdist(nucleiMask);
cellBoundaryDistance = bwdist(~cellMask);
perinuclearMask = (nucleusDistance <= perinuclearWidth_px) & cytoplasmMask;
peripheralMask = (cellBoundaryDistance <= peripheralWidth_px) & cytoplasmMask;
overlapMask = perinuclearMask & peripheralMask;

if strcmp(partition, 'exclusive')
    perinuclearMask = perinuclearMask & ~(overlapMask & nucleusDistance >= cellBoundaryDistance);
    peripheralMask = peripheralMask & ~(overlapMask & cellBoundaryDistance >= nucleusDistance);
end

zones = struct('perinuclearMask', perinuclearMask, 'peripheralMask', peripheralMask, ...
    'cytoplasmMask', cytoplasmMask, 'overlapMask', overlapMask, 'partition', partition, ...
    'perinuclearWidth_px', perinuclearWidth_px, 'peripheralWidth_px', peripheralWidth_px);
end
