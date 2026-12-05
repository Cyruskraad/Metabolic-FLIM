function [nadh, fad, truth] = simulateExampleMaps(config, field, geom, effects, truthStream, noiseStream)
%SIMULATEEXAMPLEMAPS Fitted-map tokens of one synthetic field.
%
%   [NADH, FAD, TRUTH] = SIMULATEEXAMPLEMAPS(CONFIG, FIELD, GEOM, EFFECTS,
%   TRUTHSTREAM, NOISESTREAM) returns the nine fitted-map tokens of each
%   channel (fields events, iSum, aRel0, aRel1, tau1, tau2, tauAvAmp,
%   tauAvInt, xi2; lifetimes in nanoseconds here, converted to seconds when
%   written) and a per-cell truth table.
%
%   Per cell, TRUTHSTREAM draws the lifetime components, the free NAD(P)H
%   amplitude fraction of each compartment, the FAD bound fraction, the
%   ORR and a brightness factor. The expected NAD(P)H tau_Av_Amp of a
%   compartment is a*tau1 + (1-a)*tau2 with those values; these expected
%   values, averaged over the reference masks, are the known values of the
%   dataset. NOISESTREAM then draws per-pixel photon counts (Poisson) and
%   fitted-parameter scatter that shrinks as 1/sqrt(photons). Holding
%   TRUTHSTREAM and the geometry fixed while changing FIELD.photonScale and
%   NOISESTREAM changes only the signal and the noise.
%
%   EFFECTS holds the free-fraction shifts of this field (arm, dish, field)
%   in amplitude-fraction units.
%
%   See also GETSYNTHETICEXAMPLECONFIG, BUILDEXAMPLEGEOMETRY.

sz = config.imageSize_px;
labels = geom.cellLabels;
nCells = max(labels(:));
isHigh = strcmp(config.branch, 'highres');
cellMask = labels > 0;

%% Per-cell truths (truth stream)
cellTau1 = config.nadh.tauFree_ns + config.nadh.tauFreeCellSd_ns * randn(truthStream, nCells, 1);
cellTau2 = config.nadh.tauBound_ns + config.nadh.tauBoundCellSd_ns * randn(truthStream, nCells, 1);
cellNoise = config.nadh.freeFractionCellSd * randn(truthStream, nCells, 1);
fadBound = config.fad.boundFraction + config.fad.boundFractionCellSd * randn(truthStream, nCells, 1);
cellOrr = config.orr.mean + config.orr.cellSd * randn(truthStream, nCells, 1);
brightness = 0.8 + 0.45 * rand(truthStream, nCells, 1);
qcRoll = rand(truthStream, nCells, 2);
shift = effects.freeFractionShift;

if isHigh
    ff = config.nadh.freeFraction;
    aCyto = clamp(ff.cytoplasm + shift + cellNoise);
    aMito = clamp(ff.mitochondria + shift + cellNoise);
    aNuc = clamp(ff.nucleus + shift + cellNoise);
else
    aCell = clamp(config.nadh.freeFraction.cell + shift + cellNoise);
end
lowPhoton = qcRoll(:, 1) < config.qcInjection.lowPhotonFraction;
xi2Fail = ~lowPhoton & qcRoll(:, 2) < config.qcInjection.xi2FailFraction;

%% Expected per-pixel parameters
aMap = config.nadh.freeFraction.background * ones(sz);
tau1Map = config.nadh.tauFree_ns * ones(sz);
tau2Map = config.nadh.tauBound_ns * ones(sz);
lambdaN = config.photons.background * ones(sz);
orrMap = ones(sz);                         % background: NAD(P)H and FAD equally bright
fadBoundMap = config.fad.boundFraction * ones(sz);
xi2Mean = config.noise.xi2Mean * ones(sz);
cellIdx = cell(nCells, 1);
for k = 1:nCells
    px = find(labels == k);
    cellIdx{k} = px;
    tau1Map(px) = cellTau1(k);
    tau2Map(px) = cellTau2(k);
    fadBoundMap(px) = fadBound(k);
    orrMap(px) = cellOrr(k);
    scale = brightness(k);
    if lowPhoton(k)
        scale = scale * config.qcInjection.lowPhotonScale;
    end
    if isHigh
        nuc = px(geom.nucleus(px));
        mit = px(geom.mito(px));
        cyt = setdiff(px, [nuc; mit]);
        aMap(cyt) = aCyto(k); aMap(mit) = aMito(k); aMap(nuc) = aNuc(k);
        lambdaN(cyt) = config.photons.cytoplasm * scale;
        lambdaN(mit) = config.photons.mitochondria * scale;
        lambdaN(nuc) = config.photons.nucleus * scale;
    else
        aMap(px) = aCell(k);
        lambdaN(px) = config.photons.cell * scale;
    end
    if xi2Fail(k)
        xi2Mean(px) = config.qcInjection.xi2FailMean;
    end
end
lambdaN = lambdaN * field.photonScale;
lambdaF = lambdaN ./ orrMap;
tauExpected = aMap .* tau1Map + (1 - aMap) .* tau2Map;

%% Pixel noise (noise stream), NAD(P)H then FAD
nadh = noisyChannel(lambdaN, aMap, tau1Map, tau2Map, xi2Mean, config, noiseStream, 'nadh');
fadA0 = fadBoundMap;                        % FAD: A_rel(0)/Tau[1] = bound
fadTau1 = config.fad.tauBound_ns * ones(sz);
fadTau2 = config.fad.tauFree_ns * ones(sz);
fad = noisyChannel(lambdaF, fadA0, fadTau1, fadTau2, xi2Mean, config, noiseStream, 'fad');
if any(field.fadShift ~= 0)
    names = fieldnames(fad);
    for i = 1:numel(names)
        fad.(names{i}) = circshift(fad.(names{i}), round(field.fadShift));
    end
end

%% Truth table (expected values over the reference masks)
rowsOut = cell(nCells, 1);
for k = 1:nCells
    px = cellIdx{k};
    t = struct();
    t.cellLabel = k;
    t.area_px = numel(px);
    t.lowPhotonInjected = lowPhoton(k);
    t.xi2FailInjected = xi2Fail(k);
    t.nadhTau1_ns = cellTau1(k);
    t.nadhTau2_ns = cellTau2(k);
    t.orr = cellOrr(k);
    t.expectedNadhEvents = mean(lambdaN(px));
    t.expectedFadEvents = mean(lambdaF(px));
    t.nadhTauAvAmpCell_ns = mean(tauExpected(px));
    if isHigh
        nuc = px(geom.nucleus(px)); mit = px(geom.mito(px));
        cyto = px(geom.cytoplasm(px));
        t.nadhFreeFractionCytoplasm = aCyto(k);
        t.nadhFreeFractionMito = aMito(k);
        t.nadhFreeFractionNucleus = aNuc(k);
        t.nadhTauAvAmpCytoplasm_ns = mean(tauExpected(cyto));
        t.nadhTauAvAmpMito_ns = meanOrNaN(tauExpected(mit));
        t.nadhTauAvAmpNucleus_ns = meanOrNaN(tauExpected(nuc));
        [peri, periph] = zoneIndices(geom, k, config);
        t.nadhTauAvAmpPerinuclear_ns = meanOrNaN(tauExpected(peri));
        t.nadhTauAvAmpPeripheral_ns = meanOrNaN(tauExpected(periph));
        t.perinuclearZone_px = numel(peri);
        t.peripheralZone_px = numel(periph);
    else
        t.nadhFreeFraction = aCell(k);
    end
    rowsOut{k} = t;
end
if nCells == 0
    truth = struct([]);
else
    truth = vertcat(rowsOut{:});
end
end

%% ------------------------------------------------------------------------
function ch = noisyChannel(lambda, a0, tau1, tau2, xi2Mean, config, s, ~)
nz = config.noise;
sz = size(lambda);
events = poissinv(rand(s, sz), lambda);
n = max(events, 1);
a = clamp(a0 + nz.freeFraction ./ sqrt(n) .* randn(s, sz));
t1 = tau1 .* (1 + nz.tau1Relative ./ sqrt(n) .* randn(s, sz));
t2 = tau2 .* (1 + nz.tau2Relative ./ sqrt(n) .* randn(s, sz));
t1 = max(t1, 0.05); t2 = max(t2, t1 + 0.05);
iSum = events .* (1 + nz.intensityRelative ./ sqrt(n) .* randn(s, sz));
iSum = max(iSum, 0);
xi2 = max(xi2Mean + nz.xi2Sd * randn(s, sz), 0.5);
tauAvAmp = a .* t1 + (1 - a) .* t2;
tauAvInt = (a .* t1 .^ 2 + (1 - a) .* t2 .^ 2) ./ tauAvAmp;
ch = struct('events', events, 'iSum', iSum, 'aRel0', a, 'aRel1', 1 - a, ...
    'tau1', t1, 'tau2', t2, 'tauAvAmp', tauAvAmp, 'tauAvInt', tauAvInt, 'xi2', xi2);
end

function [peri, periph] = zoneIndices(geom, k, config)
% Independent perinuclear and peripheral bands of width round(w/s) pixels
% in the cytoplasm, distances measured inside the field (the field edge is
% not a cell boundary). Written independently of the pipeline.
w = round(config.geometry.zoneWidth_um / config.pixelSize_um);
cellK = geom.cellLabels == k;
nucK = geom.nucleus & cellK;
cytoK = cellK & ~nucK;
dN = bwdist(nucK);
dB = bwdist(~cellK);
peri = find(cytoK & dN <= w);
periph = find(cytoK & dB <= w);
end

function x = clamp(x)
x = min(max(x, 0.02), 0.98);
end

function m = meanOrNaN(v)
if isempty(v)
    m = NaN;
else
    m = mean(v);
end
end
