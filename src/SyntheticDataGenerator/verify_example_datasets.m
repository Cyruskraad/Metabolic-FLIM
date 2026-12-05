function report = verify_example_datasets(workRoot, options)
%VERIFY_EXAMPLE_DATASETS Run the pipeline on the synthetic datasets and score it.
%
%   REPORT = VERIFY_EXAMPLE_DATASETS(WORKROOT) runs FLIM_Pipeline on the
%   shipped synthetic examples (examples/Synthetic_HighRes and
%   examples/Synthetic_LargeFOV) and on datasets generated on demand
%   (dish design, signal sweep, fail-closed copies), and scores every run
%   against GroundTruth with the tolerances of SYNTHETICACCEPTANCECRITERIA.
%   Everything is written under WORKROOT:
%       generated/   on-demand datasets          runs/   pipeline outputs
%       report.json, report.md, checks.csv, cells_<run>.csv
%
%   REPORT = VERIFY_EXAMPLE_DATASETS(WORKROOT, OPTIONS) with fields
%       segmentationDependencyDir  folder with the U-Net code and weights;
%                                  empty skips the high-resolution AI route
%       runCellpose                true to run the Large_FOV Cellpose route
%       examplesRoot               default: examples/ next to this file
%
%   Routes: 'classical' is the model-free built-in segmentation; 'reference'
%   feeds the reference masks through REFERENCEMASKSEGMENTATIONADAPTER, so
%   measurement is scored without segmentation error; 'ai' uses Cellpose or
%   the U-Net. Results are simulations of fitted-map processing.
%
%   See also SYNTHETICACCEPTANCECRITERIA, SCOREEXAMPLERUN,
%   GENERATE_EXAMPLE_DATASETS.

if nargin < 2; options = struct(); end
toolDir = fileparts(mfilename('fullpath'));
pipelineDir = fullfile(fileparts(toolDir), 'FLIM_Pipeline');
addpath(fullfile(toolDir, 'src'), fullfile(toolDir, 'config'));
addpath(pipelineDir); addpath(genpath(fullfile(pipelineDir, 'functions')));
opt = struct('segmentationDependencyDir', '', 'runCellpose', false, ...
    'examplesRoot', fullfile(toolDir, 'examples'));
fn = fieldnames(options);
for i = 1:numel(fn); opt.(fn{i}) = options.(fn{i}); end
crit = syntheticAcceptanceCriteria();
thr = crit.matchingIoU;
if ~isfolder(workRoot); mkdir(workRoot); end
genRoot = fullfile(workRoot, 'generated'); runRoot = fullfile(workRoot, 'runs');
checks = struct('id', {}, 'route', {}, 'dataset', {}, 'metric', {}, 'value', {}, ...
    'threshold', {}, 'verdict', {}, 'note', {});
runsInfo = struct('name', {}, 'dataset', {}, 'route', {}, 'status', {}, 'seconds', {}, 'outputRoot', {});

hrRoot = fullfile(opt.examplesRoot, 'Synthetic_HighRes');
lrRoot = fullfile(opt.examplesRoot, 'Synthetic_LargeFOV');
hrTruth = readTruth(hrRoot); lrTruth = readTruth(lrRoot);

%% I-a  Regeneration reproduces the shipped digests
regen = fullfile(genRoot, 'regenerated');
generate_example_datasets(regen, 'example', {'highres', 'lowres'});
for d = {'Synthetic_HighRes', 'Synthetic_LargeFOV'}
    shipped = jsondecode(fileread(fullfile(opt.examplesRoot, d{1}, 'GroundTruth', 'ground_truth.json')));
    again = jsondecode(fileread(fullfile(regen, d{1}, 'GroundTruth', 'ground_truth.json')));
    same = isequal(sort({shipped.files.sha256}), sort({again.files.sha256}));
    checks(end + 1) = check('I_regeneration', 'generator', d{1}, 'TIFF digests identical', ...
        double(same), 1, verdictOf(same), sprintf('%d files', numel(shipped.files))); %#ok<AGROW>
end

%% A1  Routing at preflight
for d = {struct('root', hrRoot, 'mode', 'highres', 'px', 0.4), ...
         struct('root', lrRoot, 'mode', 'lowres', 'px', 100 / 30)}
    c = baseConfig(fullfile(workRoot, 'unused-preflight-output'));
    pf = preflightFlimAnalysis(fullfile(d{1}.root, 'RawData'), c);
    ok = strcmp(pf.mode, d{1}.mode) && abs(pf.scaleInfo.pixelSize_um - d{1}.px) <= ...
        crit.A1_routing.pixelSizeTolerance_um && pf.inputReport.ok && ...
        strcmp(pf.lifetimeUnitValidation.resolvedInputUnit, 'seconds');
    checks(end + 1) = check('A1_routing', 'preflight', d{1}.mode, ...
        sprintf('mode=%s, pixel=%.10g um, unit=%s', pf.mode, pf.scaleInfo.pixelSize_um, ...
        pf.lifetimeUnitValidation.resolvedInputUnit), double(ok), 1, verdictOf(ok), ''); %#ok<AGROW>
end

%% A2, A3  Fail-closed copies
a2 = copyDataset(hrRoot, fullfile(genRoot, 'failclosed_calibration'));
field = char(hrTruth.fieldLabel(1));
retagResolution(fullfile(a2, 'RawData', 'FAD', field), 0.5);
[failed, msg] = preflightFails(fullfile(a2, 'RawData'), fullfile(workRoot, 'must-not-exist-a2'));
rightReason = startsWith(msg, {'validateDatasetSpatialScale:', 'detectSpatialScale:'});
checks(end + 1) = check('A2_calibrationMismatch', 'preflight', 'highres copy', 'stopped with a calibration error', ...
    double(failed && rightReason), 1, verdictOf(failed && rightReason && ~isfolder(fullfile(workRoot, 'must-not-exist-a2'))), msg);
a3 = copyDataset(lrRoot, fullfile(genRoot, 'failclosed_units'));
field = char(lrTruth.fieldLabel(1));
rescaleTiff(fullfile(a3, 'RawData', 'NADH', field, [field '_tau_Av_Amp.tiff']), 1e9);
[failed, msg] = preflightFails(fullfile(a3, 'RawData'), fullfile(workRoot, 'must-not-exist-a3'));
rightReason = startsWith(msg, {'validateDatasetLifetimeUnits:', 'convertLifetimeImageToNanoseconds:'});
checks(end + 1) = check('A3_mixedLifetimeUnits', 'preflight', 'lowres copy', 'stopped with a lifetime-unit error', ...
    double(failed && rightReason), 1, verdictOf(failed && rightReason && ~isfolder(fullfile(workRoot, 'must-not-exist-a3'))), msg);

%% High-resolution example: classical, reference, U-Net
try
    [runsInfo, hrClassical] = runOne(runsInfo, 'hr_classical', hrRoot, 'highres', 'classical', runRoot, opt, true);
    T = scoreExampleRun('cells', hrClassical, fullfile(hrRoot, 'RawData'), 'highres', hrTruth, thr);
    writetable(T, fullfile(workRoot, 'cells_hr_classical.csv'));
    S = scoreExampleRun('overlap', T);
    ok = all(S.F1 >= crit.B2_highresOverlap.minF1) && all(T.iou >= crit.B2_highresOverlap.minIoU);
    checks(end + 1) = check('B2_highresOverlap', 'classical', 'Synthetic_HighRes', ...
        sprintf('min F1 %.3f; min IoU %.3f', min(S.F1), min(T.iou)), min(T.iou), ...
        crit.B2_highresOverlap.minIoU, verdictOf(ok), '');

    [runsInfo, hrRef] = runOne(runsInfo, 'hr_reference', hrRoot, 'highres', 'reference', runRoot, opt, true);
    T = scoreExampleRun('cells', hrRef, fullfile(hrRoot, 'RawData'), 'highres', hrTruth, thr);
    writetable(T, fullfile(workRoot, 'cells_hr_reference.csv'));
    c3 = crit.C3_highresReference;
    errCyto = abs(T.pipeline_NADH_Lifetime_Avg_Cyto_ns - T.nadhTauAvAmpCytoplasm_ns);
    errMito = abs(T.pipeline_NADH_Lifetime_Avg_Mito_ns - T.nadhTauAvAmpMito_ns);
    errZone = abs([T.pipeline_NADH_Perinuclear_lifetime_ns - T.nadhTauAvAmpPerinuclear_ns; ...
        T.pipeline_NADH_Peripheral_lifetime_ns - T.nadhTauAvAmpPeripheral_ns]);
    checks(end + 1) = check('C3_highresReference', 'reference', 'Synthetic_HighRes', 'max |cytoplasm error| (ns)', ...
        max(errCyto), c3.maxAbsErrorCytoplasm_ns, verdictOf(max(errCyto) <= c3.maxAbsErrorCytoplasm_ns), '');
    checks(end + 1) = check('C3_highresReference', 'reference', 'Synthetic_HighRes', 'max |mitochondria error| (ns)', ...
        max(errMito), c3.maxAbsErrorMito_ns, verdictOf(max(errMito) <= c3.maxAbsErrorMito_ns), '');
    checks(end + 1) = check('C3_highresReference', 'reference', 'Synthetic_HighRes', 'max |zone error| (ns)', ...
        max(errZone), c3.maxAbsErrorZone_ns, verdictOf(max(errZone) <= c3.maxAbsErrorZone_ns), '');
    ds = crit.D_spatial;
    areaRel = max(abs(T.pipeline_CellArea_um2 - T.area_um2) ./ T.area_um2);
    mitoRel = max(abs(T.pipeline_MitoArea_um2 - T.mitoArea_px * 0.16) ./ (T.mitoArea_px * 0.16));
    fragOk = all(T.pipeline_MitoFragmentCount == T.mitoFragments);
    ratio = T.pipeline_MitoNetworkLength_um ./ T.mitoCentrelineLength_um;
    edgeOk = all(logical(T.pipeline_TouchesImageBorder) == logical(T.touchesEdge));
    checks(end + 1) = check('D_spatial', 'reference', 'Synthetic_HighRes', 'max relative cell-area difference', ...
        areaRel, ds.areaRelativeTolerance, verdictOf(areaRel <= ds.areaRelativeTolerance), '');
    checks(end + 1) = check('D_spatial', 'reference', 'Synthetic_HighRes', 'max relative mitochondrial-area difference', ...
        mitoRel, ds.areaRelativeTolerance, verdictOf(mitoRel <= ds.areaRelativeTolerance), '');
    checks(end + 1) = check('D_spatial', 'reference', 'Synthetic_HighRes', 'fragment count equals placed tubes', ...
        double(fragOk), 1, verdictOf(fragOk), sprintf('pipeline %s; truth %s', mat2str(T.pipeline_MitoFragmentCount'), mat2str(T.mitoFragments')));
    checks(end + 1) = check('D_spatial', 'reference', 'Synthetic_HighRes', 'network length / centreline length', ...
        min(ratio), ds.networkLengthRatioRange(1), verdictOf(all(ratio >= ds.networkLengthRatioRange(1) & ...
        ratio <= ds.networkLengthRatioRange(2))), sprintf('range %.3f-%.3f', min(ratio), max(ratio)));
    checks(end + 1) = check('D_spatial', 'reference', 'Synthetic_HighRes', 'edge flag equals reference', ...
        double(edgeOk), 1, verdictOf(edgeOk), '');
    checks(end + 1) = maskIdentityCheck(hrRoot, hrRef, hrTruth, 'highres');

    if ~isempty(opt.segmentationDependencyDir)
        [runsInfo, hrAi] = runOne(runsInfo, 'hr_unet', hrRoot, 'highres', 'ai', runRoot, opt, true);
        if ~isempty(hrAi)
            T = scoreExampleRun('cells', hrAi, fullfile(hrRoot, 'RawData'), 'highres', hrTruth, thr);
            writetable(T, fullfile(workRoot, 'cells_hr_unet.csv'));
            S = scoreExampleRun('overlap', T);
            checks(end + 1) = check('B3_aiRoutes', 'U-Net', 'Synthetic_HighRes', ...
                sprintf('F1 %s; median IoU %s', mat2str(S.F1', 3), mat2str(S.medianIoU', 3)), ...
                mean(S.F1), NaN, 'descriptive', '');
        end
    else
        checks(end + 1) = check('B3_aiRoutes', 'U-Net', 'Synthetic_HighRes', 'not run', NaN, NaN, 'not run', ...
            'no segmentationDependencyDir given');
    end
catch err
    checks(end + 1) = check('HR_section_error', 'error', '', strtok(err.message, newline), NaN, NaN, 'error', err.identifier); %#ok<AGROW>
    fprintf(2, 'HR section error: %s\n', getReport(err));
end

%% Large_FOV example: classical, reference (with QC), Cellpose
try
    [runsInfo, lrClassical] = runOne(runsInfo, 'lr_classical', lrRoot, 'lowres', 'classical', runRoot, opt, true);
    T = scoreExampleRun('cells', lrClassical, fullfile(lrRoot, 'RawData'), 'lowres', lrTruth, thr);
    writetable(T, fullfile(workRoot, 'cells_lr_classical.csv'));
    S = scoreExampleRun('overlap', T);
    b1 = crit.B1_lowresOverlap;
    ok = all(S.F1 >= b1.minF1) && all(S.medianIoU >= b1.minMedianIoU);
    [nMerged, nCellsInMerges] = countMerges(lrRoot, lrClassical, lrTruth);
    checks(end + 1) = check('B1_lowresOverlap', 'classical', 'Synthetic_LargeFOV', ...
        sprintf('F1 %s; median IoU %s', mat2str(S.F1', 3), mat2str(S.medianIoU', 3)), min(S.F1), b1.minF1, verdictOf(ok), ...
        sprintf(['unmatched reference cells: %d, of which low-photon injected: %d; ' ...
        '%d exported objects each cover >50%% of two or more reference cells (%d cells)'], ...
        sum(~T.matched), sum(~T.matched & T.lowPhotonInjected), nMerged, nCellsInMerges));
    e = abs(T.pipeline_TauAvAmp_NADH(T.matched) - T.nadhTauAvAmpCell_ns(T.matched));
    c1 = crit.C1_lowresClassical;
    ok = median(e) <= c1.maxMedianAbsError_ns && prctile(e, 95) <= c1.maxP95AbsError_ns;
    checks(end + 1) = check('C1_lowresClassical', 'classical', 'Synthetic_LargeFOV', ...
        sprintf('median %.4f, P95 %.4f ns (n=%d)', median(e), prctile(e, 95), numel(e)), median(e), ...
        c1.maxMedianAbsError_ns, verdictOf(ok), '');

    [runsInfo, lrRef] = runOne(runsInfo, 'lr_reference', lrRoot, 'lowres', 'reference', runRoot, opt, true);
    T = scoreExampleRun('cells', lrRef, fullfile(lrRoot, 'RawData'), 'lowres', lrTruth, thr);
    writetable(T, fullfile(workRoot, 'cells_lr_reference.csv'));
    e = abs(T.pipeline_TauAvAmp_NADH - T.nadhTauAvAmpCell_ns);
    c2 = crit.C2_lowresReference;
    ok = median(e) <= c2.maxMedianAbsError_ns && prctile(e, 95) <= c2.maxP95AbsError_ns;
    checks(end + 1) = check('C2_lowresReference', 'reference', 'Synthetic_LargeFOV', ...
        sprintf('median %.4f, P95 %.4f ns (n=%d)', median(e), prctile(e, 95), numel(e)), median(e), ...
        c2.maxMedianAbsError_ns, verdictOf(ok), '');
    checks(end + 1) = maskIdentityCheck(lrRoot, lrRef, lrTruth, 'lowres');
    cfg0 = getDefaultConfig(); qc = cfg0.qc;
    photonFlag = T.pipeline_NADH_Events_mean < qc.minPhotonCount | T.pipeline_FAD_Events_mean < qc.minPhotonCount;
    xi2Flag = T.pipeline_NADH_X2 >= qc.xi2FailThreshold | T.pipeline_FAD_X2 >= qc.xi2FailThreshold;
    f = crit.F_qcFlags;
    [recP, falseP] = recallFalse(photonFlag, T.lowPhotonInjected);
    [recX, falseX] = recallFalse(xi2Flag, T.xi2FailInjected);
    qcReport = load(fullfile(lrRef, 'QCReport.mat'));
    countsAgree = qcReport.qcSummary.nCellsBelowMinPhoton == sum(photonFlag) && ...
        qcReport.qcSummary.nCellsFlaggedFail == sum(xi2Flag);
    checks(end + 1) = check('F_qcFlags', 'reference+QC', 'Synthetic_LargeFOV', ...
        sprintf('low photon: recall %.3f, false %.3f; chi2 fail: recall %.3f, false %.3f; QC report counts agree %d', ...
        recP, falseP, recX, falseX, countsAgree), min(recP, recX), f.minRecall, ...
        verdictOf(recP >= f.minRecall && recX >= f.minRecall && falseP <= f.maxFalseFlagRate && ...
        falseX <= f.maxFalseFlagRate && countsAgree), sprintf('injected: %d low photon, %d chi2 fail', ...
        sum(T.lowPhotonInjected), sum(T.xi2FailInjected)));

    if opt.runCellpose
        [runsInfo, lrAi] = runOne(runsInfo, 'lr_cellpose', lrRoot, 'lowres', 'ai', runRoot, opt, true);
        if ~isempty(lrAi)
            T = scoreExampleRun('cells', lrAi, fullfile(lrRoot, 'RawData'), 'lowres', lrTruth, thr);
            writetable(T, fullfile(workRoot, 'cells_lr_cellpose.csv'));
            S = scoreExampleRun('overlap', T);
            checks(end + 1) = check('B3_aiRoutes', 'Cellpose', 'Synthetic_LargeFOV', ...
                sprintf('F1 %s; median IoU %s', mat2str(S.F1', 3), mat2str(S.medianIoU', 3)), ...
                mean(S.F1), NaN, 'descriptive', '');
        end
    else
        checks(end + 1) = check('B3_aiRoutes', 'Cellpose', 'Synthetic_LargeFOV', 'not run', NaN, NaN, 'not run', '');
    end
catch err
    checks(end + 1) = check('LR_section_error', 'error', '', strtok(err.message, newline), NaN, NaN, 'error', err.identifier); %#ok<AGROW>
    fprintf(2, 'LR section error: %s\n', getReport(err));
end

%% Dish design: registration and field- and dish-aware statistics
try
    dishRoot = fullfile(genRoot, 'Synthetic_LargeFOV_dishDesign');
    generate_example_datasets(genRoot, 'dishDesign', {'lowres'});
    dishTruthFields = readtable(fullfile(dishRoot, 'GroundTruth', 'fields.csv'), 'TextType', 'string');
    [runsInfo, dishRun] = runOne(runsInfo, 'lr_dish', dishRoot, 'lowres', 'classical', runRoot, opt, false);
    reg = readtable(fullfile(dishRun, 'ChannelRegistrationQC.csv'), 'TextType', 'string');
    shifted = dishTruthFields.fieldLabel(dishTruthFields.fadShiftRows_px ~= 0);
    isShifted = ismember(reg.ImageLabel, shifted);
    shiftErr = abs(reg.ShiftMagnitude_px(isShifted) - 1.0);
    zeroErr = reg.ShiftMagnitude_px(~isShifted);
    g = crit.G_registration;
    ok = all(shiftErr <= g.maxShiftError_px) && all(zeroErr <= g.maxShiftError_px) && all(reg.Determined);
    checks(end + 1) = check('G_registration', 'classical', 'dish design', ...
        sprintf('shifted field: |shift|=%s px (dx=%s, dy=%s); others max %.3f px', mat2str(reg.ShiftMagnitude_px(isShifted)', 4), ...
        mat2str(reg.ShiftX_px(isShifted)', 4), mat2str(reg.ShiftY_px(isShifted)', 4), max(zeroErr)), ...
        max([shiftErr; zeroErr]), g.maxShiftError_px, verdictOf(ok), 'known FAD shift: +1 row');
    aa = readtable(fullfile(dishRun, 'AcquisitionAwareStatistics.csv'), 'TextType', 'string');
    row = aa(aa.Variable == "TauAvAmp_NADH", :);
    h = crit.H_statistics;
    if height(row) == 1
        ok = row.NAcquisitionsControl == h.acquisitionsPerArm && row.NAcquisitionsTreatment == h.acquisitionsPerArm && ...
            row.NDishesControl == h.dishesPerArm && row.NDishesTreatment == h.dishesPerArm && ...
            row.DishDF == h.dishDf && row.DishStatus == "ok" && ...
            row.LmmCILower <= h.designedDifference_ns && row.LmmCIUpper >= h.designedDifference_ns && ...
            row.DishCILower <= h.designedDifference_ns && row.DishCIUpper >= h.designedDifference_ns;
        checks(end + 1) = check('H_statistics', 'classical', 'dish design', sprintf(['LMM %.4f [%.4f, %.4f], ICC %.3f; ' ...
            'dish %.4f [%.4f, %.4f], df %g, status %s; acquisitions %d/%d, dishes %d/%d'], row.LmmEstimate, ...
            row.LmmCILower, row.LmmCIUpper, row.ICC, row.DishEstimate, row.DishCILower, row.DishCIUpper, row.DishDF, ...
            row.DishStatus, row.NAcquisitionsControl, row.NAcquisitionsTreatment, row.NDishesControl, row.NDishesTreatment), ...
            row.DishEstimate, h.designedDifference_ns, verdictOf(ok), 'designed difference 0.05 ns');
    else
        checks(end + 1) = check('H_statistics', 'classical', 'dish design', 'TauAvAmp_NADH row missing', ...
            NaN, NaN, 'fail', sprintf('%d rows', height(row)));
    end
    % I-b  A repeated CLI run gives identical canonical tables and masks.
    [runsInfo, dishRun2] = runOne(runsInfo, 'lr_dish_repeat', dishRoot, 'lowres', 'classical', runRoot, opt, false);
    same = canonicalIdentical(dishRun, dishRun2);
    checks(end + 1) = check('I_reproducibility', 'classical', 'dish design', 'repeat run identical (isequaln)', ...
        double(same), 1, verdictOf(same), 'MainTable, GroupedTable, AcquisitionAwareStatistics, label masks');
catch err
    checks(end + 1) = check('DISH_section_error', 'error', '', strtok(err.message, newline), NaN, NaN, 'error', err.identifier); %#ok<AGROW>
    fprintf(2, 'DISH section error: %s\n', getReport(err));
end

%% Signal sweep (descriptive)
try
    for b = {'lowres', 'highres'}
        generate_example_datasets(genRoot, 'signalSweep', b);
        if strcmp(b{1}, 'lowres'); name = 'Synthetic_LargeFOV_signalSweep'; else; name = 'Synthetic_HighRes_signalSweep'; end
        sweepRoot = fullfile(genRoot, name);
        sweepTruth = readTruth(sweepRoot);
        [runsInfo, sweepRun] = runOne(runsInfo, ['sweep_' b{1} '_classical'], sweepRoot, b{1}, 'classical', runRoot, opt, false);
        T = scoreExampleRun('cells', sweepRun, fullfile(sweepRoot, 'RawData'), b{1}, sweepTruth, thr);
        writetable(T, fullfile(workRoot, ['cells_sweep_' b{1} '_classical.csv']));
        S = scoreExampleRun('overlap', T);
        if strcmp(b{1}, 'highres')
            [runsInfo, sweepRef] = runOne(runsInfo, 'sweep_highres_reference', sweepRoot, b{1}, 'reference', runRoot, opt, false);
            R = scoreExampleRun('cells', sweepRef, fullfile(sweepRoot, 'RawData'), b{1}, sweepTruth, thr);
            writetable(R, fullfile(workRoot, 'cells_sweep_highres_reference.csv'));
            errs = splitapply(@(a, t) median(abs(a - t)), R.pipeline_NADH_Lifetime_Avg_Cyto_ns, R.nadhTauAvAmpCytoplasm_ns, findgroups(R.photonScale));
            lifetimeText = sprintf('cytoplasm lifetime median |error| (reference masks) %s ns', mat2str(errs', 3));
        else
            mm = T.matched;
            errs = splitapply(@(a, t) median(abs(a - t), 'omitnan'), T.pipeline_TauAvAmp_NADH(mm), T.nadhTauAvAmpCell_ns(mm), findgroups(T.photonScale(mm)));
            lifetimeText = sprintf('lifetime median |error| %s ns', mat2str(errs', 3));
        end
        scales = splitapply(@(x) x(1), T.photonScale, findgroups(T.fieldLabel));
        checks(end + 1) = check('J_signalSweep', 'classical', name, sprintf('photon scale %s: F1 %s, median IoU %s; %s', ...
            mat2str(scales', 3), mat2str(S.F1', 3), mat2str(S.medianIoU', 3), lifetimeText), NaN, NaN, 'descriptive', ''); %#ok<AGROW>
    end
catch err
    checks(end + 1) = check('SWEEP_section_error', 'error', '', strtok(err.message, newline), NaN, NaN, 'error', err.identifier); %#ok<AGROW>
    fprintf(2, 'SWEEP section error: %s\n', getReport(err));
end

%% Report
report = struct('criteriaVersion', crit.version, 'matlab', version, ...
    'pipelineCommit', gitCommit(fileparts(toolDir)), 'generated', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), ...
    'checks', checks, 'runs', runsInfo, 'options', opt);
fid = fopen(fullfile(workRoot, 'report.json'), 'w');
fwrite(fid, jsonencode(report, 'PrettyPrint', true), 'char'); fclose(fid);
writetable(struct2table(checks), fullfile(workRoot, 'checks.csv'));
writeMarkdown(fullfile(workRoot, 'report.md'), report);
fprintf('\n%-24s %-14s %-12s %s\n', 'check', 'route', 'verdict', 'metric');
for i = 1:numel(checks)
    fprintf('%-24s %-14s %-12s %s\n', checks(i).id, checks(i).route, checks(i).verdict, checks(i).metric);
end
end

%% ------------------------------------------------------------------------
function c = baseConfig(outputRoot)
% Model-free defaults for preflight checks: routing, calibration and units
% do not depend on the segmentation route, and the AI routes would add an
% unrelated dependency check.
c = getDefaultConfig();
c.outputRoot = outputRoot;
c.lowRes.segmentationMethod = 'classical';
c.highRes.segmentationMethod = 'classical';
end

function [runsInfo, outRoot] = runOne(runsInfo, name, datasetDir, mode, route, runRoot, opt, qcOn)
config = baseConfig(fullfile(runRoot, name));
if isfolder(config.outputRoot); rmdir(config.outputRoot, 's'); end
config.qc.enabled = qcOn;
config.stats.acquisitionAware.dishPattern = 'PD\s*(\d+)';
maskRoot = fullfile(datasetDir, 'GroundTruth', 'Masks');
switch route
    case 'classical'
        config.lowRes.segmentationMethod = 'classical';
        config.highRes.segmentationMethod = 'classical';
    case 'reference'
        branch = 'lowRes'; if strcmp(mode, 'highres'); branch = 'highRes'; end
        config.(branch).segmentationAdapter = @referenceMaskSegmentationAdapter;
        config.(branch).segmentationOptions = struct('referenceMaskRoot', maskRoot);
    case 'ai'
        config.lowRes.segmentationMethod = 'ai';
        config.highRes.segmentationMethod = 'ai';
        config.segmentationDependencyDir = opt.segmentationDependencyDir;
end
t0 = tic;
outRoot = '';
status = 'failed';
try
    run = runFlimAnalysis(fullfile(datasetDir, 'RawData'), config);
    status = run.status;
    if strcmp(run.status, 'completed'); outRoot = run.outputRoot; end
catch err
    status = ['error: ' err.identifier ' ' err.message];
end
[~, dsName] = fileparts(datasetDir);
runsInfo(end + 1) = struct('name', name, 'dataset', dsName, 'route', route, ...
    'status', status, 'seconds', toc(t0), 'outputRoot', outRoot);
fprintf('[%s] %s (%.1f s)\n', name, status, toc(t0));
end

function T = readTruth(root)
T = readtable(fullfile(root, 'GroundTruth', 'cells.csv'), 'TextType', 'string');
end

function c = check(id, route, dataset, metric, value, threshold, verdict, note)
c = struct('id', id, 'route', route, 'dataset', dataset, 'metric', metric, ...
    'value', value, 'threshold', threshold, 'verdict', verdict, 'note', note);
end

function v = verdictOf(ok)
if ok; v = 'pass'; else; v = 'fail'; end
end

function c = maskIdentityCheck(datasetRoot, runOut, truth, mode)
labels = unique(truth.fieldLabel, 'stable');
same = true;
for i = 1:numel(labels)
    label = char(labels(i)); stem = matlab.lang.makeValidName(label);
    names = {'_CellLabels.tif'};
    if strcmp(mode, 'highres'); names = [names, {'_NucleusMask.tif', '_MitoMask.tif'}]; end
    for k = 1:numel(names)
        ref = imread(fullfile(datasetRoot, 'GroundTruth', 'Masks', [label names{k}]));
        out = imread(fullfile(runOut, stem, [stem names{k}]));
        same = same && isequal(double(ref) > 0, double(out) > 0) && ...
            (k > 1 || isequal(double(ref), double(out)));
    end
end
c = check('E_maskExport', 'reference', mode, 'exported masks equal reference masks', ...
    double(same), 1, verdictOf(same), 'pixel-exact');
end

function [nMerged, nCells] = countMerges(datasetRoot, runOut, truth)
% Exported objects that cover more than half of the area of two or more
% reference cells (merged neighbours).
nMerged = 0; nCells = 0;
labels = unique(truth.fieldLabel, 'stable');
for i = 1:numel(labels)
    label = char(labels(i)); stem = matlab.lang.makeValidName(label);
    ref = double(imread(fullfile(datasetRoot, 'GroundTruth', 'Masks', [label '_CellLabels.tif'])));
    pred = double(imread(fullfile(runOut, stem, [stem '_CellLabels.tif'])));
    refArea = accumarray(ref(ref > 0), 1, [max(ref(:)) 1]);
    both = ref > 0 & pred > 0;
    [pairs, ~, ic] = unique([ref(both) pred(both)], 'rows');
    overlap = accumarray(ic, 1);
    covered = overlap ./ refArea(pairs(:, 1)) > 0.5;
    perPred = accumarray(pairs(covered, 2), 1, [max(pred(:)) 1]);
    nMerged = nMerged + sum(perPred >= 2);
    nCells = nCells + sum(perPred(perPred >= 2));
end
end

function [failed, msg] = preflightFails(root, outRoot)
c = baseConfig(outRoot);
failed = false; msg = '';
try
    preflightFlimAnalysis(root, c);
catch err
    failed = true; msg = [err.identifier ': ' strtok(err.message, newline)];
end
end

function dst = copyDataset(src, dst)
if isfolder(dst); rmdir(dst, 's'); end
mkdir(dst);
copyfile(fullfile(src, 'RawData'), fullfile(dst, 'RawData'));
copyfile(fullfile(src, 'GroundTruth'), fullfile(dst, 'GroundTruth'));
end

function retagResolution(folder, pixelSize_um)
files = dir(fullfile(folder, '*.tiff'));
for i = 1:numel(files)
    p = fullfile(files(i).folder, files(i).name);
    t = Tiff(p, 'r+');
    t.setTag('XResolution', 1e4 / pixelSize_um);
    t.setTag('YResolution', 1e4 / pixelSize_um);
    t.rewriteDirectory();
    t.close();
end
end

function rescaleTiff(path, factor)
info = imfinfo(path);
data = single(imread(path)) * factor;
t = Tiff(path, 'w');
tags = struct('ImageLength', size(data, 1), 'ImageWidth', size(data, 2), ...
    'Photometric', Tiff.Photometric.MinIsBlack, 'BitsPerSample', 32, 'SamplesPerPixel', 1, ...
    'SampleFormat', Tiff.SampleFormat.IEEEFP, 'PlanarConfiguration', Tiff.PlanarConfiguration.Chunky, ...
    'Compression', Tiff.Compression.None, 'ResolutionUnit', Tiff.ResolutionUnit.Centimeter, ...
    'XResolution', info.XResolution, 'YResolution', info.YResolution);
t.setTag(tags); t.write(data); t.close();
end

function [recall, falseRate] = recallFalse(flag, injected)
flag = logical(flag); injected = logical(injected);
recall = sum(flag & injected) / max(sum(injected), 1);
falseRate = sum(flag & ~injected) / max(sum(~injected), 1);
end

function same = canonicalIdentical(a, b)
same = true;
for f = {'MainTable.mat', 'GroupedTable.mat', 'AcquisitionAwareStatistics.mat', 'ChannelRegistrationQC.mat'}
    if isfile(fullfile(a, f{1})) || isfile(fullfile(b, f{1}))
        same = same && isequaln(load(fullfile(a, f{1})), load(fullfile(b, f{1})));
    end
end
masks = dir(fullfile(a, '**', '*_CellLabels.tif'));
for i = 1:numel(masks)
    rel = extractAfter(fullfile(masks(i).folder, masks(i).name), strlength(a));
    same = same && isequal(imread(fullfile(a, rel)), imread(fullfile(b, rel)));
end
end

function c = gitCommit(repoSrc)
[status, out] = system(sprintf('git -C "%s" rev-parse HEAD', repoSrc));
if status == 0; c = strtrim(out); else; c = 'unknown'; end
end

function writeMarkdown(path, report)
fid = fopen(path, 'w');
fprintf(fid, '# Synthetic verification report\n\nSimulations of fitted-map processing; not biological data.\n\n');
fprintf(fid, '- Criteria version: %s\n- MATLAB: %s\n- Pipeline commit: %s\n- Generated: %s\n\n', ...
    report.criteriaVersion, report.matlab, report.pipelineCommit, report.generated);
fprintf(fid, '| Check | Route | Dataset | Verdict | Result | Note |\n|---|---|---|---|---|---|\n');
for i = 1:numel(report.checks)
    c = report.checks(i);
    fprintf(fid, '| %s | %s | %s | %s | %s | %s |\n', c.id, c.route, c.dataset, c.verdict, ...
        strrep(c.metric, '|', '/'), strrep(c.note, '|', '/'));
end
fprintf(fid, '\n## Runs\n\n| Run | Dataset | Route | Status | Seconds |\n|---|---|---|---|---|\n');
for i = 1:numel(report.runs)
    r = report.runs(i);
    fprintf(fid, '| %s | %s | %s | %s | %.1f |\n', r.name, r.dataset, r.route, strrep(r.status, '|', '/'), r.seconds);
end
fclose(fid);
end
