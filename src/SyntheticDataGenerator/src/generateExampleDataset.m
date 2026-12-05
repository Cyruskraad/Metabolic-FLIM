function summary = generateExampleDataset(config)
%GENERATEEXAMPLEDATASET Write one synthetic fitted-TIFF dataset.
%
%   SUMMARY = GENERATEEXAMPLEDATASET(CONFIG) writes, under CONFIG.outputRoot,
%
%     RawData/NADH/<field>/<field>_<token>.tiff   nine fitted-map tokens
%     RawData/FAD/<field>/<field>_<token>.tiff    per channel and field
%     GroundTruth/Masks/<field>_CellLabels.tif     reference cell labels
%                     (_NucleusMask, _CytoplasmMask, _MitoMask at high res.)
%     GroundTruth/cells.csv                        known per-cell values
%     GroundTruth/fields.csv                       per-field design and effects
%     GroundTruth/ground_truth.json                settings, seeds, digests
%
%   RawData is the dataset root to give the pipeline. Tokens, folder
%   layout, float32 sample format, resolution tags (pixels per centimetre)
%   and the lifetime unit (seconds) follow the real SymPhoTime 64 exports
%   of this project; the TIFF Software tag names this generator instead.
%
%   The same CONFIG (including randomSeed) reproduces byte-identical TIFFs.
%   Random streams: one design stream for dish and field effects, and per
%   field a geometry stream, a truth stream and a noise stream. With
%   CONFIG.sameGeometryForAllFields the geometry and truth streams are
%   identical for every field, so only photons and noise differ.
%
%   See also GETSYNTHETICEXAMPLECONFIG, BUILDEXAMPLEGEOMETRY,
%   SIMULATEEXAMPLEMAPS, GENERATE_EXAMPLE_DATASETS.

if isempty(config.outputRoot)
    error('generateExampleDataset:NoOutputRoot', 'config.outputRoot must be set.');
end
rawRoot = fullfile(config.outputRoot, 'RawData');
maskRoot = fullfile(config.outputRoot, 'GroundTruth', 'Masks');
for d = {fullfile(rawRoot, 'NADH'), fullfile(rawRoot, 'FAD'), maskRoot}
    if ~isfolder(d{1}); mkdir(d{1}); end
end

tokens = {'events', 'Events', 'Events[Cnts]'; ...
          'iSum', 'I_Sum', 'I_Sum[]'; ...
          'aRel0', 'A_rel(0)', 'A_rel(0)[]'; ...
          'aRel1', 'A_rel(1)', 'A_rel(1)[]'; ...
          'tau1', 'Tau[1]', 'Tau[1][ns]'; ...
          'tau2', 'Tau[2]', 'Tau[2][ns]'; ...
          'tauAvAmp', 'tau_Av_Amp', 'tau_Av_Amp[ns]'; ...
          'tauAvInt', 'tau_Av_Int', 'tau_Av_Int[ns]'; ...
          'xi2', 'Xi^2', 'Xi^2[a.u.]'};
lifetimeFields = {'tau1', 'tau2', 'tauAvAmp', 'tauAvInt'};
toStorage = 1e-9;   % ns -> s, as in the real exports

nFields = numel(config.fields);
designStream = RandStream('mt19937ar', 'Seed', config.randomSeed);
dishKeys = unique(arrayfun(@(f) sprintf('%s|%d', f.arm, f.dish), config.fields, 'UniformOutput', false));
dishEffect = containers.Map(dishKeys, num2cell(config.dishSd_ns * randn(designStream, 1, numel(dishKeys))));
fieldEffect = config.fieldSd_ns * randn(designStream, 1, nFields);
tauSpan = config.nadh.tauBound_ns - config.nadh.tauFree_ns;

allCells = {};
fieldRows = cell(nFields, 1);
for f = 1:nFields
    field = config.fields(f);
    if config.sameGeometryForAllFields
        streamIndex = 1;
    else
        streamIndex = f;
    end
    geomStream = RandStream('mt19937ar', 'Seed', config.randomSeed + 1000 * streamIndex + 1);
    truthStream = RandStream('mt19937ar', 'Seed', config.randomSeed + 1000 * streamIndex + 2);
    noiseStream = RandStream('mt19937ar', 'Seed', config.randomSeed + 1000 * f + 3);

    armDifference_ns = config.designedDifference_ns * strcmp(field.arm, 'PBM');
    dish_ns = dishEffect(sprintf('%s|%d', field.arm, field.dish));
    tauShift_ns = armDifference_ns + dish_ns + fieldEffect(f);
    effects = struct('freeFractionShift', -tauShift_ns / tauSpan);

    geom = buildExampleGeometry(config, field, geomStream);
    [nadh, fad, truth] = simulateExampleMaps(config, field, geom, effects, truthStream, noiseStream);

    for c = {'NADH', 'FAD'}
        if strcmp(c{1}, 'NADH'); data = nadh; else; data = fad; end
        folder = fullfile(rawRoot, c{1}, field.label);
        if ~isfolder(folder); mkdir(folder); end
        for t = 1:size(tokens, 1)
            values = data.(tokens{t, 1});
            if ismember(tokens{t, 1}, lifetimeFields)
                values = values * toStorage;
            end
            writeExampleTiff(fullfile(folder, sprintf('%s_%s.tiff', field.label, tokens{t, 2})), ...
                single(values), config.pixelSize_um, tokens{t, 3}, config.tiffSoftwareTag, 'float');
        end
    end
    writeExampleTiff(fullfile(maskRoot, [field.label '_CellLabels.tif']), uint16(geom.cellLabels), ...
        config.pixelSize_um, 'reference cell labels', config.tiffSoftwareTag, 'uint');
    if strcmp(config.branch, 'highres')
        writeExampleTiff(fullfile(maskRoot, [field.label '_NucleusMask.tif']), uint8(geom.nucleus), ...
            config.pixelSize_um, 'reference nucleus mask', config.tiffSoftwareTag, 'uint');
        writeExampleTiff(fullfile(maskRoot, [field.label '_CytoplasmMask.tif']), uint8(geom.cytoplasm), ...
            config.pixelSize_um, 'reference cytoplasm mask', config.tiffSoftwareTag, 'uint');
        writeExampleTiff(fullfile(maskRoot, [field.label '_MitoMask.tif']), uint8(geom.mito), ...
            config.pixelSize_um, 'reference mitochondrial mask', config.tiffSoftwareTag, 'uint');
    end

    % Per-cell known values: geometry + truth, one row per reference cell.
    geomTable = struct2table(geom.cells, 'AsArray', true);
    geomTable = renamevars(geomTable, 'label', 'cellLabel');
    truthTable = struct2table(truth, 'AsArray', true);
    truthTable.cellLabel = [];
    truthTable.area_px = [];
    cells = [geomTable, truthTable];
    cells.area_um2 = cells.area_px * config.pixelSize_um ^ 2;
    nRows = height(cells);
    cells = [table(repmat(string(field.label), nRows, 1), repmat(string(field.arm), nRows, 1), ...
        repmat(field.dish, nRows, 1), repmat(field.field, nRows, 1), repmat(field.photonScale, nRows, 1), ...
        'VariableNames', {'fieldLabel', 'arm', 'dish', 'field', 'photonScale'}), cells]; %#ok<AGROW>
    allCells{end + 1} = cells; %#ok<AGROW>
    fieldRows{f} = table(string(field.label), string(field.arm), field.dish, field.field, ...
        field.photonScale, field.edgeCell, field.fadShift(1), field.fadShift(2), armDifference_ns, ...
        dish_ns, fieldEffect(f), nRows, ...
        'VariableNames', {'fieldLabel', 'arm', 'dish', 'field', 'photonScale', 'edgeCell', ...
        'fadShiftRows_px', 'fadShiftCols_px', 'designedDifference_ns', 'dishEffect_ns', ...
        'fieldEffect_ns', 'nCells'});
end

cellsTable = vertcat(allCells{:});
fieldsTable = vertcat(fieldRows{:});
writetable(cellsTable, fullfile(config.outputRoot, 'GroundTruth', 'cells.csv'));
writetable(fieldsTable, fullfile(config.outputRoot, 'GroundTruth', 'fields.csv'));

record = struct();
record.schema = config.schema;
record.statement = ['Synthetic fitted maps for testing fitted-map processing. ' ...
    'No decays were simulated or fitted. Not biological data.'];
record.branch = config.branch;
record.variant = config.variant;
record.randomSeed = config.randomSeed;
record.pixelSize_um = config.pixelSize_um;
record.imageSize_px = config.imageSize_px;
record.lifetimeStorageUnit = config.lifetimeStorageUnit;
record.dishPattern = config.dishPattern;
record.generatedWith = struct('matlab', version, 'generatorConfig', 'getSyntheticExampleConfig');
cfg = config; cfg = rmfield(cfg, 'fields'); cfg.outputRoot = '';
record.config = cfg;
record.fields = table2struct(fieldsTable);
record.files = digestFiles(config.outputRoot);
fid = fopen(fullfile(config.outputRoot, 'GroundTruth', 'ground_truth.json'), 'w');
cleanup = onCleanup(@() fclose(fid));
fwrite(fid, jsonencode(record, 'PrettyPrint', true), 'char');
clear cleanup;

summary = struct('outputRoot', config.outputRoot, 'datasetRoot', rawRoot, ...
    'cells', cellsTable, 'fields', fieldsTable);
end

%% ------------------------------------------------------------------------
function writeExampleTiff(filePath, data, pixelSize_um, description, software, kind)
t = Tiff(filePath, 'w');
closer = onCleanup(@() t.close());
tags = struct();
tags.ImageLength = size(data, 1);
tags.ImageWidth = size(data, 2);
tags.Photometric = Tiff.Photometric.MinIsBlack;
tags.SamplesPerPixel = 1;
tags.PlanarConfiguration = Tiff.PlanarConfiguration.Chunky;
tags.ResolutionUnit = Tiff.ResolutionUnit.Centimeter;
tags.XResolution = 1e4 / pixelSize_um;
tags.YResolution = 1e4 / pixelSize_um;
tags.ImageDescription = char(description);
tags.Software = char(software);
switch kind
    case 'float'
        tags.BitsPerSample = 32;
        tags.SampleFormat = Tiff.SampleFormat.IEEEFP;
        tags.Compression = Tiff.Compression.None;
    case 'uint'
        tags.BitsPerSample = 8 * numel(typecast(cast(0, class(data)), 'uint8'));
        tags.SampleFormat = Tiff.SampleFormat.UInt;
        tags.Compression = Tiff.Compression.LZW;
end
t.setTag(tags);
t.write(data);
clear closer
end

function files = digestFiles(root)
listing = dir(fullfile(root, '**', '*.tif*'));
files = struct('path', {}, 'sha256', {}, 'bytes', {});
for i = 1:numel(listing)
    full = fullfile(listing(i).folder, listing(i).name);
    rel = strrep(extractAfter(full, strlength(root) + 1), filesep, '/');
    files(end + 1) = struct('path', char(rel), 'sha256', sha256File(full), ...
        'bytes', listing(i).bytes); %#ok<AGROW>
end
end

function hex = sha256File(path)
md = java.security.MessageDigest.getInstance('SHA-256');
fid = fopen(path, 'r');
bytes = fread(fid, inf, '*uint8');
fclose(fid);
md.update(typecast(bytes, 'int8'));
digest = typecast(md.digest(), 'uint8');
hex = lower(reshape(dec2hex(digest, 2)', 1, []));
end
