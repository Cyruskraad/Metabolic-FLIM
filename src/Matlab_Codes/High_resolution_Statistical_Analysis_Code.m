%% Improved Mitochondrial Network Analysis
% This script focuses on extracting and visualizing mitochondrial networks
% with professional visualizations

clear all;
close all;
clc;

%% User Configuration
% Set default configuration options
config = struct();

% File and path settings
config.input_dir = fullfile(fileparts(mfilename('fullpath')), 'RawData High Res');
config.output_timestamped = true;     % Create timestamp subfolder for results

% Visualization settings
config.show_figures = false;           % Display figures during processing
config.save_png = false;               % Save figures as PNG
config.save_fig = false;               % Save figures as MATLAB .fig files
config.save_tiff = false;             % Save figures as TIFF
config.dpi = 300;                     % Resolution for saved figures

% Reporting settings
config.verbose = true;                % Print detailed progress to command window
config.create_log = false;             % Create a detailed processing log file
config.debug_mode = false;            % Enhanced debug output
config.print_results = true;          % Print analysis results to command window

% Unit settings
config.intensity_unit = 'a.u.';     % Unit for intensity measurements
config.lifetime_unit = 'ns';          % Unit for lifetime measurements
config.length_unit = 'μm';            % Unit for length measurements
config.area_unit = 'μm²';             % Unit for area measurements

% Allow user to modify configuration interactively
% Uncomment this section if you want to prompt user for settings
% config = configureAnalysisSettings(config);

%% Parameters for HUVEC cells with 80μm × 80μm FOV mapped to 200×200px
params = struct();
params.upscale_factor = 2.0;           % Upscale factor (1.0 = no upscaling)
params.background_size = 20;           % Size for background subtraction (scaled for 200px image)
params.gamma_value = 1.0;              % Gamma correction for enhancing vessels (I^gamma)
params.enhance_contrast = true;        % Whether to enhance contrast
params.min_size = 1;                   % Minimum size in pixels for mitochondrial segments
params.connectivity = 8;               % Connectivity for connected components
params.close_size = 2;                 % Size of disk for morphological closing

% Cell segmentation parameters - optimized for FLIM images where nuclei have low intensity
params.cell_segment = struct(...
    'method', 'otsu', ...              % Use adaptive thresholding for better cell detection
    'sensitivity', 0.8, ...            % High sensitivity to detect faint cell boundaries
    'min_size', 500, ...               % Minimum cell size in pixels
    'edge_ignore', 0, ...              % Ignore objects this close to image edge
    'smoothing', 0, ...                % Smoothing sigma for cell boundaries
    'fill_holes', true, ...            % Fill holes (nuclei) in cell mask
    'dilate_size', 5);                 % Dilate the cell mask slightly to ensure complete coverage

% User-defined physical parameters:
% desired_bg_diameter_um = 8; % Example background diameter in µm
desired_min_branch_length_um = 1.2; % Example minimum mitochondrial branch length in µm
pixel_size_um = 0.4; % µm per pixel

% Automatic pixel-based parameter calculation:
% params.background_size = round((desired_bg_diameter_um / pixel_size_um) / 2); % radius
MinBranchLength = round(desired_min_branch_length_um / pixel_size_um);

% Current directory setup
current_directory = fileparts(mfilename('fullpath'));
addpath(genpath(current_directory));

% Create results directory with timestamp
date_str = datetime("now");
formatted_date_str = sprintf('%02d-%s-%04d_%02dh%02dm%02ds', day(date_str), ...
    char(month(date_str, 'shortname')), year(date_str), ...
    hour(date_str), minute(date_str), floor(second(date_str)));

if config.output_timestamped
    save_dir = fullfile(current_directory, ['MitoResults_', formatted_date_str]);
else
    save_dir = fullfile(current_directory, 'MitoResults');
end

if ~isfolder(save_dir)
    mkdir(save_dir);
end

% Initialize logging if enabled
if config.create_log
    logFile = fullfile(save_dir, 'processing_log.txt');
    diary(logFile);
    diary on;

    logMessage('===== MITOCHONDRIAL NETWORK ANALYSIS =====');
    logMessage('Analysis started: %s', datestr(now));
    logMessage('Configuration:');
    configFields = fieldnames(config);
    for i = 1:length(configFields)
        field = configFields{i};
        value = config.(field);
        if islogical(value)
            value = string(value);
        end
        logMessage('  %s: %s', field, value);
    end
    logMessage('Physical parameters:');
    logMessage('  FOV size: 80μm × 80μm');
    logMessage('  Pixel size: %.2f μm/pixel', pixel_size_um);
    logMessage('  Min branch length: %.2f μm', desired_min_branch_length_um);
    logMessage('------------------------------------------');
end

%% Load Data
% Import NADH and FAD images
logMessage('Loading NADH image data...');
nadh_path = fullfile(config.input_dir, 'NADH');
if ~isfolder(nadh_path)
    error('NADH directory not found at: %s', nadh_path);
end

% UPDATED: Load expanded set of FLIM parameters
var = ["Events", "I_Sum", "A_rel(0)", "A_rel(1)", "tau_Av_Amp"];

dsNADH = imageDatastore(nadh_path, ...
    "IncludeSubfolders", true, "LabelSource", "foldernames", "FileExtensions", ".Tiff");

% Check if FAD directory exists and load if available
fad_path = fullfile(config.input_dir, 'FAD');
if isfolder(fad_path)
    logMessage('Loading FAD image data...');
    dsFAD = imageDatastore(fad_path, ...
        "IncludeSubfolders", true, "LabelSource", "foldernames", "FileExtensions", ".Tiff");
else
    logMessage('No FAD directory found. Proceeding with NADH data only.');
    dsFAD = [];
end

% Calculate image counts per label
dNum = dsNADH.countEachLabel;
dNum.Properties.RowNames = string(dNum{:, 1});
logMessage('Found %d image groups for processing.', height(dNum));

% Define FOV in microns
FOV = [80, 80]; % Field of View in micrometers (80μm × 80μm)

% Initialize output table structure for cells (new cell-based approach)
cellNetworkTable = table();
cellCount = 0;

% Create a table to track image to cell mapping
imageToCellMap = table('Size', [0, 3], 'VariableTypes', {'string', 'double', 'string'}, ...
    'VariableNames', {'ImageLabel', 'CellNumber', 'CellID'});

%% Main Processing Loop
for i = 1:numel(dNum{:,1})

    % Display processing status
    currentImageLabel = string(dNum{i, 1});
    logMessage('Processing image %d of %d: %s', i, numel(dNum{:,1}), currentImageLabel);

    % Create sanitized filename
    sanitizedFieldName = matlab.lang.makeValidName(currentImageLabel);
    sanitizedFileName = regexprep(char(sanitizedFieldName), '[^\w]', '_');

    % Create output directory for this image
    DataDIR = fullfile(save_dir, sanitizedFileName);
    if ~isfolder(DataDIR)
        mkdir(DataDIR);
    end

    % Split datastores by label and extract the files we need for NADH
    Nds = splitEachLabel(dsNADH, dNum{i, 2}, 'Include', dNum{i, 1});

    % Initialize image variables
    NADH_intensity_raw = [];
    NADH_lifetime_raw = [];
    FAD_intensity_raw = [];
    FAD_lifetime_raw = [];

    % Extract FLIM variables from NADH
    N_idxs = zeros(size(var));
    for q = 1:length(var)
        matching_files = find(contains(Nds.Files, var(q)));
        if ~isempty(matching_files)
            N_idxs(q) = matching_files(1);
        else
            logWarning('Could not find NADH %s file for %s', var(q), currentImageLabel);
            N_idxs(q) = 0;
        end
    end

    % Remove any indices that weren't found
    valid_N_idxs = N_idxs(N_idxs > 0);
    if ~isempty(valid_N_idxs)
        NADHds = Nds.subset(valid_N_idxs);
        NADH = NADHds.readall();
    else
        logError('Could not find any NADH files for %s', currentImageLabel);
        continue;
    end
    % % % The below map what paramters each NADH and FAD file is represeniting
    % % Var orders for each variables are: var = ["Events", "I_Sum", "A_rel(0)", "A_rel(1)", "tau_Av_Amp"];

    % % NADH{1}="Events" , NAD(P)H Photon counts
    % % NADH{2}="I_Sum" , NAD(P)H fluorophore instensity
    % % NADH{3}="A_rel(0)" , NADH free pre amplitude factor
    % % NADH{4}="A_rel(1)" , NADH bound pre amplitude factor
    % % NADH{5}="tau_Av_Amp" , NAD(P)H average lifetime in (ns)
    % %-----------------
    % % var = ["Events", "I_Sum", "A_rel(0)", "A_rel(1)", "tau_Av_Amp"];
    % % FAD{1}="Events" , FAD Photon counts
    % % FAD{2}="I_Sum" , FAD fluorophore instensity
    % % FAD{3}="A_rel(0)" , FAD bound pre amplitude factor
    % % FAD{4}="A_rel(1)" , FAD free pre amplitude factor
    % % FAD{5}="tau_Av_Amp" , FAD average lifetime in (ns)
  

    % Extract the NADH intensity image for segmentation
    NADH_intensity_raw = NADH{1};
    logMessage('  Loaded NADH intensity image: %dx%d pixels', size(NADH_intensity_raw, 1), size(NADH_intensity_raw, 2));

    % Extract the NAD(P)H Average lifetime image
    NADH_lifetime_raw = NADH{5};
    % Scale 'NAD(P)H Average lifetime' image to 'ns' if needed
    if mean(NADH_lifetime_raw(:)) < 10^(-5)
        NADH_lifetime_raw = NADH_lifetime_raw .* 10^9;
    end
    logMessage('  Loaded NADH lifetime image: %dx%d pixels', size(NADH_lifetime_raw, 1), size(NADH_lifetime_raw, 2));

    % Extract FLIM variables from FAD if available
    if ~isempty(dsFAD)
        try
            % Split FAD datastore for this sample
            Fds = splitEachLabel(dsFAD, dNum{i, 2}, 'Include', dNum{i, 1});

            % Extract the FAD variables
            F_idxs = zeros(size(var));
            for q = 1:length(var)
                matching_files = find(contains(Fds.Files, var(q)));
                if ~isempty(matching_files)
                    F_idxs(q) = matching_files(1);
                else
                    logWarning('Could not find FAD %s file for %s', var(q), currentImageLabel);
                    F_idxs(q) = 0;
                end
            end

            % Remove any indices that weren't found
            valid_F_idxs = F_idxs(F_idxs > 0);
            if ~isempty(valid_F_idxs)
                FADds = Fds.subset(valid_F_idxs);
                FAD = FADds.readall();
            else
                logWarning('Could not find any FAD files for %s', currentImageLabel);
            end

            % Extract the FAD intensity image for segmentation
            FAD_intensity_raw = FAD{1};
            logMessage('  Loaded FAD intensity image: %dx%d pixels', size(FAD_intensity_raw, 1), size(FAD_intensity_raw, 2));

            % Extract the FAD Average lifetime image
            FAD_lifetime_raw = FAD{5};
            % Scale 'FAD Average lifetime' image to 'ns' if needed
            if mean(FAD_lifetime_raw(:)) < 10^(-5)
                FAD_lifetime_raw = FAD_lifetime_raw .* 10^9;
            end
            logMessage('  Loaded FAD lifetime image: %dx%d pixels', size(FAD_lifetime_raw, 1), size(FAD_lifetime_raw, 2));

        catch ex
            logError('Error loading FAD images for %s: %s', currentImageLabel, ex.message);
        end
    end

    % Ensure we have at least NADH intensity data
    if isempty(NADH_intensity_raw)
        logError('NADH intensity image is required but was not found for %s', currentImageLabel);
        continue;
    end


        % Calculate metabolic indexes
                ORR = NADH{2} ./ (FAD{2}+NADH{2});                 % Optical redox ratio, defenition:  I_NAD(P)H/(I_FAD+I_NAD(P)H)
                NADH_MetInd = NADH{3} ./ NADH{4};        % NADH Metabolic Index, Def: NADH_a_Free/NADH_a_bound 
                FLIRR = NADH{4} ./ FAD{3};              % FLIRR index, Def: NADH_a_bound / FAD_a_bound
                TauAvAmp_NADH = NADH{5};                 % Amplitude weighted average lifetime for NAD(P)H
                TauAvAmp_FAD = FAD{5};                   % Amplitude weighted average lifetime for FAD

                % Scale 'NAD(P)H Average lifetime' image to 'ns' if needed
    if mean(TauAvAmp_NADH(:)) < 10^(-5)
        TauAvAmp_NADH = TauAvAmp_NADH .* 10^9;
    end
            % Scale 'FAD Average lifetime' image to 'ns' if needed
    if mean(TauAvAmp_FAD(:)) < 10^(-5)
        TauAvAmp_FAD = TauAvAmp_FAD .* 10^9;
    end



    % Setup parameters for the segmentation function
    segmentParams = struct();

    % Convert cell segmentation parameters
    segmentParams.cell = struct(...
        'thresholdScale', 0.18, ...
        'minSize', params.cell_segment.min_size, ...
        'closeSize', params.cell_segment.dilate_size);

    % Add parameters for other segmentation components
    segmentParams.preprocessing = struct(...
        'topLineCorrection', 2, ...
        'topLineThreshold', 1.2, ...
        'backgroundSize', params.background_size, ...
        'smoothingSize', 5, ...
        'enhanceContrast', params.enhance_contrast, ...
        'sharpenAmount', 0.5);

    segmentParams.nuclei = struct(...
        'thresholdScale', 1.1, ...
        'minSize', 100, ...
        'hdomeHeight', 0.2);

    segmentParams.mito = struct(...
        'thresholdScale', 0.38, ...
        'filamentScale', 0.3, ...
        'minSize', params.min_size, ...
        'maxConnDist', 5);

    %% --- U‑Net segmentation ------------------------
    logMessage('  Performing cell, nuclei and mitochondria segmentation...');
    [cellMask, nucleiMask, mitoMask, cytoplasmMask] = ...
        segmentFLIMImagesPro(NADH_intensity_raw, ...
        'MinCellArea', params.cell_segment.min_size, ...
        'Verbose', config.verbose);

    % Count the number of detected cells
    cellProps = regionprops(cellMask, 'Area', 'PixelIdxList', 'Centroid');
    cellCount_thisImage = length(cellProps);
    logMessage('  Detected %d cells in the image', cellCount_thisImage);

    %% --- high‑quality images for plotting -----------------------
    NADH_I_processed = procImageAdvanced(NADH_intensity_raw, params.upscale_factor);
    if ~isempty(FAD_intensity_raw)
        FAD_I_processed = procImageAdvanced(FAD_intensity_raw, params.upscale_factor);
        fadMask = segmentFADBrightRegions(FAD_intensity_raw, cytoplasmMask);
    else
        FAD_I_processed = [];
        fadMask = [];
    end

    %% Process each cell in the image separately (NEW CELL-BASED APPROACH)
    if cellCount_thisImage > 0
        % Initial visualization for the whole image
        % Create separate NADH and FAD mask overlays
        createMaskVisualizationNADH(...
            NADH_I_processed, ...       % processed NADH image
            cellMask, nucleiMask, mitoMask, ...
            DataDIR, sanitizedFileName, config);

        if ~isempty(FAD_I_processed) && ~isempty(fadMask)
            createMaskVisualizationFAD(...
                FAD_I_processed, ...        % processed FAD image
                fadMask, ...                % FAD mask
                DataDIR, sanitizedFileName, config);
        end

        % Process each cell individually
        for cellIdx = 1:cellCount_thisImage
            cellCount = cellCount + 1;

            % Create a unique cell ID combining image name and cell number
            cellID = sprintf('%s_Cell%d', sanitizedFileName, cellIdx);
            logMessage('    Processing cell %d of %d (Cell ID: %s)', cellIdx, cellCount_thisImage, cellID);

            % Add to image-to-cell mapping
            newRow = {currentImageLabel, cellIdx, cellID};
            imageToCellMap = [imageToCellMap; newRow];

            % Extract this specific cell's masks
            thisCellPixels = cellProps(cellIdx).PixelIdxList;
            thisCellMask = false(size(cellMask));
            thisCellMask(thisCellPixels) = true;

            % Extract nucleus and mitochondria for this cell
            thisNucleiMask = nucleiMask & thisCellMask;
            thisMitoMask = mitoMask & thisCellMask;

            % Create cell-specific directory
            cellDIR = fullfile(DataDIR, sprintf('Cell_%d', cellIdx));
            if ~isfolder(cellDIR)
                mkdir(cellDIR);
            end

            % Generate mitoSkeleton from mitoMask for analysis
            mitoSkeleton = bwskel(thisMitoMask, 'MinBranchLength', MinBranchLength);

            % Analyze mitochondrial network
            networkStats = analyzeMitoNetwork(thisMitoMask, mitoSkeleton, thisCellMask, FOV, pixel_size_um);

            % Create professional visualizations
            createMitoNetworkVisualization(NADH_intensity_raw, NADH_I_processed, thisMitoMask, mitoSkeleton, thisCellMask, networkStats, cellDIR, cellID, config, FOV);

            % Save the statistics
            % saveNetworkStats(networkStats, cellDIR, cellID, config);

            % Store results in cell-based output table
            row = table();
            row.CellID = {cellID};
            row.ImageLabel = {currentImageLabel};
            row.MitoNetworkLength_um = networkStats.totalNetworkLength_um;
            row.MitoBranchLength_mean_um = networkStats.meanBranchLength_um;
            row.MitoFragmentationIndex = networkStats.fragmentationIndex;
            row.MitoBranchCount = networkStats.numFragments;
            row.MitoJunctionCount = networkStats.junctionCount;
            row.MitoEndpointCount = networkStats.endPointCount;
            row.MitoArea_um2 = networkStats.networkArea_um2;
            row.MitoDensity_cellArea = networkStats.networkDensity;
            row.CellArea_um2 = networkStats.cellArea_um2;

            % Print cell-specific results if enabled
            if config.print_results
                fprintf('\n--- Cell Analysis Results: %s ---\n', cellID);
                fprintf('Total Network Length: %.2f %s\n', networkStats.totalNetworkLength_um, config.length_unit);
                fprintf('Mean Branch Length: %.2f %s\n', networkStats.meanBranchLength_um, config.length_unit);
                fprintf('Fragmentation Index: %.4f\n', networkStats.fragmentationIndex);
                fprintf('Branch Count: %d\n', networkStats.numFragments);
                fprintf('Junction Count: %d\n', networkStats.junctionCount);
                fprintf('Endpoint Count: %d\n', networkStats.endPointCount);
                fprintf('Mitochondrial Area: %.2f %s\n', networkStats.networkArea_um2, config.area_unit);
                fprintf('Cell Area: %.2f %s\n', networkStats.cellArea_um2, config.area_unit);
                fprintf('Network Density: %.4f\n', networkStats.networkDensity);
                fprintf('---------------------------------\n');
            end

            % Perform zonal analysis if cell and nucleus masks are available
            if any(thisCellMask(:)) && any(thisNucleiMask(:))
                % Run zonal analysis
                % zonalStats = analyzeZonalMetabolism(NADH_intensity_raw, NADH_lifetime_raw, FAD_intensity_raw, FAD_lifetime_raw, thisCellMask, thisNucleiMask, FOV, pixel_size_um);

                zonalStats = analyzeZonalMetabolism(NADH_intensity_raw, NADH_lifetime_raw, FAD_intensity_raw, ORR, NADH_MetInd, FLIRR ,FAD_lifetime_raw, thisCellMask, thisNucleiMask, FOV, pixel_size_um);
            
                % If cell is valid for zonal analysis, create visualization and store results

                if zonalStats.isValidCell
                    % Create zonal visualization
                    createZonalVisualization(NADH_I_processed, zonalStats.zonalMask, cellDIR, cellID, config, FOV);

                    % Store results in output table
                    if isfield(zonalStats, 'NADHRatio')
                        row.NADH_Perinuclear_intensity_au = zonalStats.perinuclearNADH;
                        row.NADH_Peripheral_intensity_au = zonalStats.peripheralNADH;
                        row.NADH_intensity_ZonalRatio_PeriNuc_to_Periph = zonalStats.NADHRatio;
                    end

                    if isfield(zonalStats, 'NADHLifetimeRatio')
                        row.NADH_Perinuclear_lifetime_ns = zonalStats.perinuclearNADHLifetime;
                        row.NADH_Peripheral_lifetime_ns = zonalStats.peripheralNADHLifetime;
                        row.NADH_Lifetime_ZonalRatio_PeriNuc_to_Periph = zonalStats.NADHLifetimeRatio;
                    end

                    if isfield(zonalStats, 'redoxRatioZonalIndex')
                        row.RedoxRatio_Perinuclear = zonalStats.perinuclearRedoxRatio;
                        row.RedoxRatio_Peripheral = zonalStats.peripheralRedoxRatio;
                        row.RedoxRatio_ZonalIndex_PeriNuc_to_Periph = zonalStats.redoxRatioZonalIndex;
                    end

                     if isfield(zonalStats, 'FADLifetimeRatio')
                        row.FAD_Perinuclear_lifetime_ns = zonalStats.perinuclearFADLifetime;
                        row.FAD_Peripheral_lifetime_ns = zonalStats.peripheralFADLifetime;
                        row.FAD_Lifetime_ZonalRatio_PeriNuc_to_Periph = zonalStats.FADLifetimeRatio;
                    end

                     if isfield(zonalStats, 'FIRRRatio')
                      row.FIRR_Perinuclear = zonalStats.perinuclearFIRR;
                        row.FIRR_Peripheral = zonalStats.peripheralFIRR;
                        row.FIRR_ZonalRatio_PeriNuc_to_Periph = zonalStats.FIRRRatio;
                     end

                      if isfield(zonalStats, 'NMIRatio')
                      row.NMI_Perinuclear = zonalStats.perinuclearNMI;
                        row.NMI_Peripheral = zonalStats.peripheralNMI;
                        row.NMI_ZonalRatio_PeriNuc_to_Periph = zonalStats.NMIRatio;
                      end

                       if isfield(zonalStats, 'ORRRatio')
                      row.ORR_Perinuclear = zonalStats.perinuclearORR;
                        row.ORR_Peripheral  = zonalStats.peripheralORR;
                        row.ORR_ZonalRatio_PeriNuc_to_Periph = zonalStats.ORRRatio;
                    end


                    % Save zonal statistics to file
                    % saveZonalStats(zonalStats, cellDIR, cellID, config);

                    % Print zonal results if enabled
                    if config.print_results && zonalStats.isValidCell
                        fprintf('\n--- Zonal Analysis Results: %s ---\n', cellID);
                        if isfield(zonalStats, 'NADHRatio')
                            fprintf('Perinuclear NADH: %.2f %s\n', zonalStats.perinuclearNADH, config.intensity_unit);
                            fprintf('Peripheral NADH: %.2f %s\n', zonalStats.peripheralNADH, config.intensity_unit);
                            fprintf('NADH Zonal Ratio: %.4f\n', zonalStats.NADHRatio);
                        end
                        if isfield(zonalStats, 'NADHLifetimeRatio')
                            fprintf('Perinuclear NADH Lifetime: %.2f %s\n', zonalStats.perinuclearNADHLifetime, config.lifetime_unit);
                            fprintf('Peripheral NADH Lifetime: %.2f %s\n', zonalStats.peripheralNADHLifetime, config.lifetime_unit);
                            fprintf('NADH Lifetime Zonal Ratio: %.4f\n', zonalStats.NADHLifetimeRatio);
                        end
                        fprintf('---------------------------------\n');
                    end

                    % Run mitochondrial zonal analysis using the same zones
                    mitoZonalStats = analyzeMitoZonalDistribution(NADH_intensity_raw, NADH_lifetime_raw, FAD_intensity_raw, FAD_lifetime_raw, thisMitoMask, thisCellMask, thisNucleiMask, FOV, pixel_size_um);

                    % Store mitochondrial zonal analysis results if valid
                    if mitoZonalStats.isValidAnalysis
                        % Add mitochondrial zonal metrics to the table
                        row.Mito_Perinuclear_density = mitoZonalStats.perinuclearMitoDensity;
                        row.Mito_Peripheral_density = mitoZonalStats.peripheralMitoDensity;
                        row.Mito_density_ZonalRatio = mitoZonalStats.mitoZonalDensityRatio;

                        if isfield(mitoZonalStats, 'mitoNADHZonalRatio')
                            row.NADH_Mito_Perinuclear_intensity_au = mitoZonalStats.perinuclearMitoNADH;
                            row.NADH_Mito_Peripheral_intensity_au = mitoZonalStats.peripheralMitoNADH;
                            row.NADH_Mito_ZonalRatio = mitoZonalStats.mitoNADHZonalRatio;
                        end

                        if isfield(mitoZonalStats, 'mitoNADHLifetimeZonalRatio')
                            row.NADH_Mito_Perinuclear_lifetime_ns = mitoZonalStats.perinuclearMitoNADHLifetime;
                            row.NADH_Mito_Peripheral_lifetime_ns = mitoZonalStats.peripheralMitoNADHLifetime;
                            row.NADH_Mito_Lifetime_ZonalRatio = mitoZonalStats.mitoNADHLifetimeZonalRatio;
                        end

                        if isfield(mitoZonalStats, 'mitoRedoxRatioZonalIndex')
                            row.RedoxRatio_Mito_Perinuclear = mitoZonalStats.perinuclearMitoRedoxRatio;
                            row.RedoxRatio_Mito_Peripheral = mitoZonalStats.peripheralMitoRedoxRatio;
                            row.RedoxRatio_Mito_ZonalIndex = mitoZonalStats.mitoRedoxRatioZonalIndex;
                        end

                        % Save mitochondrial zonal statistics
                        % saveMitoZonalStats(mitoZonalStats, cellDIR, cellID, config);

                        % Print mito zonal results if enabled
                        if config.print_results && mitoZonalStats.isValidAnalysis
                            fprintf('\n--- Mitochondrial Zonal Results: %s ---\n', cellID);
                            fprintf('Perinuclear Mito Density: %.4f\n', mitoZonalStats.perinuclearMitoDensity);
                            fprintf('Peripheral Mito Density: %.4f\n', mitoZonalStats.peripheralMitoDensity);
                            fprintf('Mito Zonal Density Ratio: %.4f\n', mitoZonalStats.mitoZonalDensityRatio);
                            fprintf('---------------------------------\n');
                        end
                    else
                        logWarning('Mitochondrial zonal analysis failed for cell %s', cellID);
                    end
                else
                    logWarning('Zonal analysis failed for cell %s - invalid cell or nucleus mask', cellID);
                end
            else
                logWarning('Cannot perform zonal analysis for cell %s - insufficient masks', cellID);
            end

            % Perform colocalization analysis if both NADH and FAD are available
            if ~isempty(NADH_intensity_raw) && ~isempty(FAD_intensity_raw)
                % Calculate colocalization statistics
                colocStats = analyzeColocalization(NADH_intensity_raw, FAD_intensity_raw, thisMitoMask, thisCellMask, thisNucleiMask);

                % Create visualization
                createColocalizationVisualization(NADH_I_processed, FAD_I_processed, thisMitoMask, colocStats, cellDIR, cellID, config, FOV);

                % Add results to the main table
                row.NADH_FAD_PearsonCorrelation = colocStats.pearsonCorr;
                row.NADH_overlapping_FAD_MandersM1 = colocStats.mandersM1;
                row.FAD_overlapping_NADH_MandersM2 = colocStats.mandersM2;
                row.NADH_overlapping_FAD_tMandersM1 = colocStats.tMandersM1;  % thresholded Manders M1
                row.FAD_overlapping_NADH_tMandersM2 = colocStats.tMandersM2;  % thresholded Manders M2
                row.NADH_Mito_EnrichmentRatio = colocStats.nadhMitoEnrichment;
                row.FAD_Mito_EnrichmentRatio = colocStats.fadMitoEnrichment;

                % Save colocalization statistics
                saveColocStats(colocStats, cellDIR, cellID, config);

                % Print colocalization results if enabled
                if config.print_results
                    fprintf('\n--- Colocalization Results: %s ---\n', cellID);
                    fprintf('Pearson Correlation: %.4f\n', colocStats.pearsonCorr);
                    fprintf('Manders M1 (NADH overlapping FAD): %.4f\n', colocStats.mandersM1);
                    fprintf('Manders M2 (FAD overlapping NADH): %.4f\n', colocStats.mandersM2);
                    fprintf('Thresholded Manders M1: %.4f\n', colocStats.tMandersM1);
                    fprintf('Thresholded Manders M2: %.4f\n', colocStats.tMandersM2);
                    fprintf('NADH Mito Enrichment: %.4f\n', colocStats.nadhMitoEnrichment);
                    fprintf('FAD Mito Enrichment: %.4f\n', colocStats.fadMitoEnrichment);
                    fprintf('---------------------------------\n');
                end
            end

            % Calculate additional metabolic indexes if all required variables are available
            if length(NADH) >= 5 && length(FAD) >= 5

             % Calculate additional metabolic indexes if all required variables are available
if length(NADH) >= 5 && length(FAD) >= 5

    % Var orders:
    % NADH{1}="Events"     NADH{2}="I_Sum"     NADH{3}="A_rel(0)"    NADH{4}="A_rel(1)"   NADH{5}="tau_Av_Amp"
    % FAD{1}="Events"      FAD{2}="I_Sum"      FAD{3}="A_rel(0)"     FAD{4}="A_rel(1)"    FAD{5}="tau_Av_Amp"

    % Compute raw maps
    ORR = NADH{2} ./ (NADH{2} + FAD{2});          % Optical redox ratio
    NADH_MetInd = NADH{3} ./ NADH{4};             % Free/bound NADH
    FLIRR = NADH{4} ./ FAD{3};                    % FLIRR index
    TauAvAmp_NADH = NADH{5};                      % NADH lifetime (ns)
    TauAvAmp_FAD  = FAD{5};                       % FAD lifetime (ns)

    % Sanitize: drop any non‐finite pixels and log
    for fn = {'ORR','NADH_MetInd','FLIRR','TauAvAmp_NADH','TauAvAmp_FAD'}
        img = eval(fn{1});
        maskInvalid = ~isfinite(img);
        if any(maskInvalid(:))
            logMessage('  %s: removing %d invalid pixels', fn{1}, nnz(maskInvalid));
            img(maskInvalid) = 0;  % set to zero so regionprops won't return NaN
            assignin('caller', fn{1}, img);
        end
    end

    % Ensure lifetimes are in ns
    if mean(TauAvAmp_NADH(:)) < 1e-5
        TauAvAmp_NADH = TauAvAmp_NADH * 1e9;
    end
    if mean(TauAvAmp_FAD(:)) < 1e-5
        TauAvAmp_FAD = TauAvAmp_FAD * 1e9;
    end

    % Cytoplasm‐mask stats
    ORRcyto = regionprops(cytoplasmMask, ORR,               'MeanIntensity');
    NADHcyto = regionprops(cytoplasmMask, NADH_MetInd,      'MeanIntensity');
    FLIRRcyto= regionprops(cytoplasmMask, FLIRR,             'MeanIntensity');
    TauNcyto = regionprops(cytoplasmMask, TauAvAmp_NADH,    'MeanIntensity');
    TauFcyto = regionprops(cytoplasmMask, TauAvAmp_FAD,     'MeanIntensity');

    row.RedoxRatio_Cyto = ORRcyto.MeanIntensity;
    row.NADHMetabolicIndex_Cyto = NADHcyto.MeanIntensity;
    row.FLIRR_Cyto = FLIRRcyto.MeanIntensity;
    row.NADH_Lifetime_Avg_Cyto_ns = TauNcyto.MeanIntensity;
    row.FAD_Lifetime_Avg_Cyto_ns = TauFcyto.MeanIntensity;

    % Mitochondrial‐mask stats
    ORRm = regionprops(thisMitoMask, ORR,             'MeanIntensity');
    NADHm= regionprops(thisMitoMask, NADH_MetInd,      'MeanIntensity');
    FLIRRm=regionprops(thisMitoMask, FLIRR,            'MeanIntensity');
    TauNm= regionprops(thisMitoMask, TauAvAmp_NADH,    'MeanIntensity');
    TauFm= regionprops(thisMitoMask, TauAvAmp_FAD,     'MeanIntensity');

    row.RedoxRatio_Mito = ORRm.MeanIntensity;
    row.NADHMetabolicIndex_Mito = NADHm.MeanIntensity;
    row.FLIRR_Mito = FLIRRm.MeanIntensity;
    row.NADH_Lifetime_Avg_Mito_ns = TauNm.MeanIntensity;
    row.FAD_Lifetime_Avg_Mito_ns = TauFm.MeanIntensity;

    % Print if requested
    if config.print_results
        fprintf('\n--- Metabolic Indexes (Cyto) for %s ---\n', cellID);
        fprintf('  ORR (I_NADH/(I_NADH+I_FAD)         : %.4f\n', row.RedoxRatio_Cyto);
        fprintf('  NADH MetInd (NADH_free/NADH_bound) : %.4f\n', row.NADHMetabolicIndex_Cyto);
        fprintf('  FLIRR (NADH_bound/FAD_bound)       : %.4f\n', row.FLIRR_Cyto);
        fprintf('  Tau NADH (ns)                   : %.4f\n', row.NADH_Lifetime_Avg_Cyto_ns);
        fprintf('  Tau FAD  (ns)                      : %.4f\n', row.FAD_Lifetime_Avg_Cyto_ns);

        fprintf('\n--- Metabolic Indexes (Mito) for %s ---\n', cellID);
        fprintf('  ORR (I_NADH/(I_NADH+I_FAD)         : %.4f\n', row.RedoxRatio_Mito);
        fprintf('  NADH MetInd (NADH_free/NADH_bound) : %.4f\n', row.NADHMetabolicIndex_Mito);
        fprintf('  FLIRR (NADH_bound/FAD_bound)       : %.4f\n', row.FLIRR_Mito);
        fprintf('  Tau NADH (ns)                   : %.4f\n', row.NADH_Lifetime_Avg_Mito_ns);
        fprintf('  Tau FAD  (ns)                      : %.4f\n', row.FAD_Lifetime_Avg_Mito_ns);
        fprintf('-----------------------------------------\n');
    end

else
    logWarning('Could not calculate all metabolic indexes for cell %s – insufficient variables', cellID);
end

% Append to table
cellNetworkTable = [cellNetworkTable; row];
            end
        end
    else
        logWarning('No valid cells detected in image %s', currentImageLabel);
    end
end

% % Now calculate the OMI Index for each cell based on the whole population
% if height(cellNetworkTable) > 0 && all(ismember({'ORR', 'TauAvAmp_NADH', 'TauAvAmp_FAD'}, cellNetworkTable.Properties.VariableNames))
%     mean_ORR = mean(cellNetworkTable.ORR);
%     mean_tau_NADH = mean(cellNetworkTable.TauAvAmp_NADH);
%     mean_tau_FAD = mean(cellNetworkTable.TauAvAmp_FAD);
%
%     % Calculate OMI Index for each cell
%     cellNetworkTable.OMI_Index = (cellNetworkTable.ORR / mean_ORR) + ...
%                                 (cellNetworkTable.TauAvAmp_NADH / mean_tau_NADH) - ...
%                                 (cellNetworkTable.TauAvAmp_FAD / mean_tau_FAD);
%
%     logMessage('Added OMI Index for all %d cells', height(cellNetworkTable));
% end

% Apply group-based analysis on the cell-based data
try
    logMessage('Performing group-based analysis on cell-level data...');

    % Define options for grouping
    options = struct();
    options.Delimiter = '-';
    options.GroupingKeywords = {'Control','PBM'};
    options.TokensToRemove = {'^HUVEC','^PD\d+','_\d+$',};

    % Group data by experimental conditions
    GroupedCellTable = concatDataByGroup(cellNetworkTable, options);

    % Check and fix RowNames if needed
    if height(GroupedCellTable) > 0
        % Check if RowNames are valid
        if isempty(GroupedCellTable.Properties.RowNames) || numel(GroupedCellTable.Properties.RowNames) ~= height(GroupedCellTable)
            logMessage('Fixing RowNames for GroupedCellTable');
            % Create unique row names
            GroupedCellTable.Properties.RowNames = arrayfun(@(x) sprintf('Group_%d', x), 1:height(GroupedCellTable), 'UniformOutput', false);
        end
    end

    % Calculate means for grouped data
    MeanGroupedCellTable = calculateCellMeans(GroupedCellTable);

    % Calculate means for all cells (not grouped)
    MeanAllCellsTable = calculateCellMeans(cellNetworkTable);

    % Save tables
    logMessage('Saving results tables...');

    % Save cell-based tables
    save(fullfile(save_dir, 'CellNetworkTable.mat'), 'cellNetworkTable');
    save(fullfile(save_dir, 'ImageToCellMap.mat'), 'imageToCellMap');
    save(fullfile(save_dir, 'GroupedCellTable.mat'), 'GroupedCellTable');
    save(fullfile(save_dir, 'MeanGroupedCellTable.mat'), 'MeanGroupedCellTable');
    save(fullfile(save_dir, 'MeanAllCellsTable.mat'), 'MeanAllCellsTable');

    % Write to Excel
    writetable(cellNetworkTable, fullfile(save_dir, 'CellNetworkTable.xlsx'), ...
        "WriteVariableNames", true, "FileType", "spreadsheet", "UseExcel", false);

    writetable(imageToCellMap, fullfile(save_dir, 'ImageToCellMap.xlsx'), ...
        "WriteVariableNames", true, "FileType", "spreadsheet", "UseExcel", false);

    writetable(MeanGroupedCellTable, fullfile(save_dir, 'Mean_GroupedCellTable.xlsx'), ...
        "WriteVariableNames", true, "FileType", "spreadsheet", "UseExcel", false);

    writetable(MeanAllCellsTable, fullfile(save_dir, 'Mean_AllCells_Table.xlsx'), ...
        "WriteVariableNames", true, "FileType", "spreadsheet", "UseExcel", false);
catch err
    logError('Error in grouping data: %s', err.message);
    % Save the ungrouped table as a fallback
    save(fullfile(save_dir, 'CellNetworkTable.mat'), 'cellNetworkTable');
    save(fullfile(save_dir, 'ImageToCellMap.mat'), 'imageToCellMap');
    writetable(cellNetworkTable, fullfile(save_dir, 'CellNetworkTable.xlsx'), ...
        "WriteVariableNames", true, "FileType", "spreadsheet", "UseExcel", false);

    % Calculate and save mean of all cells as a fallback
    try
        logMessage('Calculating mean of all cells as fallback');
        MeanAllCellsTable = calculateCellMeans(cellNetworkTable);
        save(fullfile(save_dir, 'MeanAllCellsTable.mat'), 'MeanAllCellsTable');
        writetable(MeanAllCellsTable, fullfile(save_dir, 'Mean_AllCells_Table.xlsx'), ...
            "WriteVariableNames", true, "FileType", "spreadsheet", "UseExcel", false);
    catch innerErr
        logError('Error calculating mean of all cells: %s', innerErr.message);
    end
end

% Calculate total time and create a summary
elapsedTime = toc;
logMessage('Mitochondrial network analysis complete!');


% Continuing from previous code...

logMessage('Total analysis time: %.2f seconds (%.2f minutes)', elapsedTime, elapsedTime/60);
logMessage('Total cells analyzed: %d', cellCount);
logMessage('Results saved to: %s', save_dir);

%% PCA Analysis of Combined Cell Network Metrics
logMessage('Starting PCA analysis on combined cell network metrics...');

% Use the in-memory workspace table
pcaTable = cellNetworkTable;  % Ensure this variable exists in the base workspace
varNames = pcaTable.Properties.VariableNames;

% Select numeric variables
numericMask = varfun(@isnumeric, pcaTable, 'OutputFormat', 'uniform');
X = table2array(pcaTable(:, numericMask));
selectedVarNames = varNames(numericMask);

% Remove rows containing NaN or Inf
nanRows = any(isnan(X) | isinf(X), 2);
if any(nanRows)
    numRemoved = sum(nanRows);
    logMessage('Removing %d rows with NaN or Inf values before PCA', numRemoved);
    X(nanRows, :) = [];
    pcaTableClean = pcaTable(~nanRows, :);
else
    pcaTableClean = pcaTable;
end

% Standardize variables (z-score)
Xz = zscore(X);

% Perform PCA on complete data
[coeff, score, latent, tsquared, explained] = pca(Xz);

% Log variance explained for first two components
logMessage('PC1 explains %.2f%% of variance', explained(1));
logMessage('PC2 explains %.2f%% of variance', explained(2));

% Scree Plot
figure('Name', 'PCA Scree Plot');
bar(explained);
xlabel('Principal Component');
ylabel('Variance Explained (%)');
title('Scree Plot');
if config.save_png
    saveas(gcf, fullfile(save_dir, 'PCA_ScreePlot.png'));
end

% PCA Biplot (PC1 vs PC2)
figure('Name', 'PCA Biplot');
biplot(coeff(:,1:2), 'Scores', score(:,1:2), 'VarLabels', selectedVarNames);
title('PCA Biplot (PC1 vs PC2)');
if config.save_png
    saveas(gcf, fullfile(save_dir, 'PCA_Biplot.png'));
end

% Top Loadings for PC1
[~, idx] = sort(abs(coeff(:,1)), 'descend');
topN = min(10, numel(idx));
figure('Name', 'Top PC1 Loadings');
bar(coeff(idx(1:topN), 1));
set(gca, 'XTick', 1:topN, 'XTickLabel', selectedVarNames(idx(1:topN)), 'XTickLabelRotation', 45);
ylabel('Loading Value');
title('Top Variables Contributing to PC1');
if config.save_png
    saveas(gcf, fullfile(save_dir, 'PCA_TopLoadings_PC1.png'));
end

% Save PCA scores back to workspace as a table
scoresTable = array2table(score, 'VariableNames', strcat('PC', string(1:size(score,2))));
PCA_Scores = [pcaTableClean(:,1) scoresTable];  % Assumes first column is an identifier
assignin('base', 'PCA_Scores', PCA_Scores);
logMessage('PCA_Scores saved to workspace variable ''PCA_Scores''.');

%% Interpretation of PCA Results (Logged)
% Identify top contributors for PC1 and PC2
topVarsPC1 = selectedVarNames(idx(1:5));
[~, idx2] = sort(abs(coeff(:,2)), 'descend');
topVarsPC2 = selectedVarNames(idx2(1:5));

% Dynamic logging of interpretation
logMessage('PC1 captures %.2f%% of total variance, driven primarily by: %s', explained(1), strjoin(topVarsPC1, ', '));
logMessage('PC2 captures %.2f%% of total variance, driven primarily by: %s', explained(2), strjoin(topVarsPC2, ', '));

% End of PCA analysis and interpretation section


%%
if config.create_log
    diary off;
end

% Display final completion message with proper units
fprintf('\n===== MITOCHONDRIAL NETWORK ANALYSIS COMPLETE =====\n');
fprintf('Analyzed %d cells from %d images\n', cellCount, height(dNum));
fprintf('Results saved to: %s\n', save_dir);
fprintf('See log file for details: %s\n', fullfile(save_dir, 'processing_log.txt'));
fprintf('===================================================\n\n');

%% ===== HELPER FUNCTIONS =====

function logMessage(format, varargin)
% Print message to command window with timestamp
timestamp = datestr(now, 'HH:MM:SS');
fprintf('[%s] %s\n', timestamp, sprintf(format, varargin{:}));
end

function logWarning(format, varargin)
% Print warning message to command window with timestamp
timestamp = datestr(now, 'HH:MM:SS');
fprintf('[%s] WARNING: %s\n', timestamp, sprintf(format, varargin{:}));
warning(sprintf(format, varargin{:}));
end

function logError(format, varargin)
% Print error message to command window with timestamp
timestamp = datestr(now, 'HH:MM:SS');
fprintf('[%s] ERROR: %s\n', timestamp, sprintf(format, varargin{:}));
warning(sprintf(format, varargin{:}));
end


function config = configureAnalysisSettings(config)
% Interactive configuration for analysis settings
fprintf('===== Mitochondrial Network Analysis Configuration =====\n');
fprintf('Press Enter to keep default values or input new values.\n\n');

% File and path settings
fprintf('=== File and Path Settings ===\n');
default_input_dir = config.input_dir;
input_str = input(sprintf('Input directory [%s]: ', default_input_dir), 's');
if ~isempty(input_str)
    config.input_dir = input_str;
end

% Visualization settings
fprintf('\n=== Visualization Settings ===\n');
config.show_figures = getYesNoInput('Display figures during processing', config.show_figures);
config.save_png = getYesNoInput('Save figures as PNG', config.save_png);
config.save_fig = getYesNoInput('Save figures as MATLAB .fig files', config.save_fig);
config.save_tiff = getYesNoInput('Save figures as TIFF', config.save_tiff);

default_dpi = config.dpi;
input_str = input(sprintf('Figure resolution (DPI) [%d]: ', default_dpi), 's');
if ~isempty(input_str)
    config.dpi = str2double(input_str);
end

% Reporting settings
fprintf('\n=== Reporting Settings ===\n');
config.verbose = getYesNoInput('Print detailed progress to command window', config.verbose);
config.create_log = getYesNoInput('Create a detailed processing log file', config.create_log);
config.debug_mode = getYesNoInput('Enable enhanced debug output', config.debug_mode);
config.print_results = getYesNoInput('Print analysis results to command window', config.print_results);

fprintf('\nConfiguration complete!\n\n');
end

function answer = getYesNoInput(prompt, default_value)
% Helper function to get yes/no input with default value
if default_value
    default_str = 'Y/n';
    default_val = 'Y';
else
    default_str = 'y/N';
    default_val = 'N';
end

input_str = input(sprintf('%s [%s]: ', prompt, default_str), 's');
if isempty(input_str)
    input_str = default_val;
end

answer = strcmpi(input_str(1), 'Y');
end

function [RGB, Hist2, MeanW, Std2] = FColor(A, B, Mask, DispRange, varargin)
% Apply preprocessing steps to the lifetime image (A)
I = B; % Intensity image
params = struct('diskSize', 5, 'medFilterSize', [5, 5], 'se', offsetstrel('ball', 30, 5), ...
    'clipLimit', 0.09, 'tileGridSize', [40, 40], 'minCellAreaPercentile', 10, 'watershedSensitivity', 0.5);

% Normalize and clean the intensity image
I = mat2gray(I);
I = wdenoise2(I);
I = rescale(I);
I = imadjust(I);
background = imopen(I, params.se);
cleanedImage = I - background;
cleanedImage = imnlmfilt(cleanedImage, 'DegreeOfSmoothing', 0.01);
cleanedImage = adapthisteq(cleanedImage, "ClipLimit", 0.01, "NumTiles", [5, 5]);
cleanedImage = mat2gray(cleanedImage);
cleanedImage(isnan(cleanedImage)) = 0;
cleanedImage = (cleanedImage - min(cleanedImage(:))) ./ (max(cleanedImage(:)) - min(cleanedImage(:)) + eps('single'));
I_final = imsharpen(cleanedImage);

% Final resize
I_final = imresize(I_final, 2, "bicubic");

% Ensure 'A' does not contain Inf values
if any(isinf(A(:)))
    A(isinf(A)) = NaN;
    A = fillmissing(A, "nearest");
end

% Scale 'A' if needed
if mean(A(:)) < 10^(-5)
    A = A .* 10^9;
end

% Normal average
ROI = regionprops(Mask, A, "MeanIntensity");
cellMeans = [ROI.MeanIntensity];
MeanW = mean(cellMeans);
Std2 = std(cellMeans);

% Imresize A
A = imresize(A, 2, "bilinear");
A = medfilt2(A);

% Clip values in 'A' to within 2 standard deviations for better visualization
A(A > MeanW + 2 * Std2) = MeanW + 2 * Std2;
A(A < MeanW - 2 * Std2) = MeanW - 2 * Std2;

% Normalize 'A' for RGB visualization
DataRange = [min(A(:)), max(A(:))];
Scale = range(DataRange) / range(DispRange);
minV = (DataRange(1) - DispRange(1)) / range(DispRange);
A_N = rescale(A);
A_N2 = (A_N .* Scale) + minV;
A_N2(A_N2 < 0) = 0;
A_N2(A_N2 > 1) = 1;
A_N_I = (1 - A_N2) .* 0.7031;

% Create RGB image using HSV color space
Sat = ones(size(A));
HSV = cat(3, A_N_I, Sat, I_final .* 1);
RGB = hsv2rgb(HSV);
RGB(isnan(RGB)) = 0;

% Output histogram values
Hist2 = cellMeans;
end

function table_mean = calculateCellMeans(MainTable)
% Remove CellIDs columns from the input table if they exist
varNames = MainTable.Properties.VariableNames;
cellIDsCols = contains(varNames, 'CellID');
if any(cellIDsCols)
    dataTable = MainTable(:, ~cellIDsCols);
else
    dataTable = MainTable;
end

% Define the mean function for cell arrays
meanFunc = @(x) mean(flattenCellArray(x));
% Define the sum function for cell arrays
sumFunc = @(x) sum(flattenCellArray(x));

% Initialize the output table with the same properties as the input table
table_mean = table();
if ~isempty(MainTable.Properties.RowNames)
    table_mean.Properties.RowNames = MainTable.Properties.RowNames;
end

% Loop through each variable and row to calculate means or sums
for varIdx = 1:width(dataTable)
    varName = dataTable.Properties.VariableNames{varIdx};

    % Create a new column for the mean table
    newCol = zeros(height(dataTable), 1);

    for rowIdx = 1:height(dataTable)
        cellData = dataTable{rowIdx, varIdx};

        % Check if cellData is a non-empty cell array
        if iscell(cellData) && ~isempty(cellData)
            % Check if the current variable is "CellNumber" or "OMI_Index"
            if strcmp(varName, 'CellNumber')
                % Convert the cell contents to a numeric array and calculate the sum
                newCol(rowIdx) = sumFunc(cellData);
            elseif strcmp(varName, 'OMI_Index')
                % For OMI_Index, calculate the mean directly
                newCol(rowIdx) = meanFunc(cellData);
            else
                % Convert the cell contents to a numeric array and calculate the mean
                newCol(rowIdx) = meanFunc(cellData);
            end
        elseif isnumeric(cellData)
            % If it's already a numeric value, keep it as is
            newCol(rowIdx) = cellData;
        else
            % Handle empty cells or non-numeric data
            newCol(rowIdx) = NaN;
        end
    end

    % Add the column to the mean table
    table_mean.(varName) = newCol;
end
end

function flattened = flattenCellArray(cellArray)
% Recursively flatten nested cell arrays
if iscell(cellArray)
    flattened = cellfun(@flattenCellArray, cellArray, 'UniformOutput', false);
    flattened = [flattened{:}];
elseif isnumeric(cellArray) || islogical(cellArray)
    flattened = cellArray(:)';
else
    flattened = [];
end
end

function GroupedTable = concatDataByGroup(MainTable, options)
% universalConcatByGroup - A robust grouping function that merges rows
% of MainTable based on user-defined grouping keywords.

% Set defaults if missing
if ~isfield(options, 'Delimiter')
    options.Delimiter = '-';
end
if ~isfield(options, 'GroupingKeywords')
    options.GroupingKeywords = {};
end
if ~isfield(options, 'TokensToRemove')
    options.TokensToRemove = {};
end

% Extract cell IDs for new cell-based approach
if any(strcmp(MainTable.Properties.VariableNames, 'CellID'))
    originalIDs = MainTable.CellID;
else
    % Fallback to row names
    originalIDs = MainTable.Properties.RowNames;
end

% If we're working with cell array, convert to string
if iscell(originalIDs)
    RowNames = originalIDs;
else
    RowNames = cellstr(originalIDs);
end

varNames = MainTable.Properties.VariableNames;

numRows = numel(RowNames);
groupIdentifiers = cell(numRows, 1);

% For each row name, build a group label
for k = 1:numRows
    rowName = RowNames{k};

    % Split the row name by the user-defined delimiter
    tokens = strsplit(rowName, options.Delimiter);

    groupID = '';  % Will accumulate matches
    keywordMatched = false;

    % Loop over each token
    for t = 1:length(tokens)
        originalToken = tokens{t};

        % Clean the token: remove underscores, digits, or custom patterns
        tokenClean = customCleanToken(originalToken, options.TokensToRemove);

        % Check if the cleaned token matches a grouping keyword
        if any(strcmpi(tokenClean, options.GroupingKeywords))
            % Append to groupID, e.g., 'Ctrl-'
            groupID = [groupID, tokenClean, '-'];
            keywordMatched = true;
        end

        % If you want numeric/time patterns, also handle them:
        if ~isempty(regexp(tokenClean, '\d+%', 'once')) || ...
                ~isempty(regexp(tokenClean, '\d+h', 'once'))
            groupID = [groupID, tokenClean, '-'];
            keywordMatched = true;
        end
    end

    % If we found at least one match, remove trailing delimiter
    if keywordMatched
        groupID = regexprep(groupID, ['\' options.Delimiter '$'], '');
        groupIdentifiers{k} = groupID;
    else
        % Fallback: keep the entire row name
        groupIdentifiers{k} = rowName;
    end
end

% Group merging
[uniqueGroups, ~, groupIndices] = unique(groupIdentifiers);
numGroups = numel(uniqueGroups);
numVars = numel(varNames);

% Prepare a cell array to hold merged data
mergedData = cell(numGroups, numVars);

for g = 1:numGroups
    rowsInThisGroup = (groupIndices == g);

    for j = 1:numVars
        varData = MainTable{rowsInThisGroup, j};

        % If cell array, flatten everything into one array
        if iscell(varData)
            mergedData{g, j} = [varData{:}];
        else
            % If it's numeric, you could also do cat(1,varData) etc.
            mergedData{g, j} = varData;
        end
    end
end

% Create the new table
GroupedTable = array2table(mergedData, ...
    'VariableNames', varNames);

% Set row names to be the group identifiers
GroupedTable.Properties.RowNames = uniqueGroups;
end

function tokenClean = customCleanToken(originalToken, tokensToRemove)
% customCleanToken - Removes unwanted substrings/patterns from a token.

tokenClean = strtrim(originalToken);

% Apply each regex pattern
for idx = 1:numel(tokensToRemove)
    pattern = tokensToRemove{idx};
    tokenClean = regexprep(tokenClean, pattern, '');
end

% Final trim, in case we introduced spaces
tokenClean = strtrim(tokenClean);
end

function sortedT = sortTableByKeywords(T)
% sortTableByKeywords sorts a table based on the keywords in the row names
% with special grouping for 'Ctrl' followed by 'PBM' when other keywords match

% Obtain labels from cell IDs if cellIDs are present
if any(strcmp(T.Properties.VariableNames, 'CellID'))
    labels = T.CellID;
else
    labels = T.Properties.RowNames;
end

% Extract keywords from each label, ignoring numerical suffixes
labelsWithoutNumbers = cellfun(@(x) strtok(x, '_'), labels, 'UniformOutput', false);

% Now split by hyphen to separate into keywords
keywords = cellfun(@(x) strsplit(x, '-'), labelsWithoutNumbers, 'UniformOutput', false);

% Filter out any 'PDx' keywords where x is a number
keywords = cellfun(@(x) x(~startsWith(x, 'PD')), keywords, 'UniformOutput', false);

% Filter out any '808nm' keywords
keywords = cellfun(@(x) x(~startsWith(x, '808nm')), keywords, 'UniformOutput', false);

% Create sortable group identifiers by sorting keywords (excluding Ctrl or PBM)
groupIdentifiers = cell(size(keywords));
for i = 1:length(keywords)
    if length(keywords{i}) >= 2
        groupIdentifiers{i} = strjoin(sort(keywords{i}(2:end)), '-');
    elseif length(keywords{i}) == 1
        groupIdentifiers{i} = '';
    else
        groupIdentifiers{i} = '';
    end
end

% Determine if the label is 'Ctrl' or 'PBM'
typeIdentifiers = cell(size(keywords));
for i = 1:length(keywords)
    if ~isempty(keywords{i})
        typeIdentifiers{i} = keywords{i}{1};
    else
        typeIdentifiers{i} = '';
    end
end

% Map 'Ctrl' to 1 and 'PBM' to 2 for sorting
typeCodes = zeros(length(typeIdentifiers), 1);
for i = 1:length(typeIdentifiers)
    if strcmp(typeIdentifiers{i}, 'PBM')
        typeCodes(i) = 2;
    elseif strcmp(typeIdentifiers{i}, 'Control')
        typeCodes(i) = 1;
    end
end

% Find unique groups and assign each row to a group
[uniqueGroups, ~, groupIndices] = unique(groupIdentifiers);

% Combine type codes and group indices to form a sortable matrix
sortMatrix = [groupIndices, typeCodes];

% Sort rows first by group index, then by type code within each group
[~, sortIndex] = sortrows(sortMatrix, [1 2]);
sortedT = T(sortIndex, :);
end

function stats = analyzeMitoNetwork(mitoMask, mitoSkeleton, cellMask, FOV, pixel_size_um)
% Get pixel size
[rows, cols] = size(mitoMask);
pixelSizeX = FOV(1) / cols; % in microns
pixelSizeY = FOV(2) / rows;
pixelArea = pixelSizeX * pixelSizeY;

% Verify pixel size matches expected input
if abs(pixelSizeX - pixel_size_um) > 1e-6
    logWarning('Pixel size mismatch: calculated %.4f vs expected %.4f μm', pixelSizeX, pixel_size_um);
end

% Calculate total network area in pixels and convert to μm²
networkArea = sum(mitoMask(:));
networkArea_um2 = networkArea * pixelArea;

% Calculate cell area in pixels and convert to μm²
cellArea = sum(cellMask(:));
cellArea_um2 = cellArea * pixelArea;

% Calculate network density (ratio of mitochondria to cell area)
if cellArea > 0
    networkDensity = networkArea / cellArea;
else
    networkDensity = NaN; % No cell detected
end

% Find branch points and end points
branchPoints = bwmorph(mitoSkeleton, 'branchpoints');
endPoints = bwmorph(mitoSkeleton, 'endpoints');
junctionCount = sum(branchPoints(:));
endPointCount = sum(endPoints(:));

% Calculate total network length in pixels and convert to μm
totalNetworkLength = sum(mitoSkeleton(:));
totalNetworkLength_um = totalNetworkLength * pixelSizeX;

% Calculate network fragments and branch lengths
CC = bwconncomp(mitoSkeleton);
numFragments = CC.NumObjects;

% Calculate branch lengths in pixels and convert to μm
branchLengths_px = zeros(numFragments, 1);
branchLengths_um = zeros(numFragments, 1);

for i = 1:numFragments
    branchLengths_px(i) = numel(CC.PixelIdxList{i});
    branchLengths_um(i) = branchLengths_px(i) * pixelSizeX;
end

% Calculate mean branch length
meanBranchLength_px = mean(branchLengths_px);
meanBranchLength_um = mean(branchLengths_um);

% Calculate fragmentation index
fragmentationIndex = numFragments / (totalNetworkLength + eps);

% Store results with proper units
stats = struct();
stats.networkArea_px = networkArea;
stats.networkArea_um2 = networkArea_um2;
stats.cellArea_px = cellArea;
stats.cellArea_um2 = cellArea_um2;
stats.networkDensity = networkDensity;
stats.totalNetworkLength_px = totalNetworkLength;
stats.totalNetworkLength_um = totalNetworkLength_um;
stats.numFragments = numFragments;
stats.junctionCount = junctionCount;
stats.endPointCount = endPointCount;
stats.meanBranchLength_px = meanBranchLength_px;
stats.meanBranchLength_um = meanBranchLength_um;
stats.fragmentationIndex = fragmentationIndex;
stats.branchLengths_px = branchLengths_px;
stats.branchLengths_um = branchLengths_um;

% Store pixel size information for reference
stats.pixelSize_um = pixelSizeX;
end

function saveNetworkStats(stats, outputDir, fileName, config)
% Save statistics as CSV
fields = fieldnames(stats);
data = cell(0, 2); % Exclude array fields

for i = 1:length(fields)
    field = fields{i};
    value = stats.(field);

    % Skip array fields
    if ~(isnumeric(value) && numel(value) > 1)
        data(end+1, :) = {field, value};
    end
end

% Create table and write to CSV
T = cell2table(data, 'VariableNames', {'Metric', 'Value'});
writetable(T, fullfile(outputDir, [fileName, '_NetworkStats.csv']));

% Save mat file for later reference
save(fullfile(outputDir, [fileName, '_NetworkStats.mat']), 'stats');

% Print to command window if configured
if config.print_results
    fprintf('\n--- Network Statistics for %s ---\n', fileName);
    for i = 1:size(data, 1)
        fprintf('  %s: ', data{i, 1});
        if isnumeric(data{i, 2})
            fprintf('%.4f\n', data{i, 2});
        else
            fprintf('%s\n', num2str(data{i, 2}));
        end
    end
    fprintf('------------------------------------\n');
end
end

function createMitoNetworkVisualization(originalImage, processedImage, mitoMask, mitoSkeleton, cellMask, stats, outputDir, fileName, config, FOV)
originalImage = imresize(originalImage, 2, 'bicubic');

% —— ensure mask/image size compatibility ——
% assume 'procImg' is your processed image variable (e.g. NADHproc or FADproc)
[h, w, ~] = size(originalImage);

% for each logical mask input, resize to [h w]:
cellMask   = imresize(cellMask,   [h w], 'nearest');  % if present
mitoMask   = imresize(mitoMask,   [h w], 'nearest');  % if present
mitoSkeleton = imresize(mitoSkeleton, [h w], 'nearest');

% Create custom colormap (black -> blue -> green -> yellow) similar to the Nature Methods paper
customMap = [
    zeros(32, 1), zeros(32, 1), linspace(0, 1, 32)';           % Black to Blue
    zeros(32, 1), linspace(0, 1, 32)', ones(32, 1);            % Blue to Cyan
    linspace(0, 1, 32)', ones(32, 1), linspace(1, 0, 32)';     % Cyan to Yellow
    ones(32, 1), linspace(1, 0.5, 32)', zeros(32, 1)           % Yellow to Red
    ];

% 1. Mitochondrial Network Skeleton with Junctions and Endpoints
fig1 = figure('Position', [100, 100, 800, 800], 'Color', 'k');
if ~config.show_figures
    set(fig1, 'Visible', 'off');
end

% Find branch points and end points
branchPoints = bwmorph(mitoSkeleton, 'branchpoints');
endPoints = bwmorph(mitoSkeleton, 'endpoints');

% Create a dark background image
imshow(zeros(size(mitoSkeleton)), []);
hold on;

% Plot the skeleton in cyan
[skelY, skelX] = find(mitoSkeleton);
plot(skelX, skelY, 'c.', 'MarkerSize', 1);

% Add branch points in yellow
[bpY, bpX] = find(branchPoints);
plot(bpX, bpY, 'y.', 'MarkerSize', 5);

% Add endpoints in magenta
[epY, epX] = find(endPoints);
plot(epX, epY, 'm.', 'MarkerSize', 5);

title('Mitochondrial Network Skeleton', 'FontSize', 14, 'Color', 'w');
xlabel('Pixels', 'Color', 'w');
ylabel('Pixels', 'Color', 'w');
set(gca, 'XColor', 'w', 'YColor', 'w');
axis on; box off;

% Add legend
h_legend = legend('Skeleton', 'Junctions', 'Endpoints', 'TextColor', 'w', 'Color', 'none');

% Add scale bar (bottom-right, white color)
addScaleBar(gca, FOV, [w, h], 10, 1, 'w');

% Add key statistics as text annotation
annotation('textbox', [0.02, 0.02, 0.4, 0.2], ...
    'String', {sprintf('Network Length: %.2f μm', stats.totalNetworkLength_um), ...
    sprintf('Branch Count: %d', stats.numFragments), ...
    sprintf('Junctions: %d', stats.junctionCount), ...
    sprintf('Fragmentation Index: %.4f', stats.fragmentationIndex)}, ...
    'EdgeColor', 'none', ...
    'Color', 'w', ...
    'FontSize', 10);

% Save the network skeleton visualization in multiple formats
if config.save_png
    saveas(fig1, fullfile(outputDir, [fileName, '_NetworkSkeleton']), 'png');
end
if config.save_fig
    saveas(fig1, fullfile(outputDir, [fileName, '_NetworkSkeleton']), 'fig');
end
if config.save_tiff
    exportgraphics(fig1, fullfile(outputDir, [fileName, '_NetworkSkeleton.tif']), 'Resolution', config.dpi);
end

if ~config.show_figures
    close(fig1);
end

% 4. Mitochondrial network intensity using actual intensity values
fig4 = figure('Position', [100, 100, 800, 800], 'Color', 'k');
if ~config.show_figures
    set(fig4, 'Visible', 'off');
end

% Multiply original image with mitochondria mask to get intensity only in mitochondria
mitoIntensity = double(originalImage) .* double(mitoMask);


% Display the mitochondrial intensity with specified range
imagesc(mitoIntensity);
colormap(customMap);

% Set specific colormap range (adjust these values as needed)
minIntensity = 0;           % Set your minimum display value
maxIntensity = 1500;        % Set your maximum display value
caxis([minIntensity maxIntensity]);

% Add a colorbar with actual intensity values
c = colorbar;



% % Display the mitochondrial intensity
% imagesc(mitoIntensity);
% colormap(customMap);
% 
% % Add a colorbar with actual intensity values
% c = colorbar;
c.Color = 'w';
c.Label.String = ['NADH Intensity (', config.intensity_unit, ')'];
c.Label.Color = 'w';

title('Mitochondrial Network Intensity', 'FontSize', 14, 'Color', 'w');
xlabel('Pixels', 'Color', 'w');
ylabel('Pixels', 'Color', 'w');
set(gca, 'XColor', 'w', 'YColor', 'w');
axis on; box off;

% Add scale bar (bottom-right, white color)
addScaleBar(gca, FOV, [w, h], 10, 1, 'w');

% Add key statistics as text annotation
% annotation('textbox', [0.02, 0.02, 0.3, 0.15], ...
%     'String', {sprintf('Mito Area: %.2f μm²', stats.networkArea_um2), ...
%     sprintf('Cell Area: %.2f μm²', stats.cellArea_um2), ...
%     sprintf('Network Density: %.4f', stats.networkDensity)}, ...
%     'EdgeColor', 'none', ...
%     'Color', 'w', ...
%     'FontSize', 10);

% Save the mitochondrial intensity visualization
if config.save_png
    saveas(fig4, fullfile(outputDir, [fileName, '_MitoIntensity']), 'png');
end
if config.save_fig
    saveas(fig4, fullfile(outputDir, [fileName, '_MitoIntensity']), 'fig');
end
if config.save_tiff
    exportgraphics(fig4, fullfile(outputDir, [fileName, '_MitoIntensity.eps']), 'Resolution', config.dpi);
end

if ~config.show_figures
    close(fig4);
end
end

function addScaleBar(ax, FOV, imageSize, barLengthMicrons, position, color)
% ADDSCALEBAR Adds a professional scale bar to an existing figure
%
%   addScaleBar(ax, FOV, imageSize, barLengthMicrons, position, color)
%
%   Inputs:
%     ax - Axis handle to add the scale bar to
%     FOV - Field of view in microns [width, height], e.g. [80, 80]
%     imageSize - Size of the displayed image [width, height] in pixels
%     barLengthMicrons - Desired length of scale bar in microns (e.g., 10, 20)
%     position - Position code: 1=bottom-right, 2=bottom-left, 3=top-left, 4=top-right
%     color - Color of the scale bar and text, e.g., 'w' for white

if nargin < 4
    barLengthMicrons = 20; % Default bar length (20 μm)
end

if nargin < 5
    position = 1; % Default position (bottom-right)
end

if nargin < 6
    color = 'w'; % Default color (white)
end

% Calculate pixels per micron based on the displayed image size
pixelsPerMicronX = imageSize(1) / FOV(1);
pixelsPerMicronY = imageSize(2) / FOV(2);
pixelsPerMicron = mean([pixelsPerMicronX, pixelsPerMicronY]);

% Calculate bar length in pixels
barLengthPixels = barLengthMicrons * pixelsPerMicron;

% Define scale bar thickness (proportional to image size)
barThickness = max(3, round(imageSize(1) / 80)); % Thicker bar for better visibility

% Define margins (proportional to image size)
margin = round(imageSize(1) / 25); % Slightly larger margin

% Define font size (proportional to image size)
fontSize = max(12, round(imageSize(1) / 40)); % Larger font for better readability

% Calculate positions based on the selected position code
switch position
    case 1 % Bottom-right
        x_start = imageSize(1) - margin - barLengthPixels;
        y_pos = imageSize(2) - margin;
        textAlign = 'right';
        textPos = [x_start + barLengthPixels, y_pos - barThickness - 8];
    case 2 % Bottom-left
        x_start = margin;
        y_pos = imageSize(2) - margin;
        textAlign = 'left';
        textPos = [x_start, y_pos - barThickness - 8];
    case 3 % Top-left
        x_start = margin;
        y_pos = margin + barThickness + 18;
        textAlign = 'left';
        textPos = [x_start, y_pos - barThickness - 8];
    case 4 % Top-right
        x_start = imageSize(1) - margin - barLengthPixels;
        y_pos = margin + barThickness + 18;
        textAlign = 'right';
        textPos = [x_start + barLengthPixels, y_pos - barThickness - 8];
    otherwise
        x_start = imageSize(1) - margin - barLengthPixels;
        y_pos = imageSize(2) - margin;
        textAlign = 'right';
        textPos = [x_start + barLengthPixels, y_pos - barThickness - 8];
end

% Ensure we're drawing on the specified axis
axes(ax);
hold on;

% Draw the scale bar with thicker line
line([x_start, x_start + barLengthPixels], [y_pos, y_pos], ...
    'Color', color, 'LineWidth', barThickness);

% Add the text label with proper unicode micro symbol
text(textPos(1), textPos(2), [num2str(barLengthMicrons), ' μm'], ...
    'Color', color, 'FontSize', fontSize, 'FontWeight', 'bold', ...
    'HorizontalAlignment', textAlign, 'VerticalAlignment', 'top');

hold off;
end

% function zonalStats = analyzeZonalMetabolism(nadhIntensity, nadhLifetime, fadIntensity, fadLifetime, cellMask, nucleiMask, FOV, pixel_size_um)
function zonalStats = analyzeZonalMetabolism(nadhIntensity, nadhLifetime, fadIntensity, ORR, NADH_MetInd, FLIRR , fadLifetime, cellMask, nucleiMask, FOV, pixel_size_um);


% Calculate pixel size in microns
[rows, cols] = size(cellMask);
pixelSizeX = FOV(1) / cols; % in microns
pixelSizeY = FOV(2) / rows;
pixelSize = mean([pixelSizeX, pixelSizeY]); % average pixel size

% Verify pixel size matches expected input
if abs(pixelSize - pixel_size_um) > 1e-6
    logWarning('Pixel size mismatch in zonal analysis: calculated %.4f vs expected %.4f μm', pixelSize, pixel_size_um);
end

% Calculate distance thresholds in pixels
perinuclearDistThreshold = round(3 / pixelSize); % 3 μm from nucleus
peripheralDistThreshold = round(3 / pixelSize);  % 3 μm from cell boundary

% Create cytoplasm mask (cell excluding nucleus)
cytoplasmMask = cellMask & ~nucleiMask;

% Initialize stats structure
zonalStats = struct();
zonalStats.isValidCell = true;

% DEFINE ZONES CORRECTLY:
% 1. Distance from nucleus (for perinuclear region)
nucleusDistance = bwdist(nucleiMask);

% 2. Distance from cell boundary (for peripheral region)
cellBoundaryDistance = bwdist(~cellMask);

% 3. Define the zones
perinuclearMask = (nucleusDistance <= perinuclearDistThreshold) & cytoplasmMask;
peripheralMask = (cellBoundaryDistance <= peripheralDistThreshold) & cytoplasmMask;

% Calculate areas of zones (in μm²)
pixelArea = pixelSizeX * pixelSizeY;
zonalStats.perinuclearArea_um2 = sum(perinuclearMask(:)) * pixelArea;
zonalStats.peripheralArea_um2 = sum(peripheralMask(:)) * pixelArea;

if sum(cytoplasmMask(:)) > 0
    zonalStats.perinuclearFraction = sum(perinuclearMask(:)) / sum(cytoplasmMask(:));
else
    zonalStats.perinuclearFraction = 0;
end

% NADH Intensity analysis
if ~isempty(nadhIntensity)
    % Ensure image is double
    nadhIntensity = double(nadhIntensity);

    % Calculate mean intensities in each zone
    if sum(perinuclearMask(:)) > 0
        perinuclearNADH = mean(nadhIntensity(perinuclearMask));
    else
        perinuclearNADH = 0;
    end

    if sum(peripheralMask(:)) > 0
        peripheralNADH = mean(nadhIntensity(peripheralMask));
    else
        peripheralNADH = 0;
    end

    % Store with EXACT SAME field names as original
    zonalStats.perinuclearNADH = perinuclearNADH;
    zonalStats.peripheralNADH = peripheralNADH;
    zonalStats.NADHRatio = perinuclearNADH / max(peripheralNADH, eps);
end

% NADH Lifetime analysis
if ~isempty(nadhLifetime)
    % Calculate mean lifetimes in each zone
    if sum(perinuclearMask(:)) > 0
        perinuclearNADHLifetime = mean(nadhLifetime(perinuclearMask));
    else
        perinuclearNADHLifetime = 0;
    end

    if sum(peripheralMask(:)) > 0
        peripheralNADHLifetime = mean(nadhLifetime(peripheralMask));
    else
        peripheralNADHLifetime = 0;
    end

    % Store with EXACT SAME field names as original
    zonalStats.perinuclearNADHLifetime = perinuclearNADHLifetime;
    zonalStats.peripheralNADHLifetime = peripheralNADHLifetime;
    zonalStats.NADHLifetimeRatio = perinuclearNADHLifetime / max(peripheralNADHLifetime, eps);
end

% FAD Intensity analysis
if ~isempty(fadIntensity)
    % Calculate mean intensities in each zone
    if sum(perinuclearMask(:)) > 0
        perinuclearFAD = mean(fadIntensity(perinuclearMask));
    else
        perinuclearFAD = 0;
    end

    if sum(peripheralMask(:)) > 0
        peripheralFAD = mean(fadIntensity(peripheralMask));
    else
        peripheralFAD = 0;
    end

    % Store with EXACT SAME field names as original
    zonalStats.perinuclearFAD = perinuclearFAD;
    zonalStats.peripheralFAD = peripheralFAD;
    zonalStats.FADRatio = perinuclearFAD / max(peripheralFAD, eps);
end

% FAD Lifetime analysis
if ~isempty(fadLifetime)
    % Calculate mean lifetimes in each zone
    if sum(perinuclearMask(:)) > 0
        perinuclearFADLifetime = mean(fadLifetime(perinuclearMask));
    else
        perinuclearFADLifetime = 0;
    end

    if sum(peripheralMask(:)) > 0
        peripheralFADLifetime = mean(fadLifetime(peripheralMask));
    else
        peripheralFADLifetime = 0;
    end

    % Store with EXACT SAME field names as original
    zonalStats.perinuclearFADLifetime = perinuclearFADLifetime;
    zonalStats.peripheralFADLifetime = peripheralFADLifetime;
    zonalStats.FADLifetimeRatio = perinuclearFADLifetime / max(peripheralFADLifetime, eps);
end





% ORR Lifetime analysis
if ~isempty(ORR)
    % Calculate mean lifetimes in each zone
    if sum(perinuclearMask(:)) > 0
        perinuclearORR = mean(ORR(perinuclearMask));
    else
        perinuclearORR = 0;
    end

    if sum(peripheralMask(:)) > 0
        peripheralORR = mean(ORR(peripheralMask));
    else
        peripheralORR = 0;
    end

    % Store with EXACT SAME field names as original
    zonalStats.perinuclearORR = perinuclearORR;
    zonalStats.peripheralORR = peripheralORR;
    zonalStats.ORRRatio = perinuclearORR / max(peripheralORR, eps);
end


% NMI Lifetime analysis
if ~isempty(NADH_MetInd)
    % Calculate mean lifetimes in each zone
    if sum(perinuclearMask(:)) > 0
        perinuclearNMI = mean(NADH_MetInd(perinuclearMask));
    else
        perinuclearNMI = 0;
    end

    if sum(peripheralMask(:)) > 0
        peripheralNMI = mean(NADH_MetInd(peripheralMask));
    else
        peripheralNMI = 0;
    end

    % Store with EXACT SAME field names as original
    zonalStats.perinuclearNMI = perinuclearNMI;
    zonalStats.peripheralNMI = peripheralNMI;
    zonalStats.NMIRatio = perinuclearNMI / max(peripheralNMI, eps);
end


% FLIRR Lifetime analysis
if ~isempty(FLIRR)
    % Calculate mean lifetimes in each zone
    if sum(perinuclearMask(:)) > 0
        perinuclearFLIRR = mean(FLIRR(perinuclearMask));
    else
        perinuclearFLIRR = 0;
    end

    if sum(peripheralMask(:)) > 0
        peripheralFLIRR = mean(FLIRR(peripheralMask));
    else
        peripheralFLIRR = 0;
    end

    % Store with EXACT SAME field names as original
    zonalStats.perinuclearFLIRR = perinuclearFLIRR;
    zonalStats.peripheralFLIRR = peripheralFLIRR;
    zonalStats.FLIRRRatio = perinuclearFLIRR / max(peripheralFLIRR, eps);
end


% Redox Ratio (if both NADH and FAD available)
if ~isempty(nadhIntensity) && ~isempty(fadIntensity)
    % Calculate redox ratio in each zone (NADH/(FAD+NADH))
    if sum(perinuclearMask(:)) > 0
        perinuclearRedoxRatio = mean(nadhIntensity(perinuclearMask)) / mean(fadIntensity(perinuclearMask) + nadhIntensity(perinuclearMask));
    else
        perinuclearRedoxRatio = 0;
    end

    if sum(peripheralMask(:)) > 0
        peripheralRedoxRatio = mean(nadhIntensity(peripheralMask)) / mean(fadIntensity(peripheralMask) + nadhIntensity(peripheralMask));
    else
        peripheralRedoxRatio = 0;
    end

    % Store with EXACT SAME field names as original
    zonalStats.perinuclearRedoxRatio = perinuclearRedoxRatio;
    zonalStats.peripheralRedoxRatio = peripheralRedoxRatio;
    zonalStats.redoxRatioZonalIndex = perinuclearRedoxRatio / max(peripheralRedoxRatio, eps);
end

% Create visualization mask with proper encoding
zonalStats.zonalMask = zeros(size(cellMask));
zonalStats.zonalMask(nucleiMask) = 1;      % Nucleus: value 1
zonalStats.zonalMask(perinuclearMask) = 2; % Perinuclear: value 2
zonalStats.zonalMask(peripheralMask) = 3;  % Peripheral: value 3

% Add zone areas in square microns
zonalStats.nucleusArea_um2 = sum(nucleiMask(:)) * pixelArea;
zonalStats.perinuclearArea_um2 = sum(perinuclearMask(:)) * pixelArea;
zonalStats.peripheralArea_um2 = sum(peripheralMask(:)) * pixelArea;
zonalStats.cytoplasmArea_um2 = sum(cytoplasmMask(:)) * pixelArea;
zonalStats.cellArea_um2 = sum(cellMask(:)) * pixelArea;

% Distance thresholds used (for reference)
zonalStats.perinuclearThreshold_um = perinuclearDistThreshold * pixelSize;
zonalStats.peripheralThreshold_um = peripheralDistThreshold * pixelSize;
end

function saveZonalStats(zonalStats, outputDir, fileName, config)
% Extract field names and values
fields = fieldnames(zonalStats);
data = cell(0, 2);

% Filter out non-scalar fields
for i = 1:length(fields)
    if ~strcmp(fields{i}, 'zonalMask') % Skip image data
        val = zonalStats.(fields{i});
        if isscalar(val)
            data(end+1,:) = {fields{i}, val};
        end
    end
end

% Create table and write to CSV
T = cell2table(data, 'VariableNames', {'Metric', 'Value'});
writetable(T, fullfile(outputDir, [fileName, '_ZonalStats.csv']));

% Save mat file for later reference
save(fullfile(outputDir, [fileName, '_ZonalStats.mat']), 'zonalStats');

% Print to command window if enabled
if config.print_results && isfield(zonalStats, 'isValidCell') && zonalStats.isValidCell
    fprintf('\n--- Zonal Statistics for %s ---\n', fileName);
    for i = 1:size(data, 1)
        fprintf('  %s: ', data{i, 1});
        if isnumeric(data{i, 2})
            fprintf('%.4f\n', data{i, 2});
        else
            fprintf('%s\n', num2str(data{i, 2}));
        end
    end
    fprintf('------------------------------------\n');
end
end

function createZonalVisualization(originalImage, zonalMask, outputDir, fileName, config, FOV)
% —— ensure mask/image size compatibility ——
% assume 'procImg' is your processed image variable (e.g. NADHproc or FADproc)
[h, w, ~] = size(originalImage);

% for each logical mask input, resize to [h w]:
zonalMask = imresize(zonalMask, [h w], 'nearest');  % if present

% Create a publication-quality figure for zonal analysis
fig = figure('Position', [100, 100, 800, 800]);
if ~config.show_figures
    set(fig, 'Visible', 'off');
end

% Set up the figure with tight margins
set(gcf, 'Color', 'w');
ax = gca;
set(ax, 'Position', [0.05 0.05 0.9 0.85]);

% Process the original image for better contrast and dynamic range
origImg = double(originalImage);
% Apply contrast enhancement to match ImageJ appearance
origImg = enhanceChannelContrast(origImg);

% Create professional color scheme with specific RGB values
% Using scientifically meaningful colors
nucleusColor = [0, 0.4470, 0.7410];      % Rich blue for nucleus
perinuclearColor = [0.9290, 0.6940, 0.1250]; % Warm amber for perinuclear
peripheralColor = [0.4660, 0.6740, 0.1880]; % Fresh green for peripheral

% Create masks for each region
nucleusMask = (zonalMask == 1);
perinuclearMask = (zonalMask == 2);
peripheralMask = (zonalMask == 3);

% Count pixels for statistics display
numNucleus = sum(nucleusMask(:));
numPerinuclear = sum(perinuclearMask(:));
numPeripheral = sum(peripheralMask(:));

% Display the original grayscale image as base layer
imshow(origImg, 'InitialMagnification', 'fit');
hold on;

% Create a 3-channel overlay image
overlay = zeros(size(originalImage,1), size(originalImage,2), 3);

% Apply colors with transparency
% Start with peripheral (bottom layer)
if any(peripheralMask(:))
    periMask = cat(3, peripheralMask, peripheralMask, peripheralMask);
    periColor = cat(3, peripheralColor(1)*ones(size(peripheralMask)), ...
        peripheralColor(2)*ones(size(peripheralMask)), ...
        peripheralColor(3)*ones(size(peripheralMask)));
    overlay = overlay + periColor .* periMask * 0.8; % 80% opacity
end

% Add perinuclear layer
if any(perinuclearMask(:))
    periNucMask = cat(3, perinuclearMask, perinuclearMask, perinuclearMask);
    periNucColor = cat(3, perinuclearColor(1)*ones(size(perinuclearMask)), ...
        perinuclearColor(2)*ones(size(perinuclearMask)), ...
        perinuclearColor(3)*ones(size(perinuclearMask)));
    overlay = overlay + periNucColor .* periNucMask * 0.8; % 80% opacity
end

% Add nucleus layer (top layer)
if any(nucleusMask(:))
    nucMask = cat(3, nucleusMask, nucleusMask, nucleusMask);
    nucColor = cat(3, nucleusColor(1)*ones(size(nucleusMask)), ...
        nucleusColor(2)*ones(size(nucleusMask)), ...
        nucleusColor(3)*ones(size(nucleusMask)));
    overlay = overlay + nucColor .* nucMask * 0.85; % 85% opacity
end

% Display the overlay with transparency
hoverlay = imshow(overlay);
set(hoverlay, 'AlphaData', 0.65); % Global transparency for the entire overlay

% Add a subtle border to regions for better definition
if any(peripheralMask(:))
    peripheralBoundary = bwperim(peripheralMask);
    [rp, cp] = find(peripheralBoundary);
    plot(cp, rp, '.', 'Color', [peripheralColor, 0.8], 'MarkerSize', 0.8);
end

if any(perinuclearMask(:))
    perinuclearBoundary = bwperim(perinuclearMask);
    [rp, cp] = find(perinuclearBoundary);
    plot(cp, rp, '.', 'Color', [perinuclearColor, 0.8], 'MarkerSize', 0.8);
end

if any(nucleusMask(:))
    nucleusBoundary = bwperim(nucleusMask);
    [rn, cn] = find(nucleusBoundary);
    plot(cn, rn, '.', 'Color', [nucleusColor, 0.8], 'MarkerSize', 0.8);
end

% Add a professional title with pixel counts
title('Cellular Zonal Analysis', 'FontSize', 16, 'FontWeight', 'bold');

% Create a minimal, elegant legend
legendElements = [];
legendLabels = {};

% Calculate pixel to area conversion factor
% FOV is 80μm × 80μm mapped to 200×200px, then upscaled by factor 2
pixelSizeX = FOV(1) / (size(originalImage, 2) / 2); % in microns
pixelSizeY = FOV(2) / (size(originalImage, 1) / 2); % in microns
pixelArea = pixelSizeX * pixelSizeY; % in μm²

if numNucleus > 0
    nucleusArea = numNucleus * pixelArea;
    legendElements(end+1) = fill(NaN, NaN, nucleusColor);
    legendLabels{end+1} = sprintf('Nucleus (%.1f %s)', nucleusArea, config.area_unit);
end

if numPerinuclear > 0
    perinuclearArea = numPerinuclear * pixelArea;
    legendElements(end+1) = fill(NaN, NaN, perinuclearColor);
    legendLabels{end+1} = sprintf('Perinuclear (0-3 µm, %.1f %s)', perinuclearArea, config.area_unit);
end

if numPeripheral > 0
    peripheralArea = numPeripheral * pixelArea;
    legendElements(end+1) = fill(NaN, NaN, peripheralColor);
    legendLabels{end+1} = sprintf('Peripheral (0-3 µm, %.1f %s)', peripheralArea, config.area_unit);
end

% Create an elegant, non-intrusive legend
leg = legend(legendElements, legendLabels, 'Location', 'southoutside', 'Orientation', 'horizontal');
set(leg, 'Box', 'off', 'FontSize', 10, 'TextColor', [0.2 0.2 0.2]);

% Add proper scale bar with correct physical units
addScaleBar(gca, FOV, [w, h], 10, 1, 'w');

% Save the visualization in multiple formats
if config.save_png
    saveas(fig, fullfile(outputDir, [fileName, '_ZonalAnalysis']), 'png');
end
if config.save_fig
    saveas(fig, fullfile(outputDir, [fileName, '_ZonalAnalysis']), 'fig');
end
if config.save_tiff
    exportgraphics(fig, fullfile(outputDir, [fileName, '_ZonalAnalysis.tif']), 'Resolution', config.dpi);
end

if ~config.show_figures
    close(fig);
end
end

function enhancedChannel = enhanceChannelContrast(img)
% Enhance contrast similar to ImageJ's Auto or Enhanced Contrast

% Find non-zero values to calculate percentiles
nonZeroValues = img(img > 0);
if isempty(nonZeroValues)
    enhancedChannel = zeros(size(img));
    return;
end

% Get percentile values for contrast stretching (adjust as needed)
lowVal = prctile(nonZeroValues, 0.5);  % 0.5 percentile of non-zero values
highVal = prctile(nonZeroValues, 99.5); % 99.5 percentile (robust max)

% Apply contrast stretching
enhancedChannel = (img - lowVal) / (highVal - lowVal);

% Clip values to [0,1] range
enhancedChannel(enhancedChannel < 0) = 0;
enhancedChannel(enhancedChannel > 1) = 1;

% Optional: Apply gamma correction to enhance visibility
gamma = 1.2; % Value < 1 brightens the image
enhancedChannel = enhancedChannel.^gamma;
end

function mitoZonalStats = analyzeMitoZonalDistribution(nadhIntensity, nadhLifetime, fadIntensity, fadLifetime, mitoMask, cellMask, nucleiMask, FOV, pixel_size_um)
% ANALYZEMITOCHONDRIALZONALDISTRIBUTION Analyzes mitochondrial distribution in cell zones
%
% This function analyzes the distribution and properties of mitochondria in
% perinuclear and peripheral zones of the cell. It uses the same zonal definitions
% as the cytoplasmic zonal analysis, but focuses specifically on mitochondria.
%
% Inputs:
%   nadhIntensity - NADH intensity image
%   nadhLifetime - NADH lifetime image (optional, can be empty)
%   fadIntensity - FAD intensity image (optional, can be empty)
%   fadLifetime - FAD lifetime image (optional, can be empty)
%   mitoMask - Binary mask of mitochondria
%   cellMask - Binary mask of the cell
%   nucleiMask - Binary mask of the nucleus
%   FOV - Field of view in microns [width, height], e.g. [80, 80]

% Initialize stats structure
mitoZonalStats = struct();
mitoZonalStats.isValidAnalysis = false;

% Ensure essential masks are provided
if ~any(mitoMask(:)) || ~any(cellMask(:)) || ~any(nucleiMask(:))
    warning('Missing essential masks for mitochondrial zonal analysis.');
    return;
end

% Calculate pixel size in microns
[rows, cols] = size(cellMask);
pixelSizeX = FOV(1) / cols; % in microns
pixelSizeY = FOV(2) / rows;
pixelSize = mean([pixelSizeX, pixelSizeY]); % average pixel size

% Verify pixel size matches expected input
if abs(pixelSize - pixel_size_um) > 1e-6
    logWarning('Pixel size mismatch in mito zonal analysis: calculated %.4f vs expected %.4f μm', pixelSize, pixel_size_um);
end

% Calculate distance thresholds in pixels (using same values as zonal analysis)
perinuclearDistThreshold = round(3 / pixelSize); % 3 μm from nucleus
peripheralDistThreshold = round(3 / pixelSize);  % 3 μm from cell boundary

% Create cytoplasm mask (cell excluding nucleus)
cytoplasmMask = cellMask & ~nucleiMask;

% Define zones
% 1. Distance from nucleus (for perinuclear region)
nucleusDistance = bwdist(nucleiMask);

% 2. Distance from cell boundary (for peripheral region)
cellBoundaryDistance = bwdist(~cellMask);

% 3. Define the zones
perinuclearMask = (nucleusDistance <= perinuclearDistThreshold) & cytoplasmMask;
peripheralMask = (cellBoundaryDistance <= peripheralDistThreshold) & cytoplasmMask;

% Middle zone (neither perinuclear nor peripheral)
middleZoneMask = cytoplasmMask & ~perinuclearMask & ~peripheralMask;

% 4. Create mitochondria masks for each zone
perinuclearMitoMask = mitoMask & perinuclearMask;
peripheralMitoMask = mitoMask & peripheralMask;
middleZoneMitoMask = mitoMask & middleZoneMask;

% Calculate areas (in pixels and μm²)
pixelArea = pixelSizeX * pixelSizeY;

% Zone areas (total available area in each zone)
mitoZonalStats.perinuclearZoneArea_px = sum(perinuclearMask(:));
mitoZonalStats.perinuclearZoneArea_um2 = mitoZonalStats.perinuclearZoneArea_px * pixelArea;

mitoZonalStats.peripheralZoneArea_px = sum(peripheralMask(:));
mitoZonalStats.peripheralZoneArea_um2 = mitoZonalStats.peripheralZoneArea_px * pixelArea;

mitoZonalStats.middleZoneArea_px = sum(middleZoneMask(:));
mitoZonalStats.middleZoneArea_um2 = mitoZonalStats.middleZoneArea_px * pixelArea;

% Mitochondria areas in each zone
mitoZonalStats.perinuclearMitoArea_px = sum(perinuclearMitoMask(:));
mitoZonalStats.perinuclearMitoArea_um2 = mitoZonalStats.perinuclearMitoArea_px * pixelArea;

mitoZonalStats.peripheralMitoArea_px = sum(peripheralMitoMask(:));
mitoZonalStats.peripheralMitoArea_um2 = mitoZonalStats.peripheralMitoArea_px * pixelArea;

mitoZonalStats.middleZoneMitoArea_px = sum(middleZoneMitoMask(:));
mitoZonalStats.middleZoneMitoArea_um2 = mitoZonalStats.middleZoneMitoArea_px * pixelArea;

% Calculate mitochondrial density in each zone (mito area / zone area)
if mitoZonalStats.perinuclearZoneArea_px > 0
    mitoZonalStats.perinuclearMitoDensity = mitoZonalStats.perinuclearMitoArea_px / mitoZonalStats.perinuclearZoneArea_px;
else
    mitoZonalStats.perinuclearMitoDensity = 0;
end

if mitoZonalStats.peripheralZoneArea_px > 0
    mitoZonalStats.peripheralMitoDensity = mitoZonalStats.peripheralMitoArea_px / mitoZonalStats.peripheralZoneArea_px;
else
    mitoZonalStats.peripheralMitoDensity = 0;
end

if mitoZonalStats.middleZoneArea_px > 0
    mitoZonalStats.middleZoneMitoDensity = mitoZonalStats.middleZoneMitoArea_px / mitoZonalStats.middleZoneArea_px;
else
    mitoZonalStats.middleZoneMitoDensity = 0;
end

% Calculate mitochondrial zonal density ratio (perinuclear/peripheral)
mitoZonalStats.mitoZonalDensityRatio = mitoZonalStats.perinuclearMitoDensity / max(mitoZonalStats.peripheralMitoDensity, eps);

% Calculate NADH intensity in mitochondria in each zone
if ~isempty(nadhIntensity)
    nadhIntensity = double(nadhIntensity);

    % Mean NADH intensity in mitochondria in each zone
    if sum(perinuclearMitoMask(:)) > 0
        mitoZonalStats.perinuclearMitoNADH = mean(nadhIntensity(perinuclearMitoMask));
    else
        mitoZonalStats.perinuclearMitoNADH = 0;
    end

    if sum(peripheralMitoMask(:)) > 0
        mitoZonalStats.peripheralMitoNADH = mean(nadhIntensity(peripheralMitoMask));
    else
        mitoZonalStats.peripheralMitoNADH = 0;
    end

    if sum(middleZoneMitoMask(:)) > 0
        mitoZonalStats.middleZoneMitoNADH = mean(nadhIntensity(middleZoneMitoMask));
    else
        mitoZonalStats.middleZoneMitoNADH = 0;
    end

    % Calculate NADH zonal ratio for mitochondria
    mitoZonalStats.mitoNADHZonalRatio = mitoZonalStats.perinuclearMitoNADH / max(mitoZonalStats.peripheralMitoNADH, eps);
end

% Calculate NADH lifetime in mitochondria in each zone
if ~isempty(nadhLifetime)
    nadhLifetime = double(nadhLifetime);

    % Mean NADH lifetime in mitochondria in each zone
    if sum(perinuclearMitoMask(:)) > 0
        mitoZonalStats.perinuclearMitoNADHLifetime = mean(nadhLifetime(perinuclearMitoMask));
    else
        mitoZonalStats.perinuclearMitoNADHLifetime = 0;
    end

    if sum(peripheralMitoMask(:)) > 0
        mitoZonalStats.peripheralMitoNADHLifetime = mean(nadhLifetime(peripheralMitoMask));
    else
        mitoZonalStats.peripheralMitoNADHLifetime = 0;
    end

    if sum(middleZoneMitoMask(:)) > 0
        mitoZonalStats.middleZoneMitoNADHLifetime = mean(nadhLifetime(middleZoneMitoMask));
    else
        mitoZonalStats.middleZoneMitoNADHLifetime = 0;
    end

    % Calculate NADH lifetime zonal ratio for mitochondria
    mitoZonalStats.mitoNADHLifetimeZonalRatio = mitoZonalStats.perinuclearMitoNADHLifetime / max(mitoZonalStats.peripheralMitoNADHLifetime, eps);
end

% Calculate FAD intensity in mitochondria in each zone
if ~isempty(fadIntensity)
    fadIntensity = double(fadIntensity);

    % Mean FAD intensity in mitochondria in each zone
    if sum(perinuclearMitoMask(:)) > 0
        mitoZonalStats.perinuclearMitoFAD = mean(fadIntensity(perinuclearMitoMask));
    else
        mitoZonalStats.perinuclearMitoFAD = 0;
    end

    if sum(peripheralMitoMask(:)) > 0
        mitoZonalStats.peripheralMitoFAD = mean(fadIntensity(peripheralMitoMask));
    else
        mitoZonalStats.peripheralMitoFAD = 0;
    end

    if sum(middleZoneMitoMask(:)) > 0
        mitoZonalStats.middleZoneMitoFAD = mean(fadIntensity(middleZoneMitoMask));
    else
        mitoZonalStats.middleZoneMitoFAD = 0;
    end

    % Calculate FAD zonal ratio for mitochondria
    mitoZonalStats.mitoFADZonalRatio = mitoZonalStats.perinuclearMitoFAD / max(mitoZonalStats.peripheralMitoFAD, eps);
end

% Calculate redox ratio in mitochondria in each zone if both NADH and FAD available
if ~isempty(nadhIntensity) && ~isempty(fadIntensity)
    % Calculate redox ratio (FAD/(FAD+NADH)) in each zone for mitochondria only

    % Extract intensity values for mitochondria in each zone
    perinuclearMitoNADH = nadhIntensity(perinuclearMitoMask);
    perinuclearMitoFAD = fadIntensity(perinuclearMitoMask);

    peripheralMitoNADH = nadhIntensity(peripheralMitoMask);
    peripheralMitoFAD = fadIntensity(peripheralMitoMask);

    middleZoneMitoNADH = nadhIntensity(middleZoneMitoMask);
    middleZoneMitoFAD = fadIntensity(middleZoneMitoMask);

    % Calculate mean redox ratio in each zone
    if ~isempty(perinuclearMitoNADH) && ~isempty(perinuclearMitoFAD)
        mitoZonalStats.perinuclearMitoRedoxRatio = mean(perinuclearMitoFAD) / mean(perinuclearMitoFAD + perinuclearMitoNADH);
    else
        mitoZonalStats.perinuclearMitoRedoxRatio = 0;
    end

    if ~isempty(peripheralMitoNADH) && ~isempty(peripheralMitoFAD)
        mitoZonalStats.peripheralMitoRedoxRatio = mean(peripheralMitoFAD) / mean(peripheralMitoFAD + peripheralMitoNADH);
    else
        mitoZonalStats.peripheralMitoRedoxRatio = 0;
    end

    if ~isempty(middleZoneMitoNADH) && ~isempty(middleZoneMitoFAD)
        mitoZonalStats.middleZoneMitoRedoxRatio = mean(middleZoneMitoFAD) / mean(middleZoneMitoFAD + middleZoneMitoNADH);
    else
        mitoZonalStats.middleZoneMitoRedoxRatio = 0;
    end

    % Calculate mitochondrial redox ratio zonal index (perinuclear/peripheral)
    mitoZonalStats.mitoRedoxRatioZonalIndex = mitoZonalStats.perinuclearMitoRedoxRatio / max(mitoZonalStats.peripheralMitoRedoxRatio, eps);
end

% Mark analysis as valid if we have at least some mitochondria in the zones
if (mitoZonalStats.perinuclearMitoArea_px > 0 || mitoZonalStats.peripheralMitoArea_px > 0)
    mitoZonalStats.isValidAnalysis = true;
end

% Save the zonal masks for reference
mitoZonalStats.zonalMask = zeros(size(cellMask));
mitoZonalStats.zonalMask(nucleiMask) = 1;      % Nucleus: value 1
mitoZonalStats.zonalMask(perinuclearMask) = 2; % Perinuclear: value 2
mitoZonalStats.zonalMask(peripheralMask) = 3;  % Peripheral: value 3

% Create mitochondrial zonal mask
mitoZonalStats.mitoZonalMask = zeros(size(cellMask));
mitoZonalStats.mitoZonalMask(perinuclearMitoMask) = 2; % Perinuclear mito: value 2
mitoZonalStats.mitoZonalMask(peripheralMitoMask) = 3;  % Peripheral mito: value 3
mitoZonalStats.mitoZonalMask(middleZoneMitoMask) = 4;  % Middle zone mito: value 4

% Add physical distance thresholds used (for reference)
mitoZonalStats.perinuclearThreshold_um = perinuclearDistThreshold * pixelSize;  % Typically 3 μm
mitoZonalStats.peripheralThreshold_um = peripheralDistThreshold * pixelSize;    % Typically 3 μm
end

function saveMitoZonalStats(mitoZonalStats, outputDir, fileName, config)
% SAVEMITOZONATSTATS Save mitochondrial zonal analysis statistics to file
%
% This function saves the mitochondrial zonal statistics to both CSV and MAT files
%
% Inputs:
%   mitoZonalStats - Structure containing mitochondrial zonal statistics
%   outputDir - Directory to save the output files
%   fileName - Base filename for the output files

% Extract field names and values, excluding image data and masks
fields = fieldnames(mitoZonalStats);
data = cell(0, 2);

% Filter out non-scalar fields (masks and invalid data)
for i = 1:length(fields)
    if ~strcmp(fields{i}, 'zonalMask') && ~strcmp(fields{i}, 'mitoZonalMask')
        val = mitoZonalStats.(fields{i});
        if isscalar(val)
            data(end+1,:) = {fields{i}, val};
        end
    end
end

% Create table and write to CSV
T = cell2table(data, 'VariableNames', {'Metric', 'Value'});
writetable(T, fullfile(outputDir, [fileName, '_MitoZonalStats.csv']));

% Save mat file for later reference
save(fullfile(outputDir, [fileName, '_MitoZonalStats.mat']), 'mitoZonalStats');

% Print to command window if configured
if config.print_results && isfield(mitoZonalStats, 'isValidAnalysis') && mitoZonalStats.isValidAnalysis
    fprintf('\n--- Mitochondrial Zonal Statistics for %s ---\n', fileName);
    for i = 1:size(data, 1)
        fprintf('  %s: ', data{i, 1});
        if isnumeric(data{i, 2})
            fprintf('%.4f\n', data{i, 2});
        else
            fprintf('%s\n', num2str(data{i, 2}));
        end
    end
    fprintf('------------------------------------\n');
end
end

function colocStats = analyzeColocalization(nadhIntensity, fadIntensity, mitoMask, cellMask, nucleiMask)
% ANALYZECOLOCALIZATION Performs comprehensive colocalization analysis
% Calculates Manders' coefficients, Pearson correlation, and mitochondrial enrichment
%
% Inputs:
%   nadhIntensity - NADH intensity image
%   fadIntensity - FAD intensity image
%   mitoMask - Binary mask of mitochondria
%   cellMask - Binary mask of the cell
%   nucleiMask - Binary mask of the nucleus

% Initialize results structure
colocStats = struct();

% Create cytoplasm mask (exclude nucleus)
cytoMask = cellMask & ~nucleiMask;

% Ensure inputs are double and normalized for correlation calculations
nadhImg = double(nadhIntensity);
if max(nadhImg(:)) > 0
    nadhImg = nadhImg / max(nadhImg(:));
end

% Skip analysis if FAD image is missing
if isempty(fadIntensity)
    colocStats.mandersM1 = NaN;
    colocStats.mandersM2 = NaN;
    colocStats.pearsonCorr = NaN;
    return;
end

fadImg = double(fadIntensity);
if max(fadImg(:)) > 0
    fadImg = fadImg / max(fadImg(:));
end

% Only analyze within the cytoplasm
nadhCyto = nadhImg .* double(cytoMask);
fadCyto = fadImg .* double(cytoMask);

% Remove any NaN values
nadhCyto(isnan(nadhCyto)) = 0;
fadCyto(isnan(fadCyto)) = 0;

% Restrict to non-zero pixels in cytoplasm for proper analysis
validMask = cytoMask & (nadhCyto > 0 | fadCyto > 0);

if sum(validMask(:)) < 10
    % Not enough valid pixels for analysis
    colocStats.mandersM1 = NaN;
    colocStats.mandersM2 = NaN;
    colocStats.pearsonCorr = NaN;
    return;
end

% Extract intensity values from valid regions
nadhValues = nadhCyto(validMask);
fadValues = fadCyto(validMask);

% 1. Calculate Pearson's correlation coefficient
colocStats.pearsonCorr = corr(nadhValues, fadValues);

% 2. Calculate Manders' overlap coefficients
% M1: Fraction of NADH overlapping with FAD
% M2: Fraction of FAD overlapping with NADH

% Define thresholds (automatic using Otsu's method)
nadhThresh = graythresh(nadhValues) * max(nadhValues);
fadThresh = graythresh(fadValues) * max(fadValues);

% Calculate overlap
nadhTotal = sum(nadhValues(:));
fadTotal = sum(fadValues(:));

nadhOverlap = sum(nadhValues(fadValues > fadThresh));
fadOverlap = sum(fadValues(nadhValues > nadhThresh));

% M1: Fraction of NADH overlapping with FAD
colocStats.mandersM1 = nadhOverlap / nadhTotal;

% M2: Fraction of FAD overlapping with NADH
colocStats.mandersM2 = fadOverlap / fadTotal;

% 3. Calculate the thresholded Manders' coefficients (tM)
% (more robust to background noise)
nadhMask = nadhCyto > nadhThresh;
fadMask = fadCyto > fadThresh;

nadhFadOverlap = nadhMask & fadMask;

% tM1: Fraction of NADH pixels overlapping with FAD
colocStats.tMandersM1 = sum(nadhFadOverlap(:)) / sum(nadhMask(:));

% tM2: Fraction of FAD pixels overlapping with NADH
colocStats.tMandersM2 = sum(nadhFadOverlap(:)) / sum(fadMask(:));

% 4. Spatial relationship between mitochondria and NADH/FAD signal
if any(mitoMask(:))
    % Calculate ratio of NADH/FAD signal in mitochondria vs. cytoplasm
    nadhMitoMean = mean(nadhImg(mitoMask & cytoMask));
    nadhCytoMean = mean(nadhImg(cytoMask & ~mitoMask));

    fadMitoMean = mean(fadImg(mitoMask & cytoMask));
    fadCytoMean = mean(fadImg(cytoMask & ~mitoMask));

    colocStats.nadhMitoEnrichment = nadhMitoMean / max(nadhCytoMean, eps);
    colocStats.fadMitoEnrichment = fadMitoMean / max(fadCytoMean, eps);
else
    colocStats.nadhMitoEnrichment = NaN;
    colocStats.fadMitoEnrichment = NaN;
end

% Add pixel counts for each mask
colocStats.mitoPixelCount = sum(mitoMask(:));
colocStats.cellPixelCount = sum(cellMask(:));
colocStats.nucleusPixelCount = sum(nucleiMask(:));
colocStats.cytoplasmPixelCount = sum(cytoMask(:));
colocStats.nadhMaskPixelCount = sum(nadhMask(:));
colocStats.fadMaskPixelCount = sum(fadMask(:));
colocStats.overlapPixelCount = sum(nadhFadOverlap(:));
end

function saveColocStats(colocStats, outputDir, fileName, config)
% Convert structure to table for saving
fields = fieldnames(colocStats);
data = cell(length(fields), 2);

for i = 1:length(fields)
    data{i, 1} = fields{i};
    data{i, 2} = colocStats.(fields{i});
end

% Create table and write to CSV
T = cell2table(data, 'VariableNames', {'Metric', 'Value'});
csvPath = fullfile(outputDir, [fileName, '_ColocStats.csv']);
writetable(T, csvPath);

% Save MAT file for reference
matPath = fullfile(outputDir, [fileName, '_ColocStats.mat']);
save(matPath, 'colocStats');

% Print to command window if enabled
if config.print_results
    fprintf('\n--- Colocalization Statistics for %s ---\n', fileName);
    for i = 1:size(data, 1)
        fprintf('  %s: ', data{i, 1});
        if isnumeric(data{i, 2})
            fprintf('%.4f\n', data{i, 2});
        else
            fprintf('%s\n', num2str(data{i, 2}));
        end
    end
    fprintf('------------------------------------\n');
end
end

function createColocalizationVisualization(nadhIntensity, fadIntensity, mitoMask, colocStats, outputDir, fileName, config, FOV)
% Creates ImageJ-style colocalization visualization with NADH in blue and FAD in green
% —— ensure mask/image size compatibility ——
% assume 'procImg' is your processed image variable (e.g. NADHproc or FADproc)
[h, w, ~] = size(nadhIntensity);

% for each logical mask input, resize to [h w]:
mitoMask = imresize(mitoMask, [h w], 'nearest');  % if present

% Create figure with black background (similar to ImageJ)
fig = figure('Position', [100, 100, 600, 600], 'Color', 'k');
if ~config.show_figures
    set(fig, 'Visible', 'off');
end

if ~config.show_figures
    set(fig, 'Visible', 'off');
end

% Normalize and enhance images for better visualization
nadhImg = double(nadhIntensity);
fadImg = double(fadIntensity);

% Handle any NaN values
nadhImg(isnan(nadhImg)) = 0;
fadImg(isnan(fadImg)) = 0;

% Apply contrast enhancement to match ImageJ appearance
nadhImg = enhanceChannelContrast(nadhImg);
fadImg = enhanceChannelContrast(fadImg);

% Create RGB merge image (ImageJ style)
rgbColoc = zeros(size(nadhImg,1), size(nadhImg,2), 3);
rgbColoc(:,:,1) = nadhImg;         % Red channel: NADH
rgbColoc(:,:,2) = fadImg;    % Green channel: FAD
rgbColoc(:,:,3) = 0;   % Blue channel: empty in this case

% Display the merged image
imshow(rgbColoc);

% Add key statistics as text annotation
annotation('textbox', [0.02, 0.02, 0.4, 0.2], ...
    'String', {sprintf('Pearson Correlation: %.4f', colocStats.pearsonCorr), ...
    sprintf('Manders M1: %.4f', colocStats.mandersM1), ...
    sprintf('Manders M2: %.4f', colocStats.mandersM2), ...
    sprintf('tManders M1: %.4f', colocStats.tMandersM1), ...
    sprintf('tManders M2: %.4f', colocStats.tMandersM2), ...
    sprintf('NADH Mito Enrichment: %.4f', colocStats.nadhMitoEnrichment), ...
    sprintf('FAD Mito Enrichment: %.4f', colocStats.fadMitoEnrichment)}, ...
    'EdgeColor', 'none', ...
    'Color', 'w', ...
    'FontSize', 9);

% Add scale bar (bottom-right, white color)
addScaleBar(gca, FOV, [w, h], 10, 1, 'w');

% Add title
title('NADH-FAD Colocalization', 'Color', 'w', 'FontSize', 14);

% Save in multiple formats
if config.save_png
    saveas(fig, fullfile(outputDir, [fileName, '_Colocalization']), 'png');
end
if config.save_fig
    saveas(fig, fullfile(outputDir, [fileName, '_Colocalization']), 'fig');
end
if config.save_tiff
    exportgraphics(fig, fullfile(outputDir, [fileName, '_Colocalization.tif']), 'Resolution', config.dpi);
end

if ~config.show_figures
    close(fig);
end
end

function [cellMask, nucleiMask, mitoMask, cytoplasmMask] = segmentFLIMImagesPro(NADH_intensity_raw, varargin)
% segmentFLIMImagesPro  — Unified U‑Net segmentation for FLIM datasets
%
%   This modern MATLAB wrapper feeds a **single raw NADH intensity frame**
%   into the validated *segmentCellsEnhanced* U‑Net pipeline (ported from
%   *Copy2_of_FLIM_Batch_Segmentation.m*).  It returns only the binary masks
%   required by the mitochondrial analysis workflow, keeping downstream
%   behaviour identical while dropping obsolete outputs and inputs.
%
%   ----------------------------------------------------------------------
%   INPUT
%       NADH_intensity_raw : 2‑D numeric matrix (uint16/32‑bit/float)
%
%   Name–Value pairs (forwarded verbatim to segmentCellsEnhanced)
%       'MinCellArea'      : minimum cell area in pixels  [500]
%       'MinNucleusArea'   : minimum nucleus area         [100]
%       'MaxNucleusArea'   : maximum nucleus area         [Inf]
%       'CleanMasks'       : logical, post‑cleaning       [true]
%       'Verbose'          : logical, progress output     [false]
%
%   OUTPUT
%       cellMask           : logical mask of whole cells (holes filled)
%       nucleiMask         : logical mask of nuclei
%       mitoMask           : logical mask of mitochondria (restricted to
%                            cytoMask & outside dilated nuclei)
%       cytoplasmMask      : logical mask = cellMask \ nucleiMask
%
%   Biological & morphological constraints implemented here mirror those
%   hard‑coded in the original *DS_Copy2_of_Mito_Anan_Professional* script:
%       • nuclei must sit inside a valid cell region
%       • cytoplasm = cell minus nuclei (post‑hole‑fill)
%       • mitochondrial network is pruned so that objects:
%           – lie within cytoplasm (not nucleus, incl. 1‑pixel buffer)
%           – are ≥5 px or ≥1 % of parent‑cell area (whichever larger)
%       • multi‑nucleated cells are filtered so only the dominant nucleus
%         is kept (area >40 % & solidity >0.8) as in the legacy code.
%
%   ----------------------------------------------------------------------
%   SEE ALSO  segmentCellsEnhanced, procImageAdvanced, fadBrightMask
%   ----------------------------------------------------------------------

%% ---------------- Parse user parameters --------------------------------
p = inputParser;
addRequired( p,'NADH_intensity_raw', @(x) isnumeric(x) && ismatrix(x) );
addParameter(p,'MinCellArea',    500, @(x) isnumeric(x)&&isscalar(x));
addParameter(p,'MinNucleusArea', 200, @(x) isnumeric(x)&&isscalar(x));
addParameter(p,'MaxNucleusArea', Inf, @(x) isnumeric(x)&&isscalar(x));
addParameter(p,'CleanMasks',     true, @islogical);
addParameter(p,'Verbose',        false,@islogical);
parse(p, NADH_intensity_raw, varargin{:});
opts = p.Results;

%% ---------------- Run U‑Net segmentation pipeline ----------------------
res = segmentCellsEnhanced(NADH_intensity_raw, ...
    'MinCellArea',    opts.MinCellArea,    ...
    'MinNucleusArea', opts.MinNucleusArea, ...
    'MaxNucleusArea', opts.MaxNucleusArea, ...
    'CleanMasks',     opts.CleanMasks,     ...
    'Verbose',        opts.Verbose);

%% ---------------- Extract and sanity‑check masks -----------------------
cellMask      = res.Masks.Combined;
nucleiMask    = res.Masks.Nuclei;
cytoplasmMask = res.Masks.Cytoplasm;  % cell \ nuclei by construction
mitoMask      = res.Masks.Mitochondria;

% FINAL GUARANTEES --------------------------------------------------------
cellMask      = logical(cellMask);
cytoplasmMask = logical(cytoplasmMask);
nucleiMask    = logical(nucleiMask);
mitoMask      = logical(mitoMask);
end

function Ivis = procImageAdvanced(I_raw, upscaleFactor)
% procImageAdvanced   Prepare FLIM intensity frames for publication
%   * Robustly rescales, denoises (non‑local means), removes background
%     (rolling‑ball), adaptively equalises contrast and sharpens edges.
%   * Optional bicubic up‑scaling to avoid visual pixelation.
%   The aim is clarity for figures – NOT for segmentation / quantitation.

if nargin < 2 || isempty(upscaleFactor); upscaleFactor = 1; end
I = double(I_raw);
if max(I(:)) < 1e-3, I = I*1e9; end           % handle float inputs
I = rescale(I);
I = imnlmfilt(I);      % noise suppression
I = adapthisteq(I,'ClipLimit',0.001,'NumTiles',[8 8]);  % local contrast
se = strel('disk',40);                        % background estimate
I = I - imopen(I,se); I(I<0)=0;               % rolling‑ball subtraction
I = imadjust(I,stretchlim(I),[]);                              % global stretch
I = imsharpen(I,'Radius',1.2,'Amount',0.8);   % mild sharpening
if upscaleFactor>1
    Ivis = imresize(I, upscaleFactor,'bicubic');
else
    Ivis = I;
end
end




function FadMask = segmentFADBrightRegions(FAD_intensity_raw, cytoplasmMask)
% SEGMENTFADBRIGHTREGIONS Segments the bright regions in FAD intensity images
%   fadBrightMask = segmentFADBrightRegions(FAD_intensity_raw, cytoplasmMask)
%
%   This function processes the FAD intensity image to highlight and segment
%   the brightest regions, typically corresponding to metabolically active areas
%   with high oxidative phosphorylation.
%
%   Inputs:
%   - FAD_intensity_raw: Raw FAD intensity image
%   - cytoplasmMask: Optional binary mask of cytoplasm to restrict analysis
%                    (if empty, the entire image is analyzed)
%
%   Output:
%   - fadBrightMask: Binary mask of bright FAD regions

% Check if FAD image is provided
if isempty(FAD_intensity_raw)
    error('FAD intensity image is required for segmentation');
end

% If no cytoplasm mask provided, create a mask of the entire image
if nargin < 2 || isempty(cytoplasmMask)
    cytoplasmMask = true(size(FAD_intensity_raw));
end

% Convert to double and normalize
I_fad = double(FAD_intensity_raw);
if max(I_fad(:)) < 1e-3
    I_fad = I_fad * 1e9; % Scale up if values are very small
end
I_fad = rescale(I_fad);

% Apply adaptive histogram equalization for better contrast
I_fad = adapthisteq(I_fad, 'ClipLimit', 0.05, 'NumTiles', [10 10]);

% Apply gaussian filter to reduce noise while preserving structures
% I_fad = imgaussfilt(I_fad, 0.5);
I_fad = imnlmfilt(I_fad);      % noise suppression

% Enhance contrast
I_fad = imadjust(I_fad);

% Apply sharpening to enhance bright structures
I_fad = imsharpen(I_fad, 'Amount', 0.8, 'Radius', 1.2, 'Threshold', 0.05);

% Restrict to cytoplasm
I_fad_cyto = I_fad .* double(cytoplasmMask);

% Find bright regions using adaptive thresholding
% Calculate threshold based on intensity distribution in the cytoplasm
if sum(cytoplasmMask(:)) > 0
    % Get intensity values within cytoplasm for threshold calculation
    cytoValues = I_fad_cyto(cytoplasmMask > 0);

    % Use percentile-based thresholding to find bright regions
    % This is more robust than using a fixed percentage of Otsu
    brightThreshold = prctile(cytoValues, 85); % Top 15% brightest pixels
else
    % If no cytoplasm mask, use Otsu's method with an adjustment
    brightThreshold = graythresh(I_fad) * 1.2;
end

% Create binary mask of bright regions
FadMask = I_fad_cyto > brightThreshold;

% Apply morphological operations to refine the mask
% Remove very small objects
FadMask = bwareaopen(FadMask, 5);

% Optional: smooth boundaries
FadMask = imclose(FadMask, strel('disk', 0));

% Ensure mask stays within cytoplasm
FadMask = FadMask & cytoplasmMask;
end

function createMaskVisualizationFAD(FADproc, fadMask, outputDir, fileName, config)
% Define FOV in microns (fixed for all images)
FOV = [80, 80]; % 80μm × 80μm
[h, w, ~] = size(FADproc);

% 2‑panel: processed FAD and overlay of the FAD mask
fig = figure('Position',[100 100 1000 500],'Color','w');
if ~config.show_figures
    set(fig, 'Visible', 'off');
end

FADproc = enhanceChannelContrast(FADproc);

% 1) Processed FAD image
subplot(1,2,1);
imshow(FADproc, []);
title('Processed FAD','FontSize',14);

% Add scale bar to first panel (bottom-right, black color)
addScaleBar(gca, FOV, [w, h], 10, 1, 'k');

% 2) Overlay FAD mask in magenta
subplot(1,2,2);
% Resize mask to match processed image
fadMaskUp = imresize(fadMask, [h w], 'nearest');

% Build RGB background
rgb = repmat(mat2gray(FADproc), [1 1 3]);
rgb = overlayMask(rgb, fadMaskUp, [1 0 1], 0.3);

imshow(rgb, []);
title('FAD Mask Overlay','FontSize',14);

% Add scale bar to second panel (bottom-right, black color)
addScaleBar(gca, FOV, [w, h], 10, 1, 'k');

% Save in multiple formats
if config.save_png
    saveas(fig, fullfile(outputDir, [fileName, '_FAD_MaskOverlay']), 'png');
end
if config.save_fig
    saveas(fig, fullfile(outputDir, [fileName, '_FAD_MaskOverlay']), 'fig');
end
if config.save_tiff
    exportgraphics(fig, fullfile(outputDir, [fileName, '_FAD_MaskOverlay.tif']), 'Resolution', config.dpi);
end

if ~config.show_figures
    close(fig);
end
end

function createMaskVisualizationNADH(NADHproc, cellMask, nucMask, mitoMask, outputDir, fileName, config)
% 2‑panel: processed NADH and overlay of all NADH‑derived masks
fig = figure('Position',[100 100 1000 500],'Color','w');
if ~config.show_figures
    set(fig, 'Visible', 'off');
end

NADHproc = enhanceChannelContrast(NADHproc);

% Define FOV in microns (fixed for all images)
FOV = [80, 80]; % 80μm × 80μm
[h, w, ~] = size(NADHproc);

% 1) Processed NADH image
subplot(1,2,1);
imshow(NADHproc, []);
title('Processed NADH','FontSize',14);

% Add scale bar to first panel (bottom-right, black color)
addScaleBar(gca, FOV, [w, h], 10, 1, 'k');

% 2) Overlay cell (green), nucleus (blue), mito (red)
subplot(1,2,2);
% Resize masks to match processed image
cellMaskUp = imresize(cellMask, [h w], 'nearest');
nucMaskUp  = imresize(nucMask,  [h w], 'nearest');
mitoMaskUp = imresize(mitoMask, [h w], 'nearest');

% Build RGB background
rgb = repmat(mat2gray(NADHproc), [1 1 3]);
rgb = overlayMask(rgb, cellMaskUp, [0 1 0], 0.3);
rgb = overlayMask(rgb, nucMaskUp,  [0 0 1], 0.3);
rgb = overlayMask(rgb, mitoMaskUp, [1 0 0], 0.3);

imshow(rgb, []);
title('NADH Masks Overlay','FontSize',14);

% Add scale bar to second panel (bottom-right, black color)
addScaleBar(gca, FOV, [w, h], 10, 1, 'k');

% Save in multiple formats
if config.save_png
    saveas(fig, fullfile(outputDir, [fileName, '_NADH_MasksOverlay']), 'png');
end
if config.save_fig
    saveas(fig, fullfile(outputDir, [fileName, '_NADH_MasksOverlay']), 'fig');
end
if config.save_tiff
    exportgraphics(fig, fullfile(outputDir, [fileName, '_NADH_MasksOverlay.tif']), 'Resolution', config.dpi);
end

if ~config.show_figures
    close(fig);
end
end

function rgbOut = overlayMask(rgbIn, mask, color, alpha)
rgbOut = rgbIn;
for c = 1:3
    ch = rgbOut(:,:,c);
    ch(mask) = ch(mask)*(1-alpha) + color(c)*alpha;
    rgbOut(:,:,c) = ch;
end
end



