% Clear workspace, close all figures, and clear command window
clear all;
close all;
clc;
tic;
% Define mainParams struct with all parameters
mainParams = struct();
% mainParams.options = struct('TokensToRemove', {'PD\d+', '_\d+$'}, ...
%                             'Delimiter', '-', ...
%                             'GroupingKeywords', {'PBM', 'Ctrl', '50%', '90%', '00', '17', '20'});
mainParams.segmentation_params = struct('upsampleFactor', 1, ...
                                        'clipLimit', 0.001, ...
                                        'tileGridSize', [10, 10], ...
                                        'cellposeDiameter', 35, ...
                                        'cellposeMinSize', 3, ...
                                        'cellposeFlowThreshold', 1.5, ...
                                        'cellposeCellProbThreshold', 0.1, ...
                                        'erosionDiskSize', 0, ...
                                        'minCellArea', 12, ...
                                        'maxCellArea', 1000, ...
                                        'minCellIntensity', 100, ...
                                        'maxCellIntensity', 8000);
mainParams.wavelet_params = struct('waveletName', 'bior1.1', ...
                                   'decompositionLevel', 4, ...
                                   'detailGain', [1 1 1; 1 1 1; 1 1 1; 0 1 1], ...
                                   'lowpassGain', 0);
mainParams.date = datestr(now, 'yyyy-mm-dd HH:MM:SS');
mainParams.NOTE = struct('Notes', 'Raw data_Ori. Initial Segmetation proceesing steps. T_Avg_Amp added. Median used instead of mean');

% % Add the main script directory to the MATLAB path
% current_directory = fileparts(mfilename('fullpath'));
% addpath(genpath(current_directory));

% % Change the current directory to the script's directory
% cd(current_directory);

% % Create an output directory if it doesn't exist
% outputDir = fullfile(pwd, 'output_analysis');
% if ~exist(outputDir, 'dir')
%     mkdir(outputDir);
% end

% % Save mainParams as a JSON file in the output directory
% jsonFileName = fullfile(outputDir, 'mainParams.json');
% jsonText = jsonencode(mainParams);
% fid = fopen(jsonFileName, 'w');
% if fid == -1
%     error('Cannot create JSON file for parameters');
% end
% fwrite(fid, jsonText, 'char');
% fclose(fid);


% Define options for concatDataByGroup
options = struct();
options.TokensToRemove = {'PD\d+', '_\d+$'};
options.Delimiter = '-';
options.GroupingKeywords = {'PBM', 'Ctrl', '50%', '90%', '00', '17', '20'};

% Add the main script directory to the MATLAB path
current_directory = fileparts(mfilename('fullpath'));
addpath(genpath(current_directory));

% Change the current directory to the script's directory
cd(current_directory);

% Get the folder name where the main script is located
[folder_name,~,~] = fileparts(mfilename('fullpath'));
idx = strfind(folder_name, '/');
foldername = folder_name(idx(end) + 1:end);

% Get the current date and time
date_str = datetime("now");
second_val = floor(second(date_str));  % Get the seconds with 1-second precision

formatted_date_str = sprintf('%02d-%s-%04d_%02dh%02dm%02ds', day(date_str), ...
    char(month(date_str, 'shortname')), year(date_str), ...
    hour(date_str), minute(date_str), second_val);

% Define the directory for saving results
save_dir = fullfile(folder_name, ['Results_', formatted_date_str]);
if ~isfolder(save_dir)
    mkdir(save_dir);
end

% Save mainParams as a JSON file in the output directory
jsonFileName = fullfile(save_dir, 'mainParams.json');
jsonText = jsonencode(mainParams);
fid = fopen(jsonFileName, 'w');
if fid == -1
    error('Cannot create JSON file for parameters');
end
fwrite(fid, jsonText, 'char');
fclose(fid);



% Import Data Stores for NADH and FAD images
dsNADH = imageDatastore(fullfile(folder_name, 'RawData copy 2_Removed', 'NADH'), "IncludeSubfolders", true, "LabelSource", "foldernames", "FileExtensions", ".Tiff");
dsFAD = imageDatastore(fullfile(folder_name, 'RawData copy 2_Removed', 'FAD'), "IncludeSubfolders", true, "LabelSource", "foldernames", "FileExtensions", ".Tiff");

FOV_microns = 1000; % Field of View in micrometer

% Histogram Bin, Saturation matrix, and HSV colormap
bin = 100;
CMP = hsv(256);
CMP = CMP(180:-1:1, :);
set(groot, 'DefaultFigureColormap', CMP);

% Display Ranges
VarNames = {'X2_NADH'; 'X2_FAD'; 'ORR'; 'ORR_0'; 'NADH_MetInd'; 'FLIRR1'; 'FLIRR2'; 'TauAvInt_NADH'; 'TauAvInt_FAD'; 'TauAvAmp_NADH'; 'TauAvAmp_FAD'; 'TauB_NADH'; 'TauF_NADH'; 'TauB_FAD'; 'TauF_FAD';'NADH_Intensity';'FAD_Intensity'; 'OMI_Index'}; % Added 'OMI_Index'
DispR = [0.5, 1.5; 0.5, 1.5; 0.7, 1; 4, 10; 3, 8; 0.12, 0.22; 1, 3; 1.8, 2.8; 1.2, 2.2; 0.8, 1.2; 0.4, 0.8; 3, 5; 0.2, 0.5; 0.2, 0.5; 2, 5; 300, 1200; 50, 300; 0, 3]; % Added display range for 'OMI_Index'
DispRange = table('RowNames', VarNames);
DispRange.('DR') = DispR;
% clear DispR VarNames

% Variables to be extracted from the datastore
var = ["Events", "I_Sum", "A_rel(0)", "A_rel(1)", "Tau[1]", "Tau[2]", "tau_Av_Int", "tau_Av_Amp", "Xi^2"];
dNum = dsNADH.countEachLabel;
dNum.Properties.RowNames = string(dNum{:, 1});
dNum = sortTableByKeywords(dNum);

% Estimate display ranges
% DispR = estimateDisplayRanges(dsNADH, dsFAD, dNum, var, VarNames);

% Update DispRange table
% DispRange = table('RowNames', VarNames);
% DispRange.('DR') = DispR;

N_idxs = zeros(size(var));
F_idxs = zeros(size(var));

% Variable names to be saved in the Excel file
RowN = {'t_{Avg}_{Int} NAD(P)H', 't_{Avg}_{Amp} NAD(P)H','t_{Avg}_{Int} FAD','t_{Avg}_{Amp} FAD', ...
    'ORR', 'ORR_0', 'OMI_Index', 'NADH Met Ind', 'FLIRR1', 'FLIRR2',...
    'NADH_{t_{free}}', 'NADH_{t_{bound}}', 'FAD_{t_{free}}', 'FAD_{t_{bound}}'  ...
    'NADH_{a_{free}}', 'NADH_{a_{bound}}', 'FAD_{a_{free}}', 'FAD_{a_{bound}}', ...
    'CellNumber','Area', 'NAD(P)H Intensity', 'FAD Intensity','CellIDs', 'NAD(P)H X2', 'FAD X2',...
    'Eccentricity','Circularity'}; % Added 'OMI_Index'

DTypes = repmat("cell", 1, numel(RowN));
DataN = cellstr(dNum{:, 1})';
MainTable = table('Size', [numel(dNum{:, 1}), numel(RowN)], 'VariableTypes', DTypes, 'RowNames', DataN, 'VariableNames', RowN);

% Resolution
Res = 3.33;

% Initialize variables to store RR, tau_NADH, and tau_FAD for OMI_Index calculation
% These will store per-cell values
RR_values_all = {};        % Cell array to store ORR per image
tau_NADH_values_all = {};  % Cell array to store tau_NADH per image
tau_FAD_values_all = {};   % Cell array to store tau_FAD per image

% Define the Field of View (FOV) in micrometers (e.g., 1000 µm x 1000 µm)
FOV_x = 1000; % micrometers
FOV_y = 1000; % micrometers

% Main processing loop
  for i = 1:numel(dNum{:,1})
  % for i = 1:2
    % Sanitize the field name for the table
    sanitizedFieldName = matlab.lang.makeValidName(string(dNum{i, 1}));
    sanitizedFileName = regexprep(char(sanitizedFieldName), '[^\w]', '_');

    % Split datastore by label
    Nds = splitEachLabel(dsNADH, dNum{i, 2}, 'Include', dNum{i, 1});
    Fds = splitEachLabel(dsFAD, dNum{i, 2}, 'Include', dNum{i, 1});

    % Finding corresponding indexes of Var files in datastores
    for q = 1:length(var)
        N_idxs(q) = find(contains(Nds.Files, var(q)));
        F_idxs(q) = find(contains(Fds.Files, var(q)));
    end
    NADHds = Nds.subset(N_idxs);
    FADds = Fds.subset(F_idxs);
    NADH = NADHds.readall();
    FAD = FADds.readall();

    % Image preprocessing based on conditions
    if contains(string(dNum{i, 1}), 'Start', 'IgnoreCase', true) && contains(string(dNum{i, 1}), 'PBM', 'IgnoreCase', true)
        NADH = cellfun(@(img) img(ceil(size(img, 1) * 0.80):end, :), NADH, 'UniformOutput', false);
        FAD = cellfun(@(img) img(ceil(size(img, 1) * 0.80):end, :), FAD, 'UniformOutput', false);
        [rows, cols] = size(NADH{1});
        Saturation = ones(rows, cols);
    else
        Size = size(NADH{1});
        Saturation = ones(Size);
    end

    S_Ev = NADH{1} + FAD{1};

    % Saving directory
    DataDIR = fullfile(save_dir, sanitizedFileName);
    if ~isfolder(DataDIR)
        mkdir(DataDIR);
    end

    % Generate a unique image ID
    imageID = sprintf(sanitizedFileName);

    % Modify the SegMent function call to include FOV
    [labeledMask, Overlay, numCells, Areas, cellIDs, Eccentricity, Circularity] = SegMent(NADH{1}, imageID, FOV_microns,mainParams.segmentation_params);

    figure("Visible", "off"), imshow(Overlay), title('Segmented Area', 'FontWeight', 'bold', 'FontSize', 12);
    saveas(gcf, fullfile(DataDIR, [sanitizedFileName, '_Segmented_area']), 'tiff');
    close(gcf); % Close the figure to free memory

    % Store the Cells Stats
    MainTable{DataN{i}, "CellNumber"} = {numCells};
    MainTable{DataN{i}, "Area"} = {Areas};
    MainTable{DataN{i}, "Eccentricity"} = {Eccentricity};
    MainTable{DataN{i}, "Circularity"} = {Circularity};

    % Calculating SNR value for NAD(P)H and FAD/FMN Channels
    % MainTable{DataN{i}, "NAD(P)H SNR"} = {SNR(NADH{1},labeledMask)};
    % MainTable{DataN{i}, "FAD SNR"} = {SNR(FAD{1}, labeledMask)};


    % Process and save images using the `processAndSaveImage` function
    % Note: Adjusted ORR calculation for clarity
    ORR = NADH{2} ./ FAD{2};
    MainTable = processAndSaveImage(ORR, S_Ev, labeledMask, DispRange{"ORR_0", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'NAD(P)H to FAD ORR', bin, "ORR_0", "SD(ORR_0)", MainTable, DataN{i}, cellIDs);

    NADH_MetInd = NADH{3} ./ NADH{4};
    MainTable = processAndSaveImage(NADH_MetInd, NADH{1}, labeledMask, DispRange{"NADH_MetInd", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'NADH Metabolic Index', bin, "NADH Met Ind", "SD(NADH Met Ind)", MainTable, DataN{i}, cellIDs);

    FLIRR1 = NADH{4} ./ FAD{3};
    MainTable = processAndSaveImage(FLIRR1, NADH{1}, labeledMask, DispRange{"FLIRR1", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'FLIRR Metabolic Index', bin, "FLIRR1", "SD(FLIRR1)", MainTable, DataN{i}, cellIDs);

    % FLIRR2 = NADH{4} ./ FAD{4};
    % MainTable = processAndSaveImage(FLIRR2, S_Ev, labeledMask, DispRange{"FLIRR2", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'FLIRR2 Metabolic Index', bin, "FLIRR2", "SD(FLIRR2)", MainTable, DataN{i}, cellIDs);

    TauAvAmp_NADH = NADH{7};
    MainTable = processAndSaveImage(TauAvAmp_NADH, NADH{1}, labeledMask, DispRange{"TauAvInt_NADH", "DR"}, 5, Res, DataDIR, sanitizedFileName, 't_{Avg}_{Int} NAD(P)H', bin, "t_{Avg}_{Int} NAD(P)H", "SD(t_{Avg}_{Int} NAD(P)H)", MainTable, DataN{i}, cellIDs);

    TauAvAmp_NADH = NADH{8};
    MainTable = processAndSaveImage(TauAvAmp_NADH, NADH{1}, labeledMask, DispRange{"TauAvAmp_NADH", "DR"}, 5, Res, DataDIR, sanitizedFileName, 't_{Avg}_{Amp} NAD(P)H', bin, "t_{Avg}_{Amp} NAD(P)H", "SD(t_{Avg}_{Amp} NAD(P)H)", MainTable, DataN{i}, cellIDs);

    TauAvAmp_FAD = FAD{7};
    MainTable = processAndSaveImage(TauAvAmp_FAD, S_Ev, labeledMask, DispRange{"TauAvInt_FAD", "DR"}, 5, Res, DataDIR, sanitizedFileName, 't_{Avg}_{Int} FAD', bin, "t_{Avg}_{Int} FAD", "SD(t_{Avg}_{Int} FAD)", MainTable, DataN{i}, cellIDs);

     TauAvAmp_FAD = FAD{8};
    MainTable = processAndSaveImage(TauAvAmp_FAD, S_Ev, labeledMask, DispRange{"TauAvAmp_FAD", "DR"}, 5, Res, DataDIR, sanitizedFileName, 't_{Avg}_{Amp} FAD', bin, "t_{Avg}_{Amp} FAD", "SD(t_{Avg}_{Amp} FAD)", MainTable, DataN{i}, cellIDs);

    % Process Intensity Images
    % NADH_Intensity = NADH{1};
    % MainTable = processAndSaveImage(NADH_Intensity, S_Ev, labeledMask, DispRange{"NADH_Intensity", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'NAD(P)H Intensity', bin, "NAD(P)H Intensity", "SD(NAD(P)H Intensity)", MainTable, DataN{i}, cellIDs);
    % 
    % FAD_Intensity = FAD{1};
    % MainTable = processAndSaveImage(FAD_Intensity, S_Ev, labeledMask,  DispRange{"FAD_Intensity", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'FAD Intensity', bin, "FAD Intensity", "SD(FAD Intensity)", MainTable, DataN{i}, cellIDs);
    % 
    %  NADH_t_free = FAD{5};
    % MainTable = processAndSaveImage(NADH_t_free, NADH{1}, labeledMask,  DispRange{"NADH_t-free", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'NADH_t_free', bin, "t_{NADH_{free}}", "SD(NADH_t_free)", MainTable, DataN{i}, cellIDs);
    % 
    %  NADH_t_bound = FAD{6};
    % MainTable = processAndSaveImage(NADH_t_bound, NADH{1}, labeledMask,  DispRange{"NADH_t-bound", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'NADH_t_bound', bin, "t_{NADH_{bound}}", "SD(NADH_t_bound)", MainTable, DataN{i}, cellIDs);
    % 
    %  FAD_t_free = FAD{6};
    % MainTable = processAndSaveImage(FAD_t_free, S_Ev, labeledMask,  DispRange{"FAD_t-free", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'FAD_t_free', bin, "t_{FAD_{free}}", "SD(FAD_t_free)", MainTable, DataN{i}, cellIDs);
    % 
    %  FAD_t_bound = FAD{5};
    % MainTable = processAndSaveImage(FAD_t_bound, S_Ev, labeledMask,  DispRange{"FAD_t-bound", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'FAD_t_bound', bin, "t_{FAD_{bound}}", "SD(FAD_t_bound)", MainTable, DataN{i}, cellIDs);




      MainTable = processAndSaveImage(NADH{9}, NADH{1}, labeledMask, DispRange{"X2_NADH", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'Fit goodness NAD(P)H', bin, "NAD(P)H X2", "SD(NAD(P)H X2)", MainTable, DataN{i}, cellIDs);
      MainTable = processAndSaveImage(FAD{9}, S_Ev, labeledMask, DispRange{"X2_FAD", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'Fit goodness FAD', bin, "FAD X2", "SD(FAD X2)", MainTable, DataN{i}, cellIDs);

 MainTable = processAndSaveImage((NADH{2} ./ (NADH{2} + FAD{2})), S_Ev, labeledMask, DispRange{"ORR", "DR"}, 5, Res, DataDIR, sanitizedFileName, 'NADHSum ORR', bin, "ORR", "SD(ORR)", MainTable, DataN{i}, cellIDs);
  

    % Calculating intensities and storing them in the table
     MainTable{DataN{i}, "NAD(P)H Intensity"} = {[regionprops(labeledMask, I_NADH, 'MeanIntensity').MeanIntensity]};
     MainTable{DataN{i}, "FAD Intensity"} = {[regionprops(labeledMask, I_FAD, 'MeanIntensity').MeanIntensity]};
    MainTable{DataN{i}, "NADH_{a_{free}}"} = {[regionprops(labeledMask, NADH{3}, 'MeanIntensity').MeanIntensity]};
    MainTable{DataN{i}, "NADH_{a_{bound}}"} = {[regionprops(labeledMask, NADH{4}, 'MeanIntensity').MeanIntensity]};
    MainTable{DataN{i}, "FAD_{a_{free}}"} = {[regionprops(labeledMask, FAD{4}, 'MeanIntensity').MeanIntensity]};
    MainTable{DataN{i}, "FAD_{a_{bound}}"} = {[regionprops(labeledMask, FAD{3}, 'MeanIntensity').MeanIntensity]};


     MainTable{DataN{i}, "NADH_{t_{free}}"} = {[regionprops(labeledMask, NADH{5}, 'MeanIntensity').MeanIntensity]};
    MainTable{DataN{i}, "NADH_{t_{bound}}"} = {[regionprops(labeledMask, NADH{6}, 'MeanIntensity').MeanIntensity]};
    MainTable{DataN{i}, "FAD_{t_{free}}"} = {[regionprops(labeledMask, FAD{6}, 'MeanIntensity').MeanIntensity]};
    MainTable{DataN{i}, "FAD_{t_{bound}}"} = {[regionprops(labeledMask, FAD{5}, 'MeanIntensity').MeanIntensity]};


    % Store RR, tau_NADH, and tau_FAD for OMI_Index calculation
    % Assuming RR corresponds to 'ORR', tau_NADH to 't_{Avg}Amp NAD(P)H', tau_FAD to 't_{Avg}Amp FAD'
    RR_values = MainTable{DataN{i}, "ORR_0"}{1};
    tau_NADH_values = MainTable{DataN{i}, "t_{Avg}_{Amp} NAD(P)H"}{1};
    tau_FAD_values = MainTable{DataN{i}, "t_{Avg}_{Amp} FAD"}{1};

    % Calculate mean values for RR, tau_NADH, and tau_FAD
    mean_RR = mean(RR_values, 'omitnan');
    mean_tau_NADH = mean(tau_NADH_values, 'omitnan');
    mean_tau_FAD = mean(tau_FAD_values, 'omitnan');

    % Calculate OMI_Index for each cell and store in MainTable
    OMI_Index = (RR_values / mean_RR) + (tau_NADH_values ./ mean_tau_NADH) - (tau_FAD_values ./ mean_tau_FAD);
    MainTable{DataN{i}, "OMI_Index"} = {OMI_Index};

    % Store OMI_Index values for all images (optional, if needed later)
    RR_values_all{end+1} = RR_values;
    tau_NADH_values_all{end+1} = tau_NADH_values;
    tau_FAD_values_all{end+1} = tau_FAD_values;

    % Create and save the OMI-Index color-coded overlay
    CreateOMIOverlay(labeledMask, OMI_Index, Res, DataDIR, sanitizedFileName);
end

% Calculate means for each cell and save the table
MeanTable = calculateCellMeans(MainTable);

GroupedTable = concatDataByGroup(MainTable, options);

MeanGroupedTable = calculateCellMeans(GroupedTable);

% Save the Main data table
save(fullfile(save_dir, ['MainTable', '.mat']), 'MainTable');

save(fullfile(save_dir, ['GroupedTable', foldername, '.mat']), 'GroupedTable');

save(fullfile(save_dir, ['MeanGroupedTable', foldername, '.mat']), 'MeanGroupedTable');

% Write the table to an Excel file
writetable(MeanGroupedTable, fullfile(save_dir, ['Mean_GroupedTable_', foldername, '.xlsx']), "WriteRowNames", true, "WriteVariableNames", true, "FileType", "spreadsheet", "UseExcel", false);
writetable(MeanTable, fullfile(save_dir, ['Mean_MainTable_', foldername, '.xlsx']), "WriteRowNames", true, "WriteVariableNames", true, "FileType", "spreadsheet", "UseExcel", false);

toc;

%% Function Definitions

function MainTable = processAndSaveImage(A, B, Mask, DispRange, K, Res, DataDIR, DataName, Title, Bin, MeanField, StdField, MainTable, rowName, cellIDs)

    [RGB, Hist, Mean, Std] = FColor(A, B, Mask, DispRange, K);
    % Create the figure and save it
    CreateFig(RGB, Mean, DispRange, Title, 'off', Res);
     saveas(gcf, fullfile(DataDIR, [DataName, '_', strrep(Title, ' ', '_')]), 'tiff');
     close(gcf); % Close the figure to free memory

    % Create and save the histogram plot
    HistPlot(Hist, Mean, DispRange, Bin, Title, 'off');
     % saveas(gcf, fullfile(DataDIR, [DataName, '_', strrep(Title, ' ', '_'), '_Histogram']), 'tiff');
     % close(gcf); % Close the figure to free memory

    % Store the calculated values and cell IDs in the MainTable
    MainTable{rowName, MeanField} = {Hist};
    MainTable{rowName, 'CellIDs'} = {cellIDs};

    % MainTable{rowName, StdField} = {Std};

end

% function [RGB, Hist2, MeanW, Std2] = FColor(A, B, Mask, DispRange, varargin)
%     % I=fftsf(B,3);
%     % I = wavelet_denoise(B);
%     I = B;
%     params = struct('diskSize', 5, 'medFilterSize', [5, 5], 'se', offsetstrel('ball', 30, 5, 10), ...
%         'clipLimit', 0.09, 'tileGridSize', [40, 40], 'minCellAreaPercentile', 10, 'watershedSensitivity', 0.5);
%     I = mat2gray(I);
%     I = wdenoise2(I);
%     I = rescale(I);
%     I = imadjust(I);
%     % I = medfilt2(I, [3, 3]);
%     background = imopen(I, params.se);
%     cleanedImage = I - background;
%     cleanedImage = medfilt2(cleanedImage, [3, 3]);
%     cleanedImage = mat2gray(cleanedImage);
%     cleanedImage(isnan(cleanedImage)) = 0;
%     cleanedImage = (cleanedImage - min(cleanedImage(:))) ./ (max(cleanedImage(:)) - min(cleanedImage(:)) + eps('single'));
%     % V3 = adapthisteq(cleanedImage);
%     % I_upsampled = adapthisteq(I_upsampled, "Distribution", "exponential");
%     % V3 = medfilt2(cleanedImage, [3, 3]);
%     V3 = imsharpen(cleanedImage);
%     Sat = ones(size(A));
%     if any(isinf(A(:)))
%         A(isinf(A)) = NaN;
%         A = fillmissing(A, "nearest");
%     end
% 
%     if mean(A(:)) < 10^(-5)
%         A = A .* 10^9;
%     end
% 
%     ROI = regionprops(Mask, A, "MeanIntensity");
%     cellMeans = [ROI.MeanIntensity];
%     Mean = mean(cellMeans);
%     Std = std(cellMeans);
%     A(A > Mean + 1.5 * Std) = Mean + 1.5 * Std;
%     A(A < Mean - 1.5 * Std) = Mean - 1.5 * Std;
%     % if length(varargin) == 1
%     %     K = varargin{1};
%     %     A = imboxfilt(A, K);
%     % end
%     DataRange = [min(A(:)), max(A(:))];
%     Scale = range(DataRange) / range(DispRange);
%     minV = (DataRange(1) - DispRange(1)) / range(DispRange);
%     A_N = rescale(A);
%     A_N2 = (A_N .* Scale) + minV;
%     A_N2(A_N2 < 0) = 0;
%     A_N2(A_N2 > 1) = 1;
%     A_N_I = (1 - A_N2) .* 0.7031;
% 
%     HSV = cat(3, A_N_I, Sat, V3 .* 1);
%     RGB = hsv2rgb(HSV);
%     RGB(isnan(RGB)) = 0;
% 
%     Hist2 = cellMeans;
%     MeanW = Mean;
%     Std2 = Std;
% 
% %     %Weighted mean
% % 
% % A_ROI=A(logical(C));
% % B_ROI=B(logical(C));
% % MeanW=mean(A_ROI,Weights=B_ROI);
% 
% 
% 
% 
% end
% 

% function [RGB, Hist2, MeanW, Std2] = FColor(A, B, Mask, DispRange, varargin)
%     % Apply preprocessing steps to the lifetime image (A)
%     I = B; % Intensity image
%     params = struct('diskSize', 5, 'medFilterSize', [5, 5], 'se', offsetstrel('ball', 30, 5, 10), ...
%         'clipLimit', 0.09, 'tileGridSize', [40, 40], 'minCellAreaPercentile', 10, 'watershedSensitivity', 0.5);
% 
%     % Normalize and clean the intensity image
%     I = mat2gray(I);
%     I = wdenoise2(I);
%     I = rescale(I);
%     I = imadjust(I);
%     background = imopen(I, params.se);
%     cleanedImage = I - background;
%     cleanedImage = medfilt2(cleanedImage, [3, 3]);
%     cleanedImage = mat2gray(cleanedImage);
%     cleanedImage(isnan(cleanedImage)) = 0;
%     cleanedImage = (cleanedImage - min(cleanedImage(:))) ./ (max(cleanedImage(:)) - min(cleanedImage(:)) + eps('single'));
%     V3 = imsharpen(cleanedImage);
% 
%     % Ensure 'A' does not contain Inf values
%     if any(isinf(A(:)))
%         A(isinf(A)) = NaN;
%         A = fillmissing(A, "nearest");
%     end
% 
%     % Scale 'A' if needed
%     if mean(A(:)) < 10^(-5)
%         A = A .* 10^9;
%     end
% 
%     % Compute weighted mean for each cell/ROI
%     ROIs = regionprops(Mask, A, 'PixelValues');
%     weights = regionprops(Mask, B, 'PixelValues'); % Weights based on intensity image (B)
%     cellMeans = cellfun(@(x, w) sum(x .* w) / sum(w), {ROIs.PixelValues}, {weights.PixelValues});
% 
%     % Overall mean and standard deviation of the cell means
%     MeanW = mean(cellMeans);
%     Std2 = std(cellMeans);
% 
%     % Clip values in 'A' to within 2 standard deviations for better visualization
%     A(A > MeanW + 2 * Std2) = MeanW + 2 * Std2;
%     A(A < MeanW - 2 * Std2) = MeanW - 2 * Std2;
% 
%     % Normalize 'A' for RGB visualization
%     DataRange = [min(A(:)), max(A(:))];
%     Scale = range(DataRange) / range(DispRange);
%     minV = (DataRange(1) - DispRange(1)) / range(DispRange);
%     A_N = rescale(A);
%     A_N2 = (A_N .* Scale) + minV;
%     A_N2(A_N2 < 0) = 0;
%     A_N2(A_N2 > 1) = 1;
%     A_N_I = (1 - A_N2) .* 0.7031;
% 
%     % Create RGB image using HSV color space
%     Sat = ones(size(A));
%     HSV = cat(3, A_N_I, Sat, V3 .* 1);
%     RGB = hsv2rgb(HSV);
%     RGB(isnan(RGB)) = 0;
% 
%     % Output histogram values
%     Hist2 = cellMeans;
% end
% 

function [RGB, Hist2, MeanW, Std2] = FColor(A, B, Mask, DispRange, varargin)
    % Apply preprocessing steps to the lifetime image (A)
     I = B; % Intensity image
        % I = removeStripeNoise(B);

       % I = remove_periodic_noise(B);

    params = struct('diskSize', 5, 'medFilterSize', [5, 5], 'se', offsetstrel('ball', 30, 6,10), ...
        'clipLimit', 0.09, 'tileGridSize', [40, 40], 'minCellAreaPercentile', 10, 'watershedSensitivity', 0.5);
    
    % Normalize and clean the intensity image
    % I = mat2gray(I);
    % I = wdenoise2(I);
    % I = rescale(I);
    % I = imadjust(I);
    % background = imopen(I, params.se);
    % cleanedImage = I - background;
    % cleanedImage = medfilt2(cleanedImage, [3, 3]);
    % cleanedImage = mat2gray(cleanedImage);
    % cleanedImage(isnan(cleanedImage)) = 0;
    % cleanedImage = (cleanedImage - min(cleanedImage(:))) ./ (max(cleanedImage(:)) - min(cleanedImage(:)) + eps('single'));
     % V3 = imsharpen(cleanedImage);

 I = mat2gray(I);
    I = wdenoise2(I);
    I = rescale(I);
    I = imadjust(I);
    background = imopen(I, params.se);
    cleanedImage = I - background;
    cleanedImage = imnlmfilt(cleanedImage, 'DegreeOfSmoothing', 0.01);

     cleanedImage=adapthisteq(cleanedImage,"ClipLimit",0.005,"NumTiles",[5 5]);

    cleanedImage = mat2gray(cleanedImage);
    cleanedImage(isnan(cleanedImage)) = 0;
    cleanedImage = (cleanedImage - min(cleanedImage(:))) ./ (max(cleanedImage(:)) - min(cleanedImage(:)) + eps('single'));
     I_final = imsharpen(cleanedImage);
   %   I_final = rescale(I_final);
   % I_final = imadjust(I_final);
    % Final resize
    I_final = imresize(I_final, 2, "bicubic");



%  % Rescale the image
%     I2 = rescale(I);
%     % Preprocessing steps
%    se = strel('disk',5);
%         I2=imtophat(I2,se);
% 
%     % 1. Denoising using Non-Local Means Filter
%     I_nlmdenoised = imnlmfilt(I2, 'DegreeOfSmoothing', 0.01);
%     % 3. Adaptive Histogram Equalization (CLAHE)
%     I_clahe = adapthisteq(I_nlmdenoised, 'ClipLimit', 0.001, 'Distribution', 'rayleigh', 'NumTiles', [5 5]);
%     % 4. Intensity Rescaling
%     I_rescaled = mat2gray(I_clahe);
%     % 5. Edge Enhancement using Laplacian of Gaussian (LoG) Filtering
%     sigma = 2; % Adjust sigma as needed
%     h = fspecial('log', [10 10], sigma);
%     I_log = imfilter(I_rescaled, h, "replicate");
%     I_enhanced = I_rescaled - I_log;
%     % 6. Unsharp Masking
%     I_sharp = imsharpen(I_enhanced, 'Radius', 2, 'Amount', 1);
%     % 7. Background Subtraction
%     background = imopen(I_sharp, strel('disk', 5));
%     I_background_subtracted = I_sharp - background;
% 
%           I_background_subtracted=imadjust(I_background_subtracted,stretchlim(I_background_subtracted),[0 1],1.2);
% % I_background_subtracted=imtophat(I_background_subtracted,se);
%     % 8. Final Enhancements
%     I_final = adapthisteq(I_background_subtracted, "Range", "full","ClipLimit",0.001,"NumTiles",[5 5]);
%       % I_final=medfilt2(I_final);
%       I_final = imnlmfilt(I_final, 'DegreeOfSmoothing', 0.05);


    % 8. Final Enhancements
    % I_final = adapthisteq(I_background_subtracted, "Range", "full");
      % I_final=imadjust(I_final,stretchlim(I_final),[]);
    % I_final = imresize(I_final,2,"bicubic");

 % % % Rescale the image
 % %    I2 = rescale(I);
 % % 
 % %    % Preprocessing steps
 % %    % 1. Denoising using Non-Local Means Filter
 % %    I_nlmdenoised = imnlmfilt(I2, 'DegreeOfSmoothing', 0.01);
 % % 
 % %    % % 2. Logarithmic Transformation to Compress Bright Areas
 % %    % % Suppress very bright areas while keeping structural details
 % %    I_logTransformed = log1p(I_nlmdenoised); % Apply log transformation
 % %      I_logTransformed = rescale(I_logTransformed); % Rescale to [0,1] range
 % %    % 4. Adaptive Histogram Equalization (CLAHE)
 % %    I_clahe = adapthisteq(I_logTransformed, 'ClipLimit', 0.001, 'Distribution', 'uniform', 'NumTiles', [15 15]);
 % % 
 % %    % 5. Intensity Rescaling
 % %    I_rescaled = mat2gray(I_clahe);
 % % 
 % %    % 6. Edge Enhancement using Laplacian of Gaussian (LoG) Filtering
 % %    sigma = 2; % Adjust sigma as needed
 % %    h = fspecial('log', [10 10], sigma);
 % %    I_log = imfilter(I_rescaled, h, "replicate");
 % %    I_enhanced = I_rescaled - I_log;
 % % 
 % %    % 7. Unsharp Masking
 % %    I_sharp = imsharpen(I_enhanced, 'Radius', 2, 'Amount', 1);
 % % 
 % %    % 8. Background Subtraction
 % %    background = imopen(I_sharp, strel('disk', 5));
 % %    I_background_subtracted = I_sharp - background;
 % % 
 % %    % % 9. Final Enhancements
 % %    % I_final = adapthisteq(I_background_subtracted, "Range", "full");
 % %    % I_final = imresize(I_final, 2, "bicubic");
 % %    % 
 % %    % ---- POST-PROCESSING: INTENSITY CORRECTION ----
 % %    % Compute histogram and analyze intensity distribution
 % %    pixelValues = I_background_subtracted(:);
 % %    histThreshold = 0.10; % Threshold for detecting significant deviation
 % %    intensityDeviation = prctile(pixelValues, 99) - median(pixelValues);
 % % 
 % %    if intensityDeviation > histThreshold
 % %        % Identify intensity range of the majority of cells
 % %        lowerPercentile = prctile(pixelValues, 10); % 10th percentile
 % %        upperPercentile = prctile(pixelValues, 70); % 95th percentile
 % %        maxIntensity = prctile(pixelValues, 99); % Keep very bright areas unchanged
 % % 
 % %        % Adjust intensity range while preserving very bright areas
 % %        mask = (I_background_subtracted >= lowerPercentile) & (I_background_subtracted <= upperPercentile);
 % %        I_corrected = I_background_subtracted;
 % %        I_corrected(mask) = rescale(I_background_subtracted(mask), lowerPercentile, upperPercentile);
 % %        I_corrected(I_background_subtracted > maxIntensity) = maxIntensity; % Keep bright areas unchanged
 % % 
 % %        % Replace original image with corrected image
 % %        I_final = I_corrected;
 % % 
 % %   % 9. Final Enhancements
 % %      % I_final = adapthisteq(I_final, "Range", "full");
 % % 
 % % 
 % %        I_final = adapthisteq(I_final, 'ClipLimit', 0.01, 'Distribution', 'uniform', 'NumTiles', [30 30]);
 % % 
 % % 
 % % 
 % %    I_final = imresize(I_final, 2, "bicubic");
 % % 
 % %    end




    % Ensure 'A' does not contain Inf values
    if any(isinf(A(:)))
        A(isinf(A)) = NaN;
        A = fillmissing(A, "nearest");
    end
    
    % Scale 'A' if needed
    if mean(A(:)) < 10^(-5)
        A = A .* 10^9;
    end
    

    % % Compute weighted mean for each cell/ROI
    % ROIs = regionprops(Mask, A, 'PixelValues');
    % weights = regionprops(Mask, B, 'PixelValues'); % Weights based on intensity image (B)
    % cellMeans = cellfun(@(x, w) sum(x .* w) / sum(w), {ROIs.PixelValues}, {weights.PixelValues});
    % 
    % % Overall mean and standard deviation of the cell means
    % MeanW = mean(cellMeans);
    % Std2 = std(cellMeans);
    

    % Normal average

    ROI = regionprops(Mask, A, "MeanIntensity");
     cellMeans = [ROI.MeanIntensity];
     MeanW = mean(cellMeans);
     Std2 = std(cellMeans);


    %     % % Compute median for each cell/ROI
    %  ROIs = regionprops(Mask, A, 'PixelValues');
    % % weights = regionprops(Mask, B, 'PixelValues'); % Weights based on intensity image (B)
    %  cellMeans = cellfun(@median , {ROIs.PixelValues});
    % % 
    % % % Overall mean and standard deviation of the cell means
    %  MeanW = median(cellMeans);
    %  Std2 = std(cellMeans);
    







    % Imresize A
    A=imresize(A,2,"bicubic");
    A=medfilt2(A,[5 5]);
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
    HSV = cat(3, A_N_I, Sat, I_final .* 1.1);
    RGB = hsv2rgb(HSV);
    RGB(isnan(RGB)) = 0;
    
    % Output histogram values
    Hist2 = cellMeans;
end




function [SnrValues] = SNR(I, Mask)
    % Initialize variables
    numROIs = max(Mask(:),[],"omitnan");
    SnrValues = zeros(1, numROIs);

    % Calculate SNR for each ROI
    for i = 1:numROIs
        ROI = (I(Mask == i));
        I_min = min(ROI(:),[],"omitnan");
        I_max = max(ROI(:),[],"omitnan");
        Std_I = std(ROI(:));
        SnrValues(i) = (10 * log10((I_max - I_min) / Std_I));
    end
    SnrValues = single(SnrValues);
end

function HistPlot(Hist, Mean, DispRange, Bin, Title, Visibility)
    % Split the title string by '&'
    stg = strsplit(Title, '&');

    % Ensure stg has at least two elements
    if numel(stg) < 2
        stg{2} = ''; % Provide a default second element if missing
    end

    % Calculate the bin resolution and range
    res = range(DispRange) / Bin;
    Res2 = DispRange(1):res:DispRange(2);

    % Create figure
    figure1 = figure('Visible', Visibility);

    % Create axes
    axes1 = axes('Parent', figure1);
    hold(axes1, 'on');

    % Create histogram
    histogram(Hist, 'Parent', axes1, "BinEdges", Res2);

    % Create ylabel
    ylabel('Counts', 'FontSize', 10);

    % Create xlabel
    xlabel(stg{2}, 'FontSize', 10);

    % Create title
    title([stg{1}, ' histogram, Mean_{ROI}= ', num2str(Mean)], 'FontSize', 10);

    box(axes1, 'on');
    hold(axes1, 'off');

    % Set the remaining axes properties
    set(axes1, 'FontSize', 10);
end

function table_mean = calculateCellMeans(MainTable)
    % Remove CellIDs columns from the input table
    varNames = MainTable.Properties.VariableNames;
    cellIDsCols = contains(varNames, '_CellIDs');
    MainTable = MainTable(:, ~cellIDsCols);

    % Define the mean function for cell arrays
    meanFunc = @(x) mean(flattenCellArray(x));
    % Define the sum function for cell arrays
    sumFunc = @(x) sum(flattenCellArray(x));

    % Initialize the output table with the same properties as the input table
    table_mean = MainTable;

    % Loop through each variable and row to calculate means or sums
    for varIdx = 1:width(MainTable)
        for rowIdx = 1:height(MainTable)
            cellData = MainTable{rowIdx, varIdx};
            % Check if cellData is a non-empty cell array
            if iscell(cellData) && ~isempty(cellData)
                % Check if the current variable is "CellNumber" or "OMI_Index"
                if strcmp(MainTable.Properties.VariableNames{varIdx}, 'CellNumber')
                    % Convert the cell contents to a numeric array and calculate the sum
                    table_mean{rowIdx, varIdx} = {sumFunc(cellData)};
                elseif strcmp(MainTable.Properties.VariableNames{varIdx}, 'OMI_Index')
                    % For OMI_Index, calculate the mean directly
                    table_mean{rowIdx, varIdx} = {meanFunc(cellData)};
                else
                    % Convert the cell contents to a numeric array and calculate the mean
                    table_mean{rowIdx, varIdx} = {meanFunc(cellData)};
                end
            elseif isnumeric(cellData)
                % If it's already a numeric value, keep it as is
                table_mean{rowIdx, varIdx} = cellData;
            else
                % Handle empty cells or non-numeric data
                table_mean{rowIdx, varIdx} = {NaN};
            end
        end
    end

    % Ensure variable names and row names are the same as the input table
    table_mean.Properties.VariableNames = MainTable.Properties.VariableNames;
    table_mean.Properties.RowNames = MainTable.Properties.RowNames;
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

function CreateFig(cdata1, Mean, Disp, Title, Visibility, Res)
    figure1 = figure('Visible', Visibility);
    axes1 = axes('Parent', figure1);
    hold(axes1, 'on');
    image(cdata1, 'Parent', axes1, 'CDataMapping', 'scaled');
    ylabel('y (\mum)', 'FontSize', 10);
    xlabel('x (\mum)', 'FontSize', 10);
    title([Title, ' , Mean_{ROI}=', num2str(Mean)], 'FontSize', 10);

    Sx = size(cdata1, 2);
    Sy = size(cdata1, 1);
    xlim(axes1, [0.5, Sx + 0.5]);
    ylim(axes1, [0.5, Sy + 0.5]);
    pbaspect(axes1, [Sx Sy 1]);
    box(axes1, 'on');
    axis(axes1, 'ij');
    hold(axes1, 'off');
    set(axes1, 'CLim', Disp, 'FontName', 'Calibri', 'FontSize', 10, 'Layer', 'top', ...
        'XTick', [1, Sx / 4, 2 * Sx / 4, 3 * Sx / 4, Sx], ...
        'XTickLabel', {num2str(0 * Res), num2str(0.25 * Sx * Res), num2str(0.5 * Sx * Res), num2str(0.75 * Sx * Res), num2str(Sx * Res)}, ...
        'YTick', [1, Sy / 4, 2 * Sy / 4, 3 * Sy / 4, Sy], ...
        'YTickLabel', {num2str(Sy * Res), num2str(0.75 * Sy * Res), num2str(0.5 * Sy * Res), num2str(0.25 * Sy * Res), num2str(0 * Res)});
    colorbar(axes1, 'FontSize', 10);
end

function sortedT = sortTableByKeywords(T)
    % sortTableByKeywords sorts a table based on the keywords in the row names
    % with special grouping for 'Ctrl' followed by 'PBM' when other keywords match,
    % ignoring the PDx term where x is a number.
    % Input:
    %   T      - A MATLAB table with row names that include keywords separated by '-'
    %            and ending with a numeric suffix after '_'

    % Output:
    %   sortedT - The input table sorted by groups based on keywords, with Ctrl entries
    %             preceding PBM entries for matching keyword groups.

    % Obtain labels from the row names of the table
    labels = T.Properties.RowNames;

    % Extract keywords from each label, ignoring numerical suffixes
    labelsWithoutNumbers = cellfun(@(x) strtok(x, '_'), labels, 'UniformOutput', false);

    % Now split by hyphen to separate into keywords
    keywords = cellfun(@(x) strsplit(x, '-'), labelsWithoutNumbers, 'UniformOutput', false);

    % Filter out any 'PDx' keywords where x is a number
    keywords = cellfun(@(x) x(~startsWith(x, 'PD')), keywords, 'UniformOutput', false);

    % Filter out any '808nm' keywords where x is a number
    keywords = cellfun(@(x) x(~startsWith(x, '808nm')), keywords, 'UniformOutput', false);

    % Create sortable group identifiers by sorting keywords (excluding Ctrl or PBM)
    groupIdentifiers = cellfun(@(x) strjoin(sort(x(2:end)), '-'), keywords, 'UniformOutput', false);

    % Determine if the label is 'Ctrl' or 'PBM'
    typeIdentifiers = cellfun(@(x) x{1}, keywords, 'UniformOutput', false);

    % Map 'Ctrl' to 1 and 'PBM' to 2 for sorting
    typeCodes = strcmp(typeIdentifiers, 'PBM') + 1; % Ctrl = 1, PBM = 2

    % Find unique groups and assign each row to a group
    [uniqueGroups, ~, groupIndices] = unique(groupIdentifiers);

    % Combine type codes and group indices to form a sortable matrix
    sortMatrix = [groupIndices, typeCodes];

    % Sort rows first by group index, then by type code within each group
    [~, sortIndex] = sortrows(sortMatrix, [1 2]);
    sortedT = T(sortIndex, :);
end

function GroupedTable = concatDataByGroup(MainTable, options)
    % concatDataByGroup - Concatenate data by group based on row names
    %
    % Input:
    % MainTable: Table containing the data to be concatenated
    % options: Struct containing the following fields:
    %   - TokensToRemove: Cell array of regex patterns for tokens to be removed from row names
    %   - Delimiter: Delimiter used to split the row names
    %   - GroupingKeywords: Cell array of keywords used for grouping
    %
    % Output:
    % GroupedTable: Table with concatenated data for each group

    % Set default values if not provided
    if ~isfield(options, 'TokensToRemove')
        options.TokensToRemove = {'PD\d+', '_\d+$'};
    end
    if ~isfield(options, 'Delimiter')
        options.Delimiter = '-';
    end
    if ~isfield(options, 'GroupingKeywords')
        options.GroupingKeywords = {};
    end

    % Get variable names and sorted row names
    varNames = MainTable.Properties.VariableNames;
    RowNames = MainTable.Properties.RowNames;

    % Extract keywords and create group identifiers
    numRows = numel(RowNames);
    groupIdentifiers = cell(numRows, 1);

    for k = 1:numRows
        % Split the row name by the specified delimiter
        tokens = strsplit(RowNames{k}, options.Delimiter);

        % Initialize groupIdentifier
        groupIdentifier = '';

        % Flag to check if any keyword matched
        keywordMatched = false;

        % Iterate through tokens and build groupIdentifier
        for i = 1:length(tokens)
            token = tokens{i};

            % Check if token matches any grouping keyword
            if any(strcmp(token, options.GroupingKeywords))
                groupIdentifier = [groupIdentifier, token, options.Delimiter];
                keywordMatched = true;
            elseif ~isempty(regexp(token, '\d+%', 'once')) || ~isempty(regexp(token, '\d+h', 'once'))
                % Special handling for percentage and hour tokens
                groupIdentifier = [groupIdentifier, token, options.Delimiter];
                keywordMatched = true;
            end
        end

        % If no keyword matched, use the original row name
        if ~keywordMatched
            groupIdentifiers{k} = RowNames{k};
        else
            % Remove trailing delimiter
            groupIdentifier = regexprep(groupIdentifier, ['\', options.Delimiter, '$'], '');

            % Apply TokensToRemove
            for i = 1:length(options.TokensToRemove)
                groupIdentifier = regexprep(groupIdentifier, options.TokensToRemove{i}, '');
            end

            groupIdentifiers{k} = strtrim(groupIdentifier);
        end
    end

    % Find unique groups and their indices
    [uniqueGroups, ~, groupIndices] = unique(groupIdentifiers);

    % Preallocate a cell array to store the concatenated data for each group
    numGroups = numel(uniqueGroups);
    numVars = numel(varNames);
    concatDataByGroup = cell(numGroups, numVars);

    % Iterate over each unique group and each variable
    for i = 1:numGroups
        % Get the indices of rows belonging to the current group
        currentGroupIndices = (groupIndices == i);

        for j = 1:numVars
            % Get the data for the current variable and group
            varData = MainTable{currentGroupIndices, j};

            % Check if the data is a cell array
            if iscell(varData)
                % Concatenate the cell array elements into a single array
                concatDataByGroup{i, j} = [varData{:}];
            else
                % If not a cell array, assign the data as is
                concatDataByGroup{i, j} = varData;
            end
        end
    end

    % Create a new table with the concatenated data for each group
    GroupedTable = array2table(concatDataByGroup, 'VariableNames', varNames, 'RowNames', uniqueGroups);
end

function groupIdentifiers = defaultGrouping(rowNames, delimiter, tokensToRemove)
    % Default grouping function
    numRows = numel(rowNames);
    groupIdentifiers = cell(numRows, 1);

    for k = 1:numRows
        tokens = strsplit(strtok(rowNames{k}, '_'), delimiter);
        filteredTokens = tokens(~startsWith(tokens, tokensToRemove));
        groupIdentifiers{k} = strjoin(filteredTokens, delimiter);
    end
end

function concatenatedData = defaultConcatenation(varData)
    % Default concatenation function
    if iscell(varData)
        concatenatedData = [varData{:}];
    else
        concatenatedData = varData;
    end
end

% TEST SEGMENTATION functions -------------

% function [labeledMask, Overlay, numCells, Areas, cellIDs] = SegMent(I_raw, imageID, FOV)
%     % SegMent - Segment cells using Cellpose with area and raw intensity thresholds
%     %
%     % Inputs:
%     %   I_raw   - Input image (raw grayscale, e.g., 32-bit with raw pixel values)
%     %   imageID - Identifier for the image (string)
%     %   FOV     - Field of View in micrometers (scalar)
%     %
%     % Outputs:
%     %   labeledMask - Labeled mask of segmented cells
%     %   Overlay     - Overlay image with cell labels
%     %   numCells    - Number of cells detected
%     %   Areas       - Areas of the detected cells
%     %   cellIDs     - Cell identifiers
% 
%     % Define parameters for the segmentation process
%     params = struct('upsampleFactor', 1, ...
%         'clipLimit', 0.001, ...
%         'tileGridSize', [10, 10], ...
%         'cellposeDiameter', 35, ...
%         'cellposeMinSize', 3, ...
%         'cellposeFlowThreshold', 1.5, ...
%         'cellposeCellProbThreshold', 0.1, ...
%         'erosionDiskSize', 0, ...
%         'minCellArea', 15, ...       % Minimum cell area in pixels
%         'maxCellArea', 400, ...     % Maximum cell area in pixels
%         'minCellIntensity', 400, ... % Minimum cell mean intensity (raw value)
%         'maxCellIntensity', 3500 ... % Maximum cell mean intensity (raw value)
%         );
% 
%     % Calculate pixel size based on FOV (assuming square image)
%     [height, ~] = size(I_raw);
%     pixelSize = FOV / height;
% 
%     % Adjust cellpose diameter based on pixel size
%     adjustedDiameter = round(params.cellposeDiameter / pixelSize);
% 
%     % --- Preprocessing Steps ---
% 
%     % Create a copy of the raw image for preprocessing
%     I = I_raw;
% 
%     % Apply anisotropic diffusion filtering for edge-preserving smoothing
%     [gradThresh, numIter] = imdiffuseest(I, "ConductionMethod", "quadratic");
%     I = imdiffusefilt(I, 'GradientThreshold', gradThresh, 'NumberOfIterations', numIter);
% 
%     % Apply intensity normalization and adjustment for segmentation
%     I = rescale(I); % Rescale intensity to [0, 1] for processing
%     I = imadjust(I);
%     I = imadjust(I, stretchlim(I), [0 1], 1);
% 
%     % Background subtraction using morphological opening
%     background = imopen(I, offsetstrel('ball', 40, 5, 10));
%     I = I - background;
% 
%     % Apply anisotropic diffusion filtering again
%     [gradThresh, numIter] = imdiffuseest(I, "ConductionMethod", "quadratic");
%     I = imdiffusefilt(I, 'GradientThreshold', gradThresh, 'NumberOfIterations', numIter);
% 
%     % Apply adaptive histogram equalization for local contrast enhancement
%     I = adapthisteq(I, 'ClipLimit', params.clipLimit, 'NumTiles', params.tileGridSize);
% 
%     % Prepare the image for segmentation
%     cleanedImage = double(I);
% 
%     % --- Cellpose Segmentation ---
% 
%     % Configure Cellpose object with parameters
%     cp = cellpose("Model", "cyto", "ExecutionEnvironment", "auto", "UseEnsemble", false);
% 
%     % Perform segmentation using Cellpose
%     labeledMask = cp.segmentCells2D(cleanedImage, ...
%         'ImageCellDiameter', adjustedDiameter, ...
%         'CellThreshold', params.cellposeCellProbThreshold, ...
%         'FlowErrorThreshold', params.cellposeFlowThreshold);
% 
%     % --- Post-processing Steps ---
% 
%      % % Optional: Apply slight dilation post-watershed to reconnect small gaps
%       labeledMask = imdilate(labeledMask, strel('disk', params.erosionDiskSize));
% 
% 
% 
% 
%     % Apply watershed transform to separate touching cells
%     D = -bwdist(~labeledMask);
%     D_smoothed = imhmin(D, 1); % Suppress shallow minima (adjust value if needed)
%     Ld = watershed(D_smoothed);
%     labeledMask(Ld == 0) = 0;
% 
%     % Remove small objects (noise)
%     minSizeInPixels = round(params.cellposeMinSize / pixelSize);
%     labeledMask = bwareaopen(labeledMask, minSizeInPixels);
% 
%     % Optional: Apply slight dilation post-watershed to reconnect small gaps
%     % if params.erosionDiskSize > 0
%     %     labeledMask = imdilate(labeledMask, strel('disk', params.erosionDiskSize));
%     % end
% 
%     % Fill holes in the segmented regions
%     labeledMask = imfill(labeledMask, 'holes');
% 
%     % Re-label the mask to ensure sequential numbering starting from 1
%     labeledMask = bwlabel(labeledMask);
% 
%     % --- Filtering Based on Area and Raw Intensity ---
% 
%     % Get connected components
%     CC_initial = bwconncomp(labeledMask);
% 
%     % Calculate cell areas
%     cellAreas = cellfun(@numel, CC_initial.PixelIdxList);
% 
%     % Filter cells by area using fixed thresholds
%     validCellsByArea = cellAreas >= params.minCellArea & cellAreas <= params.maxCellArea;
% 
%     % Create a mask for cells with valid areas
%     labeledMaskAreaFiltered = labelmatrix(CC_initial);
%     validAreaMask = ismember(labeledMaskAreaFiltered, find(validCellsByArea));
% 
%     % Calculate mean intensity for each connected component in the area-filtered mask
%     validCC = bwconncomp(validAreaMask);
%     cellMeanValues = regionprops(validCC, I_raw, 'MeanIntensity'); % Use raw image
%     cellMeanValues = [cellMeanValues.MeanIntensity];
% 
%     % Filter cells by intensity using fixed thresholds (raw intensity values)
%     validCellsByIntensity = cellMeanValues >= params.minCellIntensity & cellMeanValues <= params.maxCellIntensity;
% 
%     % Create final mask based on area and intensity filtering
%     finalValidMask = ismember(labelmatrix(validCC), find(validCellsByIntensity));
% 
%     % Create the final connected components after all filtering
%     finalCC = bwconncomp(finalValidMask);
% 
%     % Label the final connected components
%     labeledMask = labelmatrix(finalCC);
% 
%     % --- Output Generation ---
% 
%     % Create overlay image using the preprocessed image for visualization
%     Overlay = labeloverlay(rescale(I_raw), labeledMask, "Transparency", 0.6);
% 
%     % Calculate ROI areas
%     ROI = regionprops(labeledMask, 'Area');
%     Areas = single([ROI.Area]);
% 
%     % Update the number of valid cells
%     numCells = numel(unique(labeledMask)) - 1;
% 
%     % Generate unique cell IDs
%     cellIDs = arrayfun(@(x) sprintf('%s_cell%d', imageID, x), 1:numCells, 'UniformOutput', false);
% end

function [labeledMask, Overlay, numCells, Areas, cellIDs, Eccentricity, Circularity] = SegMent(I_raw, imageID, FOV, segmentation_params)
    % SegMent - Segment cells using Cellpose with area and raw intensity thresholds
    %
    % Inputs:
    %   I_raw             - Input image (raw grayscale, e.g., 32-bit with raw pixel values)
    %   imageID           - Identifier for the image (string)
    %   FOV               - Field of View in micrometers (scalar)
    %   segmentation_params - Struct containing segmentation parameters
    %
    % Outputs:
    %   labeledMask - Labeled mask of segmented cells
    %   Overlay     - Overlay image with cell labels
    %   numCells    - Number of cells detected
    %   Areas       - Areas of the detected cells
    %   cellIDs     - Cell identifiers

    % Extract parameters from segmentation_params
    upsampleFactor = segmentation_params.upsampleFactor;
    clipLimit = segmentation_params.clipLimit;
    tileGridSize = segmentation_params.tileGridSize;
    cellposeDiameter = segmentation_params.cellposeDiameter;
    cellposeMinSize = segmentation_params.cellposeMinSize;
    cellposeFlowThreshold = segmentation_params.cellposeFlowThreshold;
    cellposeCellProbThreshold = segmentation_params.cellposeCellProbThreshold;
    erosionDiskSize = segmentation_params.erosionDiskSize;
    minCellArea = segmentation_params.minCellArea;
    maxCellArea = segmentation_params.maxCellArea;
    minCellIntensity = segmentation_params.minCellIntensity;
    maxCellIntensity = segmentation_params.maxCellIntensity;

    % Calculate pixel size based on FOV (assuming square image)
    [height, ~] = size(I_raw);
    pixelSize = FOV / height;

    % Adjust cellpose diameter based on pixel size
    adjustedDiameter = round(cellposeDiameter / pixelSize);

    % --- Preprocessing Steps ---
    % Create a copy of the raw image for preprocessing
       % I = I_raw;

          % I_raw = removeStripeNoise(I_raw);

        % I_raw = remove_periodic_noise(I_raw);
        
    
    % Continue with existing processing...
       I = I_raw;

    % Apply anisotropic diffusion filtering for edge-preserving smoothing
    [gradThresh, numIter] = imdiffuseest(I, "ConductionMethod", "quadratic");
    I = imdiffusefilt(I, 'GradientThreshold', gradThresh, 'NumberOfIterations', numIter);

    % Apply intensity normalization and adjustment for segmentation
    I = rescale(I); % Rescale intensity to [0, 1] for processing
    I = imadjust(I);
    I = imadjust(I, stretchlim(I), [0 1], 1);

    % Background subtraction using morphological opening
    background = imopen(I, offsetstrel('ball', 40, 5, 10));
    I = I - background;

    I = imnlmfilt(I, 'DegreeOfSmoothing', 0.01);

    % Apply anisotropic diffusion filtering again
    [gradThresh, numIter] = imdiffuseest(I, "ConductionMethod", "quadratic");
    I = imdiffusefilt(I, 'GradientThreshold', gradThresh, 'NumberOfIterations', numIter);

    % Apply adaptive histogram equalization for local contrast enhancement
    I = adapthisteq(I, 'ClipLimit', clipLimit, 'NumTiles', tileGridSize);


   

    % Prepare the image for segmentation
    cleanedImage = double(I);


%     % Obtained from FColor funciton:
% 
%    params = struct('diskSize', 5, 'medFilterSize', [5, 5], 'se', offsetstrel('ball', 30, 5), ...
%         'clipLimit', 0.09, 'tileGridSize', [40, 40], 'minCellAreaPercentile', 10, 'watershedSensitivity', 0.5);
% 
% 
% I = mat2gray(I_raw);
%     I = wdenoise2(I);
%     I = rescale(I);
%     I = imadjust(I);
%     background = imopen(I, params.se);
%     cleanedImage = I - background;
%     cleanedImage = imnlmfilt(cleanedImage, 'DegreeOfSmoothing', 0.01);
% 
%      cleanedImage=adapthisteq(cleanedImage,"ClipLimit",0.01,"NumTiles",[5 5]);
% 
%     cleanedImage = mat2gray(cleanedImage);
%     cleanedImage(isnan(cleanedImage)) = 0;
%     cleanedImage = (cleanedImage - min(cleanedImage(:))) ./ (max(cleanedImage(:)) - min(cleanedImage(:)) + eps('single'));
%      cleanedImage = imsharpen(cleanedImage);

%     % Final resize
%      % I_final = imresize(I_final, 2, "bicubic");








    % --- Cellpose Segmentation ---
    % Configure Cellpose object with parameters
    cp = cellpose("Model", "cyto", "ExecutionEnvironment", "auto", "UseEnsemble", false);

    % Perform segmentation using Cellpose
    labeledMask = cp.segmentCells2D(cleanedImage, ...
        'ImageCellDiameter', adjustedDiameter, ...
        'CellThreshold', cellposeCellProbThreshold, ...
        'FlowErrorThreshold', cellposeFlowThreshold);

    % --- Post-processing Steps ---
    % Apply watershed transform to separate touching cells
    % D = -bwdist(~labeledMask);
    % D_smoothed = imhmin(D, 1); % Suppress shallow minima (adjust value if needed)
    % Ld = watershed(D_smoothed);
    % labeledMask(Ld == 0) = 0;

    % Remove small objects (noise)
    minSizeInPixels = round(cellposeMinSize / pixelSize);
    labeledMask = bwareaopen(labeledMask, minSizeInPixels);

    % Optional: Apply slight dilation post-watershed to reconnect small gaps
    if erosionDiskSize > 0
        labeledMask = imdilate(labeledMask, strel('disk', erosionDiskSize));
    end

    % Fill holes in the segmented regions
    labeledMask = imfill(labeledMask, 'holes');

    % Re-label the mask to ensure sequential numbering starting from 1
    labeledMask = bwlabel(labeledMask);

    % --- Filtering Based on Area and Raw Intensity ---
    % Get connected components
    CC_initial = bwconncomp(labeledMask);

    % Calculate cell areas
    cellAreas = cellfun(@numel, CC_initial.PixelIdxList);

    % Filter cells by area using fixed thresholds
    validCellsByArea = cellAreas >= minCellArea & cellAreas <= maxCellArea;

    % Create a mask for cells with valid areas
    labeledMaskAreaFiltered = labelmatrix(CC_initial);
    validAreaMask = ismember(labeledMaskAreaFiltered, find(validCellsByArea));

    % Calculate mean intensity for each connected component in the area-filtered mask
    validCC = bwconncomp(validAreaMask);
    cellMeanValues = regionprops(validCC, I_raw, 'MeanIntensity'); % Use raw image
    cellMeanValues = [cellMeanValues.MeanIntensity];

    % Filter cells by intensity using fixed thresholds (raw intensity values)
    validCellsByIntensity = cellMeanValues >= minCellIntensity & cellMeanValues <= maxCellIntensity;

    % Create final mask based on area and intensity filtering
    finalValidMask = ismember(labelmatrix(validCC), find(validCellsByIntensity));

    % Create the final connected components after all filtering
    finalCC = bwconncomp(finalValidMask);

    % Label the final connected components
    labeledMask = labelmatrix(finalCC);

    % --- Output Generation ---
    % Create overlay image using the preprocessed image for visualization
    Overlay = labeloverlay(rescale(cleanedImage), labeledMask, "Transparency", 0.6);

    % Calculate ROI Stats
    ROI = regionprops(labeledMask, 'Area','Eccentricity','Circularity');
    Areas = single([ROI.Area]);
    Eccentricity= single([ROI.Eccentricity]);
    Circularity= single([ROI.Circularity]);
    % Update the number of valid cells
    numCells = numel(unique(labeledMask)) - 1;

    % Generate unique cell IDs
    cellIDs = arrayfun(@(x) sprintf('%s_cell%d', imageID, x), 1:numCells, 'UniformOutput', false);
end


function DispR = estimateDisplayRanges(dsNADH, dsFAD, dNum, var, VarNames)
    DispR = zeros(length(VarNames), 2);
    allData = cell(length(VarNames), 1);

    for i = 1:numel(dNum{:,1})
        Nds = splitEachLabel(dsNADH, dNum{i, 2}, 'Include', dNum{i, 1});
        Fds = splitEachLabel(dsFAD, dNum{i, 2}, 'Include', dNum{i, 1});

        N_idxs = zeros(size(var));
        F_idxs = zeros(size(var));
        for q = 1:length(var)
            N_idxs(q) = find(contains(Nds.Files, var(q)));
            F_idxs(q) = find(contains(Fds.Files, var(q)));
        end
        NADHds = Nds.subset(N_idxs);
        FADds = Fds.subset(F_idxs);
        NADH = NADHds.readall();
        FAD = FADds.readall();

        [labeledMask, ~, ~, ~, ~] = SegMent(NADH{1}, sprintf('image_%d', i), 1000, 1000); % Example FOV_x and FOV_y

        for j = 1:length(VarNames)
            varName = VarNames{j};
            switch varName
                case 'X2_NADH'
                    data = NADH{strcmp(var, 'Xi^2')};
                case 'X2_FAD'
                    data = FAD{strcmp(var, 'Xi^2')};
                case 'TauAv_NADH'
                    data = NADH{strcmp(var, 'tau_Av_Int')};
                case 'TauAv_FAD'
                    data = FAD{strcmp(var, 'tau_Av_Int')};
                case 'TauB_NADH'
                    data = NADH{strcmp(var, 'Tau[2]')};
                case 'TauB_FAD'
                    data = FAD{strcmp(var, 'Tau[2]')};
                case 'TauF_NADH'
                    data = NADH{strcmp(var, 'Tau[1]')};
                case 'TauF_FAD'
                    data = FAD{strcmp(var, 'Tau[1]')};
                case 'ORR'
                    data = NADH{strcmp(var, 'I_Sum')} ./ (NADH{strcmp(var, 'I_Sum')} + FAD{strcmp(var, 'I_Sum')});
                case 'NADH_MetInd'
                    data = NADH{strcmp(var, 'A_rel(0)')} ./ NADH{strcmp(var, 'A_rel(1)')};
                case 'FLIRR1'
                    data = NADH{strcmp(var, 'A_rel(1)')} ./ FAD{strcmp(var, 'A_rel(0)')};
                case 'FLIRR2'
                    data = NADH{strcmp(var, 'A_rel(1)')} ./ FAD{strcmp(var, 'A_rel(1)')};
                case 'OMI_Index'
                    % Placeholder: OMI_Index will be calculated separately
                    continue;
                otherwise
                    warning('Unknown variable: %s', varName);
                    continue;
            end

            ROI = regionprops(labeledMask, data, 'MeanIntensity');
            cellMeans = [ROI.MeanIntensity];
            allData{j} = [allData{j}; cellMeans(:)];
        end
    end

    for j = 1:length(VarNames)
        if ~isempty(allData{j})
            DispR(j, :) = prctile(allData{j}, [1 99]);
        else
            warning('No data for variable: %s', VarNames{j});
            DispR(j, :) = [0, 1];  % Default range if no data
        end
    end
end

function denoised_image = wavelet_denoise(input_image)
    % Wavelet Denoise Function
    % Input: input_image - The image to be denoised
    % Output: denoised_image - The denoised image

    % Variables for decomposition and reconstruction
    waveletName = "bior1.1";
    decompositionLevel = 4;
    % Detail gain columns are ordered by LH, HL, HH, rows are ordered by decomposition level
    detailGain = [1 1 1;1 1 1;1 1 1;0 1 1];
    lowpassGain = 0;

    % Perform the decomposition using wavedec2
    [C,S] = wavedec2(input_image, decompositionLevel, waveletName);

    % Create decompositions by subbands and level
    % using the detcoef2 and appcoef2 functions
    decompositionTable = table(Size=[decompositionLevel,4], ...
     VariableTypes=["cell","cell","cell","cell"], ...
     VariableNames=["LL","LH","HL","HH"]);

    for levelIdx = 1:decompositionLevel
        % Create LH, HL, and HH subbands
        [decompositionTable.LH{levelIdx}, ...
         decompositionTable.HL{levelIdx}, ...
         decompositionTable.HH{levelIdx}] = detcoef2("all",C,S,levelIdx);
        % Create LL subband
        decompositionTable.LL{levelIdx} = appcoef2(C,S,waveletName,levelIdx);
    end

    % Create reconstructed image using waverec2
    denoised_image = waverec2(C,S,waveletName, ...
     DetailGain=detailGain,LowPassGain=lowpassGain);

end

% Add this function to your script

function performConfluencyAnalysis(labeledMask, metabolicIndicators)
    % Get cell centroids
    stats = regionprops(labeledMask, 'Centroid');
    centroids = cat(1, stats.Centroid);

    % Calculate pairwise distances between centroids
    distances = pdist(centroids);

    % Calculate average distance to nearest neighbors (e.g., 5 nearest neighbors)
    k = min(5, size(centroids, 1) - 1);  % In case there are fewer than 6 cells
    nearestDists = sort(squareform(distances), 2);
    avgNearestDist = mean(nearestDists(:, 2:(k+1)), 2);  % Exclude self-distance

    % Create confluency bins
    binEdges = prctile(avgNearestDist, [0 33.33 66.67 100]);
    [~, binIndices] = histc(avgNearestDist, binEdges);
    binLabels = {'High', 'Medium', 'Low'};

    % Analyze metabolic indicators for each confluency bin
    for i = 1:length(metabolicIndicators)
        indicator = metabolicIndicators{i};
        fprintf('Analysis for %s:\n', indicator.name);

        figure;
        boxplot(indicator.values, binIndices);
        title(sprintf('%s vs Confluency', indicator.name));
        xlabel('Confluency');
        ylabel(indicator.name);
        set(gca, 'XTickLabel', binLabels);

        % Perform statistical test (e.g., one-way ANOVA)
        [p, tbl, stats] = anova1(indicator.values, binIndices, 'off');
        fprintf('ANOVA p-value: %f\n', p);

        % Post-hoc analysis if ANOVA is significant
        if p < 0.05
            c = multcompare(stats, 'Display', 'off');
            fprintf('Significant differences between groups:\n');
            for j = 1:size(c, 1)
                if c(j, 6) < 0.05
                    fprintf('%s vs %s: p = %f\n', binLabels{c(j,1)}, binLabels{c(j,2)}, c(j,6));
                end
            end
        end
        fprintf('\n');

        close(gcf); % Close the figure to free memory
    end
end

% function CreateOMIOverlay(labeledMask, OMI_Index, Res, DataDIR, DataName)
%     % CreateOMIOverlay creates and saves a color-coded image based on OMI_Index
% 
%     % Define the colormap: blue (low) to red (high)
%     cmap = turbo(256); % You can customize this colormap as needed
% 
%     % Normalize OMI_Index to [0,1]
%     OMI_min = min(OMI_Index, [], 'omitnan');
%     OMI_max = max(OMI_Index, [], 'omitnan');
%     OMI_norm = (OMI_Index - OMI_min) / (OMI_max - OMI_min + eps); % Avoid division by zero
% 
%     % Assign colors to each cell based on normalized OMI_Index
%     cellColors = cmap(round(OMI_norm * 255) + 1, :); % Ensure indices are within [1,256]
% 
%     % Create an RGB image initialized to zeros
%     RGB_OMI = zeros([size(labeledMask), 3]);
% 
%     % Assign colors to each cell
%     for k = 1:length(OMI_Index)
%         RGB_OMI(:,:,1) = RGB_OMI(:,:,1) + (labeledMask == k) * cellColors(k,1);
%         RGB_OMI(:,:,2) = RGB_OMI(:,:,2) + (labeledMask == k) * cellColors(k,2);
%         RGB_OMI(:,:,3) = RGB_OMI(:,:,3) + (labeledMask == k) * cellColors(k,3);
%     end
% 
%     % Ensure RGB values are within [0,1]
%     RGB_OMI(RGB_OMI > 1) = 1;
%     RGB_OMI(RGB_OMI < 0) = 0;
% 
%     % Create figure
%     figure('Visible', 'off');
%     imshow(RGB_OMI);
%     title('OMI-Index Color Coded', 'FontWeight', 'bold', 'FontSize', 12);
% 
%     % Add colorbar
%     colormap(cmap);
%     c = colorbar;
%     c.Label.String = 'OMI-Index';
%     c.FontSize = 10;
% 
%     % Label axes
%     xlabel('x (\mum)', 'FontSize', 10);
%     ylabel('y (\mum)', 'FontSize', 10);
% 
%     % Set axis limits and aspect ratio
%     [Sx, Sy] = size(labeledMask);
%     xlim([0.5, Sx + 0.5]);
%     ylim([0.5, Sy + 0.5]);
%     pbaspect([Sx Sy 1]);
%     axis ij; % Origin at top-left
%     set(gca, 'FontSize', 10);
% 
%     % Save the figure
%     saveas(gcf, fullfile(DataDIR, [DataName, '_OMI_Index_ColorCoded']), 'tiff');
%     close(gcf); % Close the figure to free memory
% end

function [finalMask, cellData] = ApplyExclusionCriteria(labeledMask, I_raw, criteriaImages, criteria)
    % ApplyExclusionCriteria - Applies exclusion criteria to the initial segmentation
    %
    % Inputs:
    %   labeledMask    - Initial labeled mask from InitialSegmentation
    %   I_raw          - Input raw image (grayscale)
    %   criteriaImages - Struct containing images for additional criteria (e.g., chi2, photons)
    %   criteria       - Struct defining the exclusion thresholds for each criterion
    %
    % Outputs:
    %   finalMask - Labeled mask after applying exclusion criteria
    %   cellData  - Table containing measurements for each cell
    
    % --- Validate Inputs ---
    
    % Check that labeledMask and I_raw are of the same size
    if ~isequal(size(labeledMask), size(I_raw))
        error('labeledMask and I_raw must be the same size.');
    end
    
    % Get the list of criteria fields
    criteriaFields = fieldnames(criteriaImages);
    
    % Check that all criteria images are of the same size as labeledMask
    for f = 1:numel(criteriaFields)
        imageData = criteriaImages.(criteriaFields{f});
        if ~isequal(size(imageData), size(labeledMask))
            error('Criteria image "%s" must be the same size as labeledMask.', criteriaFields{f});
        end
    end
    
    % --- Extract Cell Properties ---
    
    % Get properties of each cell in the initial segmentation
    CC = bwconncomp(labeledMask);
    numCells = CC.NumObjects;
    
    % Initialize arrays to store cell measurements
    cellAreas = zeros(numCells, 1);
    cellMeanIntensities = zeros(numCells, 1);
    
    % Initialize struct to hold additional criteria measurements
    additionalMeasurements = struct();
    for f = 1:numel(criteriaFields)
        fieldName = criteriaFields{f};
        additionalMeasurements.(fieldName) = zeros(numCells, 1);
    end
    
    % Calculate measurements for each cell
    for i = 1:numCells
        pixelIdxList = CC.PixelIdxList{i};
        
        % Cell area (number of pixels)
        cellAreas(i) = numel(pixelIdxList);
        
        % Mean intensity from raw image
        cellMeanIntensities(i) = mean(I_raw(pixelIdxList));
        
        % Mean values for each criterion image
        for f = 1:numel(criteriaFields)
            fieldName = criteriaFields{f};
            imageData = criteriaImages.(fieldName);
            additionalMeasurements.(fieldName)(i) = mean(imageData(pixelIdxList));
        end
    end
    
    % --- Apply Exclusion Criteria ---
    
    % Initialize logical array to keep track of valid cells
    validCells = true(numCells, 1);
    
    % Apply area criteria
    if isfield(criteria, 'minCellArea')
        validCells = validCells & (cellAreas >= criteria.minCellArea);
    end
    if isfield(criteria, 'maxCellArea')
        validCells = validCells & (cellAreas <= criteria.maxCellArea);
    end
    
    % Apply intensity criteria
    if isfield(criteria, 'minCellIntensity')
        validCells = validCells & (cellMeanIntensities >= criteria.minCellIntensity);
    end
    if isfield(criteria, 'maxCellIntensity')
        validCells = validCells & (cellMeanIntensities <= criteria.maxCellIntensity);
    end
    
    % Apply additional criteria
    for f = 1:numel(criteriaFields)
        fieldName = criteriaFields{f};
        
        % Construct the field names for min and max thresholds
        minField = ['min' fieldName];
        maxField = ['max' fieldName];
        
        % Apply minimum threshold if specified
        if isfield(criteria, minField)
            minVal = criteria.(minField);
            validCells = validCells & (additionalMeasurements.(fieldName) >= minVal);
        end
        
        % Apply maximum threshold if specified
        if isfield(criteria, maxField)
            maxVal = criteria.(maxField);
            validCells = validCells & (additionalMeasurements.(fieldName) <= maxVal);
        end
    end
    
    % --- Generate Final Mask ---
    
    % Initialize the final mask
    finalMask = zeros(size(labeledMask), 'like', labeledMask);
    
    % Assign new labels to valid cells
    validCellIndices = find(validCells);
    numValidCells = numel(validCellIndices);
    for idx = 1:numValidCells
        cellIdx = validCellIndices(idx);
        finalMask(CC.PixelIdxList{cellIdx}) = idx;
    end
    
    % --- Prepare Cell Data Output ---
    
    % Create a table with cell measurements
    cellData = table();
    cellData.CellID = (1:numValidCells)';
    cellData.Area = cellAreas(validCells);
    cellData.MeanIntensity = cellMeanIntensities(validCells);
    
    % Add additional criteria measurements to the table
    for f = 1:numel(criteriaFields)
        fieldName = criteriaFields{f};
        cellData.(fieldName) = additionalMeasurements.(fieldName)(validCells);
    end
end


% function denoised_image = removeStripeNoise(input_image)
%     % Automatically remove vertical stripe patterns while preserving cell structures
%     % Input: raw microscopy image with stripe artifacts
%     % Output: denoised image with preserved cell morphology
% 
%     % Step 1: Analyze noise characteristics
%     [M, N] = size(input_image);
% 
%     % Create a copy of the input image for processing
%     I = mat2gray(input_image);
% 
%     % Step 2: FFT-based directional filtering
%     F = fft2(I);
%     F_shifted = fftshift(F);
% 
%     % Create frequency domain coordinate system
%     [u, v] = meshgrid(-N/2:N/2-1, -M/2:M/2-1);
% 
%     % Calculate radial and angular components
%     r = sqrt(u.^2 + v.^2);
%     theta = atan2(v, u);
% 
%     % Step 3: Adaptive stripe detection and filtering
%     % Analyze frequency spectrum to detect stripe pattern strength
%     verticalFreqs = abs(F_shifted(M/2-10:M/2+10, :));
%     verticalPower = sum(verticalFreqs(:));
%     totalPower = sum(abs(F_shifted(:)));
%     stripeRatio = verticalPower / totalPower;
% 
%     % Adaptively set filter parameters based on noise level
%     if stripeRatio > 0.2
%         filterStrength = 0.95; % Strong filtering
%     elseif stripeRatio > 0.1
%         filterStrength = 0.8; % Moderate filtering
%     else
%         filterStrength = 0.6; % Light filtering
%     end
% 
%     % Create directional filter - attenuate vertical frequencies
%     verticalFilter = ones(size(F_shifted));
%     verticalAngle = 5 * pi/180; % +/- 5 degrees around vertical
%     verticalMask = (abs(theta) < verticalAngle | abs(theta - pi) < verticalAngle | abs(theta + pi) < verticalAngle);
% 
%     % Apply different attenuation to different frequency components
%     highFreqMask = r > min(M,N)/4;
%     verticalFilter(verticalMask & ~highFreqMask) = 1 - filterStrength; % Low-frequency stripes (sinusoidal)
%     verticalFilter(verticalMask & highFreqMask) = 1 - filterStrength*1.2; % High-frequency stripes (sharp lines)
% 
%     % Apply filter with edge tapering
%     verticalFilter = imgaussfilt(verticalFilter, 2); % Smooth filter transitions
% 
%     % Apply frequency filter
%     F_filtered = F_shifted .* verticalFilter;
% 
%     % Step 4: Reconstruct image
%     filtered_img = real(ifft2(ifftshift(F_filtered)));
% 
%     % Step 5: Spatial domain enhancement to preserve cell boundaries
%     % Edge-preserving smoothing
%     filtered_img = imguidedfilter(filtered_img, 'NeighborhoodSize', [7 7], 'DegreeOfSmoothing', 0.02);
% 
%     % Step 6: Ensure output is properly scaled
%     denoised_image = filtered_img;
% 
%     % Optional: If there's still residual noise, apply 2D wavelet-based denoising
%     if stripeRatio > 0.15
%         denoised_image = wdenoise2(denoised_image, 2, ...
%             'Wavelet', 'sym4', ...
%             'DenoisingMethod', 'BlockJS', ...
%             'ThresholdRule', 'Soft');
%     end
% 
%     return;
% end


% function denoised_image = removeStripeNoise(input_image)
%     % Automatically remove vertical stripe patterns while preserving cell structures
%     % Input: raw microscopy image with stripe artifacts
%     % Output: denoised image with preserved cell morphology
% 
%     % Step 1: Analyze noise characteristics
%     [M, N] = size(input_image);
% 
%     % Create a copy of the input image for processing
%     I = mat2gray(input_image);
% 
%     % Step 2: FFT-based directional filtering
%     F = fft2(I);
%     F_shifted = fftshift(F);
% 
%     % Create frequency domain coordinate system
%     [u, v] = meshgrid(-N/2:N/2-1, -M/2:M/2-1);
% 
%     % Calculate radial and angular components
%     r = sqrt(u.^2 + v.^2);
%     theta = atan2(v, u);
% 
%     % Step 3: Adaptive stripe detection and filtering
%     % Analyze frequency spectrum to detect stripe pattern strength
%     verticalFreqs = abs(F_shifted(M/2-10:M/2+10, :));
%     verticalPower = sum(verticalFreqs(:));
%     totalPower = sum(abs(F_shifted(:)));
%     stripeRatio = verticalPower / totalPower;
% 
%     % Adaptively set filter parameters based on noise level
%     if stripeRatio > 0.2
%         filterStrength = 0.95; % Strong filtering
%     elseif stripeRatio > 0.1
%         filterStrength = 0.8; % Moderate filtering
%     else
%         filterStrength = 0.6; % Light filtering
%     end
% 
%     % Create directional filter - attenuate vertical frequencies
%     verticalFilter = ones(size(F_shifted));
%     verticalAngle = 5 * pi/180; % +/- 5 degrees around vertical
%     verticalMask = (abs(theta) < verticalAngle | abs(theta - pi) < verticalAngle | abs(theta + pi) < verticalAngle);
% 
%     % Apply different attenuation to different frequency components
%     highFreqMask = r > min(M,N)/4;
%     verticalFilter(verticalMask & ~highFreqMask) = 1 - filterStrength; % Low-frequency stripes (sinusoidal)
%     verticalFilter(verticalMask & highFreqMask) = 1 - filterStrength*1.2; % High-frequency stripes (sharp lines)
% 
%     % Apply filter with edge tapering
%     verticalFilter = imgaussfilt(verticalFilter, 2); % Smooth filter transitions
% 
%     % Apply frequency filter
%     F_filtered = F_shifted .* verticalFilter;
% 
%     % Step 4: Reconstruct image
%     filtered_img = real(ifft2(ifftshift(F_filtered)));
% 
%     % Step 5: Spatial domain enhancement to preserve cell boundaries
%     % Edge-preserving smoothing
%     filtered_img = imguidedfilter(filtered_img, 'NeighborhoodSize', [7 7], 'DegreeOfSmoothing', 0.02);
% 
%     % Step 6: Ensure output is properly scaled
%     denoised_image = filtered_img;
% 
%     % Optional: If there's still residual noise, apply 2D wavelet-based denoising
%     % using a valid denoising method
%     if stripeRatio > 0.15
%         denoised_image = wdenoise2(denoised_image, 2, ...
%             'Wavelet', 'sym4', ...
%             'DenoisingMethod', 'Bayes', ... % Changed from 'BlockJS' to 'Bayes'
%             'ThresholdRule', 'Soft');
%     end
% 
%     return;
% end
% 

% function denoised_image = removeStripeNoise(input_image)
%     % Remove vertical/horizontal stripe patterns while preserving cell structure
%     % Uses precise notch filtering in frequency domain
% 
%     % Work with original 32-bit float values
%     I = input_image;
% 
%     % Step 1: FFT transform
%     F = fft2(I);
%     F_shifted = fftshift(F);
% 
%     % Get frequency domain size
%     [M, N] = size(F_shifted);
%     centerM = ceil((M+1)/2);
%     centerN = ceil((N+1)/2);
% 
%     % Step 2: Precise peak detection in frequency domain
%     % Analyze horizontal profile (for vertical stripes)
%     horizontalProfile = abs(F_shifted(centerM, :));
%     % Analyze vertical profile (for horizontal stripes)
%     verticalProfile = abs(F_shifted(:, centerN));
% 
%     % Find peaks in both profiles
%     [~, peakLocsH] = findpeaks(horizontalProfile, 'MinPeakProminence', mean(horizontalProfile)*3);
%     [~, peakLocsV] = findpeaks(verticalProfile, 'MinPeakProminence', mean(verticalProfile)*3);
% 
%     % Create a precise notch filter
%     notchFilter = ones(size(F_shifted));
% 
%     % Apply narrow notches only at detected stripe frequencies (vertical stripes)
%     for p = 1:length(peakLocsH)
%         peakLoc = peakLocsH(p);
% 
%         % Skip the DC component (center frequency)
%         if abs(peakLoc - centerN) < 3
%             continue;
%         end
% 
%         % Create a very narrow notch (3-5 pixels wide)
%         notchWidth = 1; % Adjust this for narrower or wider notches
%         notchRange = max(1, peakLoc-notchWidth):min(N, peakLoc+notchWidth);
% 
%         % Apply highly selective vertical notch
%         notchStrength = 0.99; % Aggressive notching at exact frequencies
%         for i = 1:M
%             notchFilter(i, notchRange) = 1 - notchStrength * exp(-(((1:length(notchRange))-notchWidth-1).^2)/(2*1.5^2));
%         end
%     end
% 
%     % Apply narrow notches only at detected stripe frequencies (horizontal stripes)
%     for p = 1:length(peakLocsV)
%         peakLoc = peakLocsV(p);
% 
%         % Skip the DC component (center frequency)
%         if abs(peakLoc - centerM) < 3
%             continue;
%         end
% 
%         % Create a very narrow notch
%         notchWidth = 1;
%         notchRange = max(1, peakLoc-notchWidth):min(M, peakLoc+notchWidth);
% 
%         % Apply highly selective horizontal notch
%         notchStrength = 0.99;
%         for j = 1:N
%             notchFilter(notchRange, j) = 1 - notchStrength * exp(-(((1:length(notchRange))-notchWidth-1).^2)/(2*1.5^2));
%         end
%     end
% 
%     % Step 3: Apply filter and transform back
%     F_filtered = F_shifted .* notchFilter;
%     denoised_image = real(ifft2(ifftshift(F_filtered)));
% 
%     % Ensure we don't introduce artifacts at the boundaries
%     denoised_image = denoised_image(1:size(input_image,1), 1:size(input_image,2));
% 
%     return;
% end

% function denoised_image = removeStripeNoise(input_image)
%     % Precisely remove vertical/horizontal stripes without blurring
%     % Input: raw microscopy image with stripe artifacts (200x200px)
%     % Output: denoised image with preserved cell morphology
% 
%     % Convert input to double and normalize for processing
%     I = double(input_image);
%     if max(I(:)) > 1
%         I = I / max(I(:));
%     end
% 
%     % Get image dimensions
%     [M, N] = size(I);
% 
%     % Step 1: Forward FFT
%     F = fft2(I);
%     F_shifted = fftshift(F);
%     magnitudeF = log(abs(F_shifted) + 1); % Log for better visualization
% 
%     % Step 2: Create precise notch filters for vertical stripes (horizontal line in FFT)
%     % Initialize filter mask
%     notchFilter = ones(M, N);
% 
%     % Automatically detect stripe frequencies using peak detection
%     centerRow = round(M/2);
%     centerCol = round(N/2);
% 
%     % Analyze horizontal profile (for vertical stripes)
%     horizontalProfile = magnitudeF(centerRow, :);
% 
%     % Find peaks in the horizontal profile
%     [peaks, locs] = findpeaks(horizontalProfile);
% 
%     % Sort peaks by magnitude and keep only significant ones
%     [sortedPeaks, sortIdx] = sort(peaks, 'descend');
%     sortedLocs = locs(sortIdx);
% 
%     % Keep only the DC component (center) and up to 4 strongest peaks
%     % (we'll automatically exclude the DC component later)
%     significantLocs = sortedLocs(1:min(5, length(sortedLocs)));
% 
%     % Create precise notch filters for each significant peak
%     for i = 1:length(significantLocs)
%         peakLoc = significantLocs(i);
% 
%         % Skip the DC component (center of the FFT)
%         if abs(peakLoc - centerCol) < 3
%             continue;
%         end
% 
%         % Create a very narrow notch filter at this frequency
%         % Vertical stripe filter (affects only 1-3 pixels on either side of the peak)
%         notchWidth = 2; % Very narrow filter width
%         vertRange = max(1, centerRow-3):min(M, centerRow+3); % Thin horizontal line
%         horizRange = max(1, peakLoc-notchWidth):min(N, peakLoc+notchWidth);
% 
%         % Apply a smooth tapering to avoid ringing artifacts (Gaussian taper)
%         for y = vertRange
%             for x = horizRange
%                 dist = sqrt((x - peakLoc)^2);
%                 notchFilter(y, x) = notchFilter(y, x) * (1 - exp(-(dist^2)/(2*1^2)));
%             end
%         end
% 
%         % Also filter the symmetric frequency component
%         symmetricLoc = N - peakLoc + 1;
%         if symmetricLoc ~= peakLoc % Avoid double-filtering the same location
%             horizRange = max(1, symmetricLoc-notchWidth):min(N, symmetricLoc+notchWidth);
%             for y = vertRange
%                 for x = horizRange
%                     dist = sqrt((x - symmetricLoc)^2);
%                     notchFilter(y, x) = notchFilter(y, x) * (1 - exp(-(dist^2)/(2*1^2)));
%                 end
%             end
%         end
%     end
% 
%     % Analyze vertical profile (for horizontal stripes)
%     verticalProfile = magnitudeF(:, centerCol);
% 
%     % Find peaks in the vertical profile
%     [peaks, locs] = findpeaks(verticalProfile);
% 
%     % Sort peaks by magnitude and keep only significant ones
%     [sortedPeaks, sortIdx] = sort(peaks, 'descend');
%     sortedLocs = locs(sortIdx);
% 
%     % Keep only the DC component (center) and up to 4 strongest peaks
%     significantLocs = sortedLocs(1:min(5, length(sortedLocs)));
% 
%     % Create precise notch filters for each significant peak
%     for i = 1:length(significantLocs)
%         peakLoc = significantLocs(i);
% 
%         % Skip the DC component (center of the FFT)
%         if abs(peakLoc - centerRow) < 3
%             continue;
%         end
% 
%         % Create a very narrow notch filter at this frequency
%         % Horizontal stripe filter (affects only 1-3 pixels)
%         notchWidth = 2; % Very narrow filter width
%         horizRange = max(1, centerCol-3):min(N, centerCol+3); % Thin vertical line
%         vertRange = max(1, peakLoc-notchWidth):min(M, peakLoc+notchWidth);
% 
%         % Apply a smooth tapering to avoid ringing artifacts
%         for y = vertRange
%             for x = horizRange
%                 dist = sqrt((y - peakLoc)^2);
%                 notchFilter(y, x) = notchFilter(y, x) * (1 - exp(-(dist^2)/(2*1^2)));
%             end
%         end
% 
%         % Also filter the symmetric frequency component
%         symmetricLoc = M - peakLoc + 1;
%         if symmetricLoc ~= peakLoc % Avoid double-filtering the same location
%             vertRange = max(1, symmetricLoc-notchWidth):min(M, symmetricLoc+notchWidth);
%             for y = vertRange
%                 for x = horizRange
%                     dist = sqrt((y - symmetricLoc)^2);
%                     notchFilter(y, x) = notchFilter(y, x) * (1 - exp(-(dist^2)/(2*1^2)));
%                 end
%             end
%         end
%     end
% 
%     % Apply the notch filter to the FFT
%     F_filtered = F_shifted .* notchFilter;
% 
%     % Step 3: Inverse FFT to get the filtered image
%     denoised_image = real(ifft2(ifftshift(F_filtered)));
% 
%     % Make sure output has the same class as input
%     if isa(input_image, 'single')
%         denoised_image = single(denoised_image);
%     elseif isa(input_image, 'uint8')
%         denoised_image = uint8(denoised_image * 255);
%     elseif isa(input_image, 'uint16')
%         denoised_image = uint16(denoised_image * 65535);
%     end
% 
%     return;
% end
% 


function filtered_img = remove_periodic_noise(input_img)
    % Function to remove periodic noise in a microscopy image using a notch filter
    % Args:
    %   input_img: Input 32-bit float image with periodic noise
    % Returns:
    %   filtered_img: Image after noise removal
    
    % Convert input image to double precision if needed
    input_img = double(input_img);
    
    % Compute the 2D Fourier Transform
    F = fft2(input_img);
    F_shifted = fftshift(F); % Shift zero frequency to center
    
    % Compute the magnitude spectrum
    magnitude_spectrum = abs(F_shifted);
    
    % Detect peaks in the frequency domain (noise locations)
    threshold = mean(magnitude_spectrum(:)) + 3 * std(magnitude_spectrum(:)); % Adaptive threshold
    [rows, cols] = size(magnitude_spectrum);
    
    % Find high-intensity noise spikes (excluding DC center)
    [Y, X] = find(magnitude_spectrum > threshold);
    center = [floor(rows/2), floor(cols/2)];
    
    % Exclude low-frequency region near the center (important structures)
    noise_indices = [];
    for i = 1:length(X)
        if norm([Y(i), X(i)] - center) > 10 % Exclude central region
            noise_indices = [noise_indices; Y(i), X(i)];
        end
    end
    
    % Create Notch Filter (1 at all locations, 0 at detected noise locations)
    notch_filter = ones(rows, cols);
    radius = 3; % Radius of the notch
    
    for i = 1:size(noise_indices, 1)
        % Get coordinates of the noise peak
        y = noise_indices(i, 1);
        x = noise_indices(i, 2);
        
        % Apply a notch at (x,y) and its symmetric counterpart
        [X_grid, Y_grid] = meshgrid(1:cols, 1:rows);
        mask = sqrt((X_grid - x).^2 + (Y_grid - y).^2) <= radius;
        notch_filter(mask) = 0;
        
        % Notch the symmetric peak as well
        sym_x = 2 * center(2) - x;
        sym_y = 2 * center(1) - y;
        mask = sqrt((X_grid - sym_x).^2 + (Y_grid - sym_y).^2) <= radius;
        notch_filter(mask) = 0;
    end
    
    % Apply the notch filter
    F_filtered = F_shifted .* notch_filter;
    
    % Inverse FFT to reconstruct the image
    F_inv = ifftshift(F_filtered);
    filtered_img = real(ifft2(F_inv));
    
    % Normalize output image to match the original scale
    filtered_img = filtered_img - min(filtered_img(:));
    filtered_img = filtered_img / max(filtered_img(:));
    filtered_img = filtered_img * max(input_img(:));
    
    % % Display results
    % figure;
    % subplot(2,2,1), imshow(input_img, []), title('Original Image');
    % subplot(2,2,2), imagesc(log(1 + magnitude_spectrum)), colormap jet, colorbar, title('FFT Magnitude Spectrum');
    % subplot(2,2,3), imagesc(log(1 + abs(F_filtered))), colormap jet, colorbar, title('Filtered FFT Spectrum');
    % subplot(2,2,4), imshow(filtered_img, []), title('Filtered Image');
end



% function CreateOMIOverlay(labeledMask, OMI_Index, Res, DataDIR, DataName)
%     CreateOMIOverlay - Creates an elegant pseudocolor overlay of OMI-Index on intensity image
% 
%     Inputs:
%       labeledMask     - Labeled mask of segmented cells
%       OMI_Index       - Array of OMI-Index values for each cell
%       Res             - Resolution in um/pixel
%       DataDIR         - Directory to save output image
%       DataName        - Base name for the output file
% 
%     Output:
%       Saves a journal-ready pseudocolor OMI-Index visualization
% 
%     --- Step 1: Get intensity image for background ---
%     Note: In the main script, S_Ev is the intensity image used for visualizations
%     We'll load it based on the DataName, which should correspond to the directory
%     try
%         Try to load the NADH intensity image from the current directory
%         NADHFiles = dir(fullfile(DataDIR, '../RawData**/NADH/**/Events.Tiff'));
%         FADFiles = dir(fullfile(DataDIR, '../RawData**/FAD/**/Events.Tiff'));
% 
%         if ~isempty(NADHFiles) && ~isempty(FADFiles)
%             NADH_image = imread(NADHFiles(1).name);
%             FAD_image = imread(FADFiles(1).name);
%             intensityImage = NADH_image + FAD_image; % Use combined intensity like S_Ev
%         else
%             If we can't find the original images, create a synthetic background
%             fprintf('Original intensity images not found. Creating synthetic background.\n');
%             intensityImage = zeros(size(labeledMask));
%             for k = 1:max(labeledMask(:))
%                 cellMask = (labeledMask == k);
%                 intensityImage = intensityImage + cellMask * (1000 + 500*rand()); % Random intensity
%             end
%             Add some texture to the synthetic background
%             intensityImage = imgaussfilt(intensityImage, 2);
%             intensityImage = imnoise(intensityImage/max(intensityImage(:)), 'gaussian', 0, 0.01);
%             intensityImage = intensityImage * max(intensityImage(:));
%         end
%     catch
%         If anything goes wrong, create a synthetic background
%         fprintf('Error loading images. Creating synthetic background.\n');
%         intensityImage = zeros(size(labeledMask));
%         for k = 1:max(labeledMask(:))
%             cellMask = (labeledMask == k);
%             intensityImage = intensityImage + cellMask * (1000 + 500*rand()); % Random intensity
%         end
%         Add some texture to the synthetic background
%         intensityImage = imgaussfilt(intensityImage, 2);
%         intensityImage = imnoise(intensityImage/max(intensityImage(:)), 'gaussian', 0, 0.01);
%         intensityImage = intensityImage * max(intensityImage(:));
%     end
% 
%     --- Step 2: Enhance the intensity image for better visualization ---
%     enhancedIntensity = enhanceIntensityImage(intensityImage);
% 
%     --- Step 3: Create perceptually uniform colormap ---
%     cmap = createViridisColormap(256);
% 
%     --- Step 4: Normalize OMI_Index values ---
%     OMI_min = min(OMI_Index, [], 'omitnan');
%     OMI_max = max(OMI_Index, [], 'omitnan');
%     OMI_range = OMI_max - OMI_min;
%     OMI_norm = (OMI_Index - OMI_min) / (OMI_range + eps); % Avoid division by zero
% 
%     --- Step 5: Create overlay image ---
%     Convert grayscale intensity image to RGB
%     [h, w] = size(enhancedIntensity);
%     backgroundRGB = repmat(enhancedIntensity, [1 1 3]);
% 
%     Create overlay mask and cell boundaries
%     overlayMask = zeros(h, w);
%     cellBoundaries = zeros(h, w);
% 
%     For each cell, assign normalized OMI-Index value and create boundaries
%     for k = 1:length(OMI_Index)
%         if k <= max(labeledMask(:))
%             overlayMask(labeledMask == k) = OMI_norm(k);
% 
%             Create cell boundaries for better visualization
%             cellOutline = bwperim(labeledMask == k);
%             cellBoundaries = cellBoundaries | cellOutline;
%         end
%     end
% 
%     Create color overlay from OMI_Index values
%     overlayImage = ind2rgb(uint8(overlayMask * 255) + 1, cmap);
% 
%     Create alpha mask for semi-transparency (0.7 inside cells, 0 outside)
%     alphaMask = 0.7 * (labeledMask > 0);
% 
%     Add a gentle blur to the alpha mask edges for smoother appearance
%     alphaBlurred = imgaussfilt(double(alphaMask), 0.5);
% 
%     Combine background and overlay using alpha compositing
%     finalRGB = zeros(h, w, 3);
%     for c = 1:3
%         finalRGB(:,:,c) = backgroundRGB(:,:,c) .* (1 - alphaBlurred) + ...
%                           overlayImage(:,:,c) .* alphaBlurred;
%     end
% 
%     Highlight cell boundaries
%     boundaryMask = imgaussfilt(double(cellBoundaries), 0.5); % Soften boundaries
%     for c = 1:3
%         finalRGB(:,:,c) = finalRGB(:,:,c) .* (1 - boundaryMask * 0.5);
%     end
% 
%     --- Step 6: Create and save the figure ---
%     fig = figure('Visible', 'off', 'Position', [100, 100, 800, 700]);
% 
%     Display the final image
%     ax = axes('Position', [0.05, 0.1, 0.8, 0.8]);
%     imshow(finalRGB, 'Parent', ax);
% 
%     Add scale bar
%     scaleBarLength = 100; % 100 µm scale bar
%     scaleBarPixels = round(scaleBarLength / Res);
%     scaleBarStart = [w-scaleBarPixels-20, h-20];
%     line([scaleBarStart(1), scaleBarStart(1)+scaleBarPixels], [scaleBarStart(2), scaleBarStart(2)], ...
%          'Color', 'white', 'LineWidth', 3);
%     text(scaleBarStart(1)+scaleBarPixels/2, scaleBarStart(2)-15, ...
%          [num2str(scaleBarLength), ' \mum'], ...
%          'Color', 'white', 'HorizontalAlignment', 'center', ...
%          'FontWeight', 'bold', 'FontSize', 10);
% 
%     Add colorbar
%     colormap(cmap);
%     c = colorbar('Position', [0.88, 0.1, 0.03, 0.8]);
%     c.Label.String = 'OMI-Index';
%     c.Label.FontSize = 12;
%     c.Label.FontWeight = 'bold';
%     caxis([OMI_min, OMI_max]);
% 
%     Add title
%     title('OMI-Index Metabolic Imaging', 'FontSize', 14, 'FontWeight', 'bold');
% 
%     Add metadata as text box
%     meanOMI = mean(OMI_Index, 'omitnan');
%     stdOMI = std(OMI_Index, 'omitnan');
%     statsText = sprintf(['n = %d cells\n', ...
%                          'Mean OMI = %.2f ± %.2f\n', ...
%                          'Range: [%.2f, %.2f]'], ...
%                          length(OMI_Index), meanOMI, stdOMI, ...
%                          OMI_min, OMI_max);
%     annotation('textbox', [0.05, 0.01, 0.4, 0.08], ...
%                'String', statsText, ...
%                'EdgeColor', 'none', ...
%                'FitBoxToText', 'on', ...
%                'HorizontalAlignment', 'left', ...
%                'FontSize', 10);
% 
%     Save the figure at high resolution
%     saveas(gcf, fullfile(DataDIR, [DataName, '_OMI_Index_Enhanced']), 'tiff');
%     print(gcf, fullfile(DataDIR, [DataName, '_OMI_Index_Enhanced']), '-dtiff', '-r300');
% 
%     Close the figure to free memory
%     close(gcf);
% end
% 
% function enhancedImage = enhanceIntensityImage(I)
%     Process the intensity image for better visualization
% 
%     Basic preprocessing
%     I = mat2gray(I);
%     I = wdenoise2(I);
%     I = rescale(I);
%     I = imadjust(I);
% 
%     Background subtraction
%     params = struct('se', offsetstrel('ball', 30, 5));
%     background = imopen(I, params.se);
%     cleanedImage = I - background;
% 
%     Non-local means denoising for smoother appearance
%     cleanedImage = imnlmfilt(cleanedImage, 'DegreeOfSmoothing', 0.01);
% 
%     Contrast enhancement
%     cleanedImage = adapthisteq(cleanedImage, "ClipLimit", 0.001, "NumTiles", [5 5]);
% 
%     Final processing
%     cleanedImage = mat2gray(cleanedImage);
%     cleanedImage(isnan(cleanedImage)) = 0;
%     cleanedImage = (cleanedImage - min(cleanedImage(:))) ./ (max(cleanedImage(:)) - min(cleanedImage(:)) + eps('single'));
%     enhancedImage = imsharpen(cleanedImage);
% end
% 
% function cmap = createViridisColormap(n)
%     Create a perceptually uniform colormap similar to viridis
%     This is a colorblind-friendly colormap that transitions from deep blue
%     to light yellow, through green
% 
%     Define key colors in the colormap (sampled from viridis)
%     colors = [
%         0.267004, 0.004874, 0.329415;  % Deep purple
%         0.253935, 0.265254, 0.529983;  % Purple-blue
%         0.163625, 0.471133, 0.558148;  % Blue-green
%         0.134692, 0.658636, 0.517649;  % Green
%         0.477504, 0.821444, 0.318195;  % Light green
%         0.866119, 0.863379, 0.197866   % Yellow
%     ];
% 
%     Interpolate to create full colormap
%     x = linspace(0, 1, size(colors, 1));
%     xi = linspace(0, 1, n);
% 
%     Interpolate each color channel
%     r = interp1(x, colors(:, 1), xi, 'pchip');
%     g = interp1(x, colors(:, 2), xi, 'pchip');
%     b = interp1(x, colors(:, 3), xi, 'pchip');
% 
%     Combine channels
%     cmap = [r', g', b'];
% end





%%

% function CreateOMIOverlay(labeledMask, OMI_Index, Res, DataDIR, DataName, varargin)
%     % CreateOMIOverlay - Creates an elegant pseudocolor overlay of OMI-Index on intensity image
%     %
%     % Inputs:
%     %   labeledMask     - Labeled mask of segmented cells
%     %   OMI_Index       - Array of OMI-Index values for each cell
%     %   Res             - Resolution in um/pixel
%     %   DataDIR         - Directory to save output image
%     %   DataName        - Base name for the output file
%     %
%     % Optional Parameters (Name-Value pairs):
%     %   'IntensityImage'  - Background intensity image (if not provided, will try to find or create one)
%     %   'ColorMap'        - String with name of MATLAB colormap or custom colormap matrix
%     %                       (default: 'jet')
%     %   'MaskAdjustment'  - Value to dilate (positive) or erode (negative) cell masks
%     %                       (default: 0, no adjustment)
%     %   'Transparency'    - Value between 0 and 1 for cell overlay transparency
%     %                       (default: 0.7)
%     %   'FixedRange'      - Two-element vector specifying min/max values for OMI scale
%     %                       (default: [0, 1] for global normalization)
%     %
%     % Output:
%     %   Saves a journal-ready pseudocolor OMI-Index visualization
% 
%     % --- Parse Input Arguments ---
%     p = inputParser;
%     addOptional(p, 'IntensityImage', [], @(x) isempty(x) || isnumeric(x));
%     addParameter(p, 'ColorMap', 'jet', @(x) ischar(x) || isstring(x) || (isnumeric(x) && size(x,2) == 3));
%     addParameter(p, 'MaskAdjustment', 0, @isnumeric);
%     addParameter(p, 'Transparency', 0.7, @(x) isnumeric(x) && x >= 0 && x <= 1);
%     addParameter(p, 'FixedRange', [0, 1], @(x) isnumeric(x) && length(x) == 2);
% 
%     parse(p, varargin{:});
%     params = p.Results;
% 
%     % --- Step 1: Get intensity image for background ---
%     if isempty(params.IntensityImage)
%         try
%             % Try to load the NADH intensity image from the current directory
%             NADHFiles = dir(fullfile(DataDIR, '../RawData**/NADH/**/Events.Tiff'));
%             FADFiles = dir(fullfile(DataDIR, '../RawData**/FAD/**/Events.Tiff'));
% 
%             if ~isempty(NADHFiles) && ~isempty(FADFiles)
%                 NADH_image = imread(NADHFiles(1).name);
%                 FAD_image = imread(FADFiles(1).name);
%                 intensityImage = NADH_image + FAD_image; % Use combined intensity like S_Ev
%             else
%                 % If we can't find the original images, create a synthetic background
%                 fprintf('Original intensity images not found. Creating synthetic background.\n');
%                 intensityImage = zeros(size(labeledMask));
%                 for k = 1:max(labeledMask(:))
%                     cellMask = (labeledMask == k);
%                     intensityImage = intensityImage + cellMask * (1000 + 500*rand()); % Random intensity
%                 end
%                 % Add some texture to the synthetic background
%                 intensityImage = imgaussfilt(intensityImage, 2);
%                 intensityImage = imnoise(intensityImage/max(intensityImage(:)), 'gaussian', 0, 0.01);
%                 intensityImage = intensityImage * max(intensityImage(:));
%             end
%         catch
%             % If anything goes wrong, create a synthetic background
%             fprintf('Error loading images. Creating synthetic background.\n');
%             intensityImage = zeros(size(labeledMask));
%             for k = 1:max(labeledMask(:))
%                 cellMask = (labeledMask == k);
%                 intensityImage = intensityImage + cellMask * (1000 + 500*rand()); % Random intensity
%             end
%             % Add some texture to the synthetic background
%             intensityImage = imgaussfilt(intensityImage, 2);
%             intensityImage = imnoise(intensityImage/max(intensityImage(:)), 'gaussian', 0, 0.01);
%             intensityImage = intensityImage * max(intensityImage(:));
%         end
%     else
%         intensityImage = params.IntensityImage;
%     end
% 
%     % --- Step 2: Enhance the intensity image for better visualization ---
%     enhancedIntensity = enhanceIntensityImage(intensityImage);
% 
%     % --- Step 3: Create or get colormap ---
%     if ischar(params.ColorMap) || isstring(params.ColorMap)
%         % Use built-in MATLAB colormap
%         cmap_func = str2func(params.ColorMap);
%         cmap = cmap_func(256);
%     else
%         % Use custom colormap provided as array
%         cmap = params.ColorMap;
%     end
% 
%     % --- Step 4: Apply mask adjustment (dilation/erosion) ---
%     adjustedMask = labeledMask;
%     if params.MaskAdjustment ~= 0
%         for cellIdx = 1:max(labeledMask(:))
%             cellMask = (labeledMask == cellIdx);
% 
%             if params.MaskAdjustment > 0
%                 % Dilate the cell mask
%                 dilatedMask = imdilate(cellMask, strel('disk', params.MaskAdjustment));
%                 adjustedMask(dilatedMask) = cellIdx;
%             else
%                 % Erode the cell mask
%                 erodedMask = imerode(cellMask, strel('disk', abs(params.MaskAdjustment)));
%                 adjustedMask(cellMask & ~erodedMask) = 0;
%             end
%         end
%     end
% 
%     % --- Step 5: Normalize OMI_Index values to fixed range [0,1] ---
%     fixedRange = params.FixedRange;
%     OMI_norm = (OMI_Index - fixedRange(1)) / (fixedRange(2) - fixedRange(1));
%     OMI_norm(OMI_norm < 0) = 0;
%     OMI_norm(OMI_norm > 1) = 1;
% 
%     % --- Step 6: Create overlay image ---
%     % Convert grayscale intensity image to RGB
%     [h, w] = size(enhancedIntensity);
%     backgroundRGB = repmat(enhancedIntensity, [1 1 3]);
% 
%     % Create overlay mask and cell boundaries
%     overlayMask = zeros(h, w);
%     cellBoundaries = zeros(h, w);
% 
%     % For each cell, assign normalized OMI-Index value and create boundaries
%     for k = 1:length(OMI_Index)
%         if k <= max(adjustedMask(:))
%             overlayMask(adjustedMask == k) = OMI_norm(k);
% 
%             % Create cell boundaries for better visualization
%             cellOutline = bwperim(adjustedMask == k);
%             cellBoundaries = cellBoundaries | cellOutline;
%         end
%     end
% 
%     % Create color overlay from OMI_Index values
%     overlayImage = ind2rgb(uint8(overlayMask * 255) + 1, cmap);
% 
%     % Create alpha mask for semi-transparency
%     alphaMask = params.Transparency * (adjustedMask > 0);
% 
%     % Add a gentle blur to the alpha mask edges for smoother appearance
%     alphaBlurred = imgaussfilt(double(alphaMask), 0.5);
% 
%     % Combine background and overlay using alpha compositing
%     finalRGB = zeros(h, w, 3);
%     for c = 1:3
%         finalRGB(:,:,c) = backgroundRGB(:,:,c) .* (1 - alphaBlurred) + ...
%                           overlayImage(:,:,c) .* alphaBlurred;
%     end
% 
%     % Highlight cell boundaries
%     boundaryMask = imgaussfilt(double(cellBoundaries), 0.5); % Soften boundaries
%     for c = 1:3
%         finalRGB(:,:,c) = finalRGB(:,:,c) .* (1 - boundaryMask * 0.5);
%     end
% 
%     % --- Step 7: Create and save the figure ---
%     fig = figure('Visible', 'off', 'Position', [100, 100, 800, 700]);
% 
%     % Display the final image
%     ax = axes('Position', [0.05, 0.1, 0.8, 0.8]);
%     imshow(finalRGB, 'Parent', ax);
% 
%     % Add enhanced scale bar (MORE VISIBLE)
%     scaleBarLength = 100; % 100 µm scale bar
%     scaleBarPixels = round(scaleBarLength / Res);
%     scaleBarStart = [w-scaleBarPixels-40, h-40];
% 
%     % Make scale bar more prominent with background
%     % Draw scale bar background (black outline)
%     line([scaleBarStart(1)-2, scaleBarStart(1)+scaleBarPixels+2], [scaleBarStart(2)-2, scaleBarStart(2)-2], ...
%          'Color', 'black', 'LineWidth', 5);
%     line([scaleBarStart(1)-2, scaleBarStart(1)+scaleBarPixels+2], [scaleBarStart(2)+2, scaleBarStart(2)+2], ...
%          'Color', 'black', 'LineWidth', 5);
%     line([scaleBarStart(1)-2, scaleBarStart(1)-2], [scaleBarStart(2)-2, scaleBarStart(2)+2], ...
%          'Color', 'black', 'LineWidth', 5);
%     line([scaleBarStart(1)+scaleBarPixels+2, scaleBarStart(1)+scaleBarPixels+2], [scaleBarStart(2)-2, scaleBarStart(2)+2], ...
%          'Color', 'black', 'LineWidth', 5);
% 
%     % Draw scale bar (white)
%     line([scaleBarStart(1), scaleBarStart(1)+scaleBarPixels], [scaleBarStart(2), scaleBarStart(2)], ...
%          'Color', 'white', 'LineWidth', 3);
% 
%     % Add scale text with background
%     text(scaleBarStart(1)+scaleBarPixels/2, scaleBarStart(2)-20, ...
%          [num2str(scaleBarLength), ' \mum'], ...
%          'Color', 'white', 'HorizontalAlignment', 'center', ...
%          'FontWeight', 'bold', 'FontSize', 12, ...
%          'BackgroundColor', [0 0 0 0.5], 'Margin', 3);
% 
%     % Add colorbar
%     colormap(cmap);
%     c = colorbar('Position', [0.88, 0.1, 0.03, 0.8]);
%     c.Label.String = 'OMI-Index';
%     c.Label.FontSize = 12;
%     c.Label.FontWeight = 'bold';
%     c.TickLabels = arrayfun(@(x) sprintf('%.1f', x), linspace(fixedRange(1), fixedRange(2), length(c.Ticks)), 'UniformOutput', false);
%     caxis([0, 1]); % Fixed [0,1] range for the color scale
% 
%     % Add title
%     title('OMI-Index Metabolic Imaging', 'FontSize', 14, 'FontWeight', 'bold');
% 
%     % Add metadata as text box
%     meanOMI = mean(OMI_Index, 'omitnan');
%     stdOMI = std(OMI_Index, 'omitnan');
%     statsText = sprintf(['n = %d cells\n', ...
%                          'Mean OMI = %.2f ± %.2f\n', ...
%                          'Range: [%.2f, %.2f]'], ...
%                          length(OMI_Index), meanOMI, stdOMI, ...
%                          min(OMI_Index), max(OMI_Index));
%     annotation('textbox', [0.05, 0.01, 0.4, 0.08], ...
%                'String', statsText, ...
%                'EdgeColor', 'none', ...
%                'FitBoxToText', 'on', ...
%                'HorizontalAlignment', 'left', ...
%                'FontSize', 10);
% 
%     % Save the figure at high resolution
%     saveas(gcf, fullfile(DataDIR, [DataName, '_OMI_Index_Enhanced']), 'tiff');
%     print(gcf, fullfile(DataDIR, [DataName, '_OMI_Index_Enhanced']), '-dtiff', '-r300');
% 
%     % Close the figure to free memory
%     close(gcf);
% 
%     % Display information about applied settings
%     fprintf(['OMI-Index image created successfully with:\n', ...
%              '- Colormap: %s\n', ...
%              '- Mask adjustment: %d pixels\n', ...
%              '- Fixed range: [%.2f, %.2f]\n'], ...
%             char(params.ColorMap), params.MaskAdjustment, fixedRange(1), fixedRange(2));
% end
% 
% function enhancedImage = enhanceIntensityImage(I)
%     % Process the intensity image for better visualization
% 
%     % Basic preprocessing
%     I = mat2gray(I);
%     I = wdenoise2(I);
%     I = rescale(I);
%     I = imadjust(I);
% 
%     % Background subtraction
%     params = struct('se', offsetstrel('ball', 30, 5));
%     background = imopen(I, params.se);
%     cleanedImage = I - background;
% 
%     % Non-local means denoising for smoother appearance
%     cleanedImage = imnlmfilt(cleanedImage, 'DegreeOfSmoothing', 0.01);
% 
%     % Contrast enhancement
%     cleanedImage = adapthisteq(cleanedImage, "ClipLimit", 0.001, "NumTiles", [5 5]);
% 
%     % Final processing
%     cleanedImage = mat2gray(cleanedImage);
%     cleanedImage(isnan(cleanedImage)) = 0;
%     cleanedImage = (cleanedImage - min(cleanedImage(:))) ./ (max(cleanedImage(:)) - min(cleanedImage(:)) + eps('single'));
%     enhancedImage = imsharpen(cleanedImage);
% end
% 


% function denoised_image = removeStripeNoise(input_image)
%     % Remove stripe noise using wavelet transform
%     % This preserves cell morphology while targeting stripe patterns
% 
%     % Convert to double for processing
%     I = double(input_image);
%     if max(I(:)) > 1
%         I = I / max(I(:));
%     end
% 
%     % Select a wavelet that works well for directional features
%     wavelet = 'db4';  % Daubechies wavelet, good for natural images
% 
%     % Perform wavelet decomposition (3 levels is usually sufficient)
%     [C, S] = wavedec2(I, 3, wavelet);
% 
%     % Extract the detail coefficients at each level and direction
%     % Horizontal details (corresponding to vertical stripes)
%     hd1 = detcoef2('h', C, S, 1);
%     hd2 = detcoef2('h', C, S, 2);
%     hd3 = detcoef2('h', C, S, 3);
% 
%     % Vertical details (corresponding to horizontal stripes)
%     vd1 = detcoef2('v', C, S, 1);
%     vd2 = detcoef2('v', C, S, 2);
%     vd3 = detcoef2('v', C, S, 3);
% 
%     % Diagonal details (typically not affected by stripe noise)
%     dd1 = detcoef2('d', C, S, 1);
%     dd2 = detcoef2('d', C, S, 2);
%     dd3 = detcoef2('d', C, S, 3);
% 
%     % Get approximation coefficients
%     aa3 = appcoef2(C, S, wavelet, 3);
% 
%     % Create masks for the horizontal details (vertical stripes)
%     % We'll suppress coefficients that represent stripe patterns
% 
%     % Level 1 (finest detail) - most stripe noise appears here
%     h1_mask = zeros(size(hd1));
%     h1_std = std(hd1(:));
%     h1_threshold = 1.5 * h1_std;  % Adaptive threshold
%     h1_mask(abs(hd1) > h1_threshold) = 1;
%     hd1_filtered = hd1 .* (1 - h1_mask);
% 
%     % Level 2 - medium-scale stripe patterns
%     h2_mask = zeros(size(hd2));
%     h2_std = std(hd2(:));
%     h2_threshold = 1.2 * h2_std;
%     h2_mask(abs(hd2) > h2_threshold) = 1;
%     hd2_filtered = hd2 .* (1 - h2_mask);
% 
%     % Level 3 - large-scale stripe patterns
%     h3_mask = zeros(size(hd3));
%     h3_std = std(hd3(:));
%     h3_threshold = 1.0 * h3_std;
%     h3_mask(abs(hd3) > h3_threshold) = 1;
%     hd3_filtered = hd3 .* (1 - h3_mask);
% 
%     % Now handle vertical details (horizontal stripes) similarly
%     v1_mask = zeros(size(vd1));
%     v1_std = std(vd1(:));
%     v1_threshold = 1.5 * v1_std;
%     v1_mask(abs(vd1) > v1_threshold) = 1;
%     vd1_filtered = vd1 .* (1 - v1_mask);
% 
%     v2_mask = zeros(size(vd2));
%     v2_std = std(vd2(:));
%     v2_threshold = 1.2 * v2_std;
%     v2_mask(abs(vd2) > v2_threshold) = 1;
%     vd2_filtered = vd2 .* (1 - v2_mask);
% 
%     v3_mask = zeros(size(vd3));
%     v3_std = std(vd3(:));
%     v3_threshold = 1.0 * v3_std;
%     v3_mask(abs(vd3) > v3_threshold) = 1;
%     vd3_filtered = vd3 .* (1 - v3_mask);
% 
%     % Replace the original coefficients with filtered ones
%     C_filtered = C;
% 
%     % Calculate sizes and indices for updating coefficient vector
%     len_aa3 = prod(size(aa3));
%     len_hd3 = prod(size(hd3));
%     len_vd3 = prod(size(vd3));
%     len_dd3 = prod(size(dd3));
%     len_hd2 = prod(size(hd2));
%     len_vd2 = prod(size(vd2));
%     len_dd2 = prod(size(dd2));
%     len_hd1 = prod(size(hd1));
%     len_vd1 = prod(size(vd1));
%     len_dd1 = prod(size(dd1));
% 
%     % Indices for level 3
%     idx_aa3 = 1:len_aa3;
%     idx_hd3 = len_aa3 + (1:len_hd3);
%     idx_vd3 = len_aa3 + len_hd3 + (1:len_vd3);
%     idx_dd3 = len_aa3 + len_hd3 + len_vd3 + (1:len_dd3);
% 
%     % Indices for level 2
%     idx_hd2 = len_aa3 + len_hd3 + len_vd3 + len_dd3 + (1:len_hd2);
%     idx_vd2 = len_aa3 + len_hd3 + len_vd3 + len_dd3 + len_hd2 + (1:len_vd2);
%     idx_dd2 = len_aa3 + len_hd3 + len_vd3 + len_dd3 + len_hd2 + len_vd2 + (1:len_dd2);
% 
%     % Indices for level 1
%     idx_hd1 = len_aa3 + len_hd3 + len_vd3 + len_dd3 + len_hd2 + len_vd2 + len_dd2 + (1:len_hd1);
%     idx_vd1 = len_aa3 + len_hd3 + len_vd3 + len_dd3 + len_hd2 + len_vd2 + len_dd2 + len_hd1 + (1:len_vd1);
% 
%     % Update the coefficient vector with the filtered values
%     C_filtered(idx_hd3) = hd3_filtered(:);
%     C_filtered(idx_vd3) = vd3_filtered(:);
%     C_filtered(idx_hd2) = hd2_filtered(:);
%     C_filtered(idx_vd2) = vd2_filtered(:);
%     C_filtered(idx_hd1) = hd1_filtered(:);
%     C_filtered(idx_vd1) = vd1_filtered(:);
% 
%     % Reconstruct the image
%     denoised_image = waverec2(C_filtered, S, wavelet);
% 
%     % Ensure output has same type as input
%     if isa(input_image, 'single')
%         denoised_image = single(denoised_image);
%     elseif isa(input_image, 'uint8')
%         denoised_image = uint8(denoised_image * 255);
%     elseif isa(input_image, 'uint16')
%         denoised_image = uint16(denoised_image * 65535);
%     end
% 
%     return;
% end
% 

function CreateOMIOverlay(labeledMask, OMI_Index, Res, DataDIR, DataName, varargin)
    % CreateOMIOverlay - Creates an elegant pseudocolor overlay of OMI-Index on intensity image
    %
    % Inputs:
    %   labeledMask     - Labeled mask of segmented cells
    %   OMI_Index       - Array of OMI-Index values for each cell
    %   Res             - Resolution in um/pixel
    %   DataDIR         - Directory to save output image
    %   DataName        - Base name for the output file
    %   varargin        - Optional parameters:
    %                     'MaskAdjustment' - Value to dilate (positive) or erode (negative) masks
    %                     'Colormap' - String with colormap name (default: 'jet')
    %
    % Output:
    %   Saves a journal-ready pseudocolor OMI-Index visualization
    
    % Parse optional inputs
    p = inputParser;
    addParameter(p, 'MaskAdjustment', 0, @isnumeric);  % Default: no adjustment
    addParameter(p, 'Colormap', 'jet', @ischar);       % Default: jet colormap (blue to red)
    parse(p, varargin{:});
    
    maskAdjustment = p.Results.MaskAdjustment;
    cmapName = p.Results.Colormap;
    
    % --- Step 1: Get intensity image for background ---
    try
        % Try to load the NADH intensity image from the current directory
        NADHFiles = dir(fullfile(DataDIR, '../RawData**/NADH/**/Events.Tiff'));
        FADFiles = dir(fullfile(DataDIR, '../RawData**/FAD/**/Events.Tiff'));
        
        if ~isempty(NADHFiles) && ~isempty(FADFiles)
            NADH_image = imread(NADHFiles(1).name);
            FAD_image = imread(FADFiles(1).name);
            intensityImage = NADH_image + FAD_image; % Use combined intensity like S_Ev
        else
            % If we can't find the original images, create a synthetic background
            fprintf('Original intensity images not found. Creating synthetic background.\n');
            intensityImage = zeros(size(labeledMask));
            for k = 1:max(labeledMask(:))
                cellMask = (labeledMask == k);
                intensityImage = intensityImage + cellMask * (1000 + 500*rand()); % Random intensity
            end
            % Add some texture to the synthetic background
            intensityImage = imgaussfilt(intensityImage, 2);
            intensityImage = imnoise(intensityImage/max(intensityImage(:)), 'gaussian', 0, 0.01);
            intensityImage = intensityImage * max(intensityImage(:));
        end
    catch
        % If anything goes wrong, create a synthetic background
        fprintf('Error loading images. Creating synthetic background.\n');
        intensityImage = zeros(size(labeledMask));
        for k = 1:max(labeledMask(:))
            cellMask = (labeledMask == k);
            intensityImage = intensityImage + cellMask * (1000 + 500*rand()); % Random intensity
        end
        % Add some texture to the synthetic background
        intensityImage = imgaussfilt(intensityImage, 2);
        intensityImage = imnoise(intensityImage/max(intensityImage(:)), 'gaussian', 0, 0.01);
        intensityImage = intensityImage * max(intensityImage(:));
    end
    
    % --- Step 2: Enhance the intensity image for better visualization ---
    enhancedIntensity = enhanceIntensityImage(intensityImage);
    
    % --- Step 3: Create colormap ---
    % Use specified colormap or default to jet (blue to red)
    switch lower(cmapName)
        case 'jet'
            cmap = jet(256);  % Blue to red transition
        case 'parula'
            cmap = parula(256);
        case 'hot'
            cmap = hot(256);
        case 'cool'
            cmap = cool(256);
        case 'hsv'
            cmap = hsv(256);
        case 'viridis'
            cmap = createViridisColormap(256);
        otherwise
            try
                % Try to use the specified colormap name
                cmap = eval([cmapName, '(256)']);
            catch
                warning('Colormap "%s" not found. Using jet instead.', cmapName);
                cmap = jet(256);
            end
    end
    
    % --- Step 4: Normalize OMI_Index values to [0,1] ---
    % Normalize all values to [0,1] range consistently
    OMI_norm = rescale(OMI_Index, 0, 1);  % Simple normalization to [0,1]
    
    % Store min/max values for display
    minOMI = min(OMI_Index, [], 'omitnan');
    maxOMI = max(OMI_Index, [], 'omitnan');
    
    % --- Step 5: Create overlay image ---
    % Convert grayscale intensity image to RGB
    [h, w] = size(enhancedIntensity);
    backgroundRGB = repmat(enhancedIntensity, [1 1 3]);
    
    % Create overlay mask and cell boundaries
    overlayMask = zeros(h, w);
    cellBoundaries = zeros(h, w);
    
    % Apply mask adjustment (dilation or erosion) if requested
    adjustedMask = labeledMask;
    if maskAdjustment ~= 0
        % For each cell, adjust its mask individually to preserve labels
        for k = 1:max(labeledMask(:))
            cellMask = (labeledMask == k);
            if maskAdjustment > 0
                % Dilate mask
                adjustedCellMask = imdilate(cellMask, strel('disk', maskAdjustment));
                % Ensure no overlap with other cells
                adjustedCellMask = adjustedCellMask & ~(labeledMask > 0 & labeledMask ~= k);
            else
                % Erode mask (negative adjustment value)
                adjustedCellMask = imerode(cellMask, strel('disk', abs(maskAdjustment)));
            end
            adjustedMask(adjustedCellMask) = k;
        end
    end
    
    % For each cell, assign normalized OMI-Index value and create boundaries
    for k = 1:length(OMI_Index)
        if k <= max(adjustedMask(:))
            overlayMask(adjustedMask == k) = OMI_norm(k);
            
            % Create cell boundaries for better visualization
            cellOutline = bwperim(adjustedMask == k);
            cellBoundaries = cellBoundaries | cellOutline;
        end
    end
    
    % Create color overlay from OMI_Index values
    overlayImage = ind2rgb(uint8(overlayMask * 255) + 1, cmap);
    
    % Create alpha mask for semi-transparency (0.7 inside cells, 0 outside)
    alphaMask = 0.7 * (adjustedMask > 0);
    
    % Add a gentle blur to the alpha mask edges for smoother appearance
    alphaBlurred = imgaussfilt(double(alphaMask), 0.5);
    
    % Combine background and overlay using alpha compositing
    finalRGB = zeros(h, w, 3);
    for c = 1:3
        finalRGB(:,:,c) = backgroundRGB(:,:,c) .* (1 - alphaBlurred) + ...
                          overlayImage(:,:,c) .* alphaBlurred;
    end
    
    % Highlight cell boundaries
    boundaryMask = imgaussfilt(double(cellBoundaries), 0.5); % Soften boundaries
    for c = 1:3
        finalRGB(:,:,c) = finalRGB(:,:,c) .* (1 - boundaryMask * 0.5);
    end
    
    % --- Step 6: Create and save the figure ---
    fig = figure('Visible', 'off', 'Position', [100, 100, 800, 700]);
    
    % Display the final image
    ax = axes('Position', [0.05, 0.1, 0.8, 0.8]);
    imshow(finalRGB, 'Parent', ax);
    
    % Add scale bar with improved visibility
    scaleBarLength = 20; % 100 µm scale bar
    scaleBarPixels = round(scaleBarLength / Res);
    scaleBarStart = [w-scaleBarPixels-20, h-20];
    
    % Draw scale bar with black outline for better visibility
    % First draw a thicker black background
    line([scaleBarStart(1), scaleBarStart(1)+scaleBarPixels], [scaleBarStart(2), scaleBarStart(2)], ...
         'Color', 'black', 'LineWidth', 3);
    % Then overlay the white bar
    line([scaleBarStart(1), scaleBarStart(1)+scaleBarPixels], [scaleBarStart(2), scaleBarStart(2)], ...
         'Color', 'white', 'LineWidth', 3);
    
    % Add text with improved visibility (black outline)
    scaleBarText = [num2str(scaleBarLength), ' \mum'];
    
    % Black outline text for contrast
    text(scaleBarStart(1)+scaleBarPixels/2, scaleBarStart(2)-15, scaleBarText, ...
         'Color', 'w', 'HorizontalAlignment', 'center', ...
         'FontWeight', 'bold', 'FontSize', 12, 'EdgeColor', 'black');
    % White text on top
    text(scaleBarStart(1)+scaleBarPixels/2, scaleBarStart(2)-15, scaleBarText, ...
         'Color', 'w', 'HorizontalAlignment', 'center', ...
         'FontWeight', 'bold', 'FontSize', 12);
    
    % Add colorbar with normalized range [0,1]
    colormap(cmap);
    c = colorbar('Position', [0.88, 0.1, 0.03, 0.8]);
    c.Label.String = 'OMI-Index';
    c.Label.FontSize = 12;
    c.Label.FontWeight = 'bold';
    caxis([0, 1]);  % Fixed range from 0 to 1 for consistent visualization
    
    % Add title
    title('OMI-Index Metabolic Imaging', 'FontSize', 14, 'FontWeight', 'bold');
    
    % Add metadata as text box with original and normalized values
    meanOMI = mean(OMI_Index, 'omitnan');
    stdOMI = std(OMI_Index, 'omitnan');
    
    statsText = sprintf(['n = %d cells\n', ...
                         'Mean OMI = %.2f ± %.2f\n', ...
                         'Original range: [%.2f, %.2f]\n', ...
                         'Normalized to: [0.00, 1.00]'], ...
                         length(OMI_Index), meanOMI, stdOMI, ...
                         minOMI, maxOMI);
    
    % Create text box with black outline for better visibility
    % annotation('textbox', [0.05, 0.01, 0.4, 0.1], ...
    %            'String', statsText, ...
    %            'EdgeColor', 'black', ...
    %            'FitBoxToText', 'on', ...
    %            'HorizontalAlignment', 'left', ...
    %            'FontSize', 10, ...
    %            'BackgroundColor', [1 1 1 0.7]); % Semi-transparent white background
    % 
    % Save the figure at high resolution
    saveas(gcf, fullfile(DataDIR, [DataName, '_OMI_Index_Enhanced']), 'tiff');
    print(gcf, fullfile(DataDIR, [DataName, '_OMI_Index_Enhanced']), '-dtiff', '-r300');
    
    % Close the figure to free memory
    close(gcf);
end

function enhancedImage = enhanceIntensityImage(I)
    % Process the intensity image for better visualization
    
    % Basic preprocessing
    I = mat2gray(I);
    I = wdenoise2(I);
    I = rescale(I);
    I = imadjust(I);
    
    % Background subtraction
    params = struct('se', offsetstrel('ball', 30, 5));
    background = imopen(I, params.se);
    cleanedImage = I - background;
    
    % Non-local means denoising for smoother appearance
    cleanedImage = imnlmfilt(cleanedImage, 'DegreeOfSmoothing', 0.01);
    
    % Contrast enhancement
    cleanedImage = adapthisteq(cleanedImage, "ClipLimit", 0.001, "NumTiles", [5 5]);
    
    % Final processing
    cleanedImage = mat2gray(cleanedImage);
    cleanedImage(isnan(cleanedImage)) = 0;
    cleanedImage = (cleanedImage - min(cleanedImage(:))) ./ (max(cleanedImage(:)) - min(cleanedImage(:)) + eps('single'));
    enhancedImage = imsharpen(cleanedImage);
end

function cmap = createViridisColormap(n)
    % Create a perceptually uniform colormap similar to viridis
    % This is a colorblind-friendly colormap that transitions from deep blue
    % to light yellow, through green
    
    % Define key colors in the colormap (sampled from viridis)
    colors = [
        0.267004, 0.004874, 0.329415;  % Deep purple
        0.253935, 0.265254, 0.529983;  % Purple-blue
        0.163625, 0.471133, 0.558148;  % Blue-green
        0.134692, 0.658636, 0.517649;  % Green
        0.477504, 0.821444, 0.318195;  % Light green
        0.866119, 0.863379, 0.197866   % Yellow
    ];
    
    % Interpolate to create full colormap
    x = linspace(0, 1, size(colors, 1));
    xi = linspace(0, 1, n);
    
    % Interpolate each color channel
    r = interp1(x, colors(:, 1), xi, 'pchip');
    g = interp1(x, colors(:, 2), xi, 'pchip');
    b = interp1(x, colors(:, 3), xi, 'pchip');
    
    % Combine channels
    cmap = [r', g', b'];
end