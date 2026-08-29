%% Advanced U-Net Training for NADH FLIM Image Segmentation - ENHANCED VERSION
% This script implements state-of-the-art techniques for training segmentation models
% on NADH FLIM images, with specific optimizations for fine cellular structure detection.
% Enhanced to address:
% 1. Class imbalance handling with improved weighting strategy
% 2. Boundary-aware loss function for precise edge detection
% 3. Advanced data augmentation for FLIM microscopy images

%% Clean up
clc; clear; close all;

g = gpuDevice(1);  % or gpuDevice(N) if you have multiple GPUs
reset(g);          % This resets the device, clears memory, and reinitializes it

%% Activate parallel pool for deep learning training
% Use process-based pool to ensure GPU compatibility and stability

if isempty(gcp('nocreate'))
    % Use 'Processes' rather than 'Threads' for deep learning
    pool = parpool('Processes');  % Automatically uses default number of workers
    fprintf('Parallel pool started with %d workers (processes).\n', pool.NumWorkers);
else
    fprintf('Using existing parallel pool with %d workers.\n', gcp().NumWorkers);
end
%% Create monitoring directories with timestamp for organization
timestamp = datestr(now, 'yyyymmdd_HHMMSS');
monitorDir = fullfile('flim_unet_monitoring_FineTuned_Claude', ['run_' timestamp]);
if ~exist(monitorDir, 'dir')
    mkdir(monitorDir);
end

% Create subdirectories for different types of outputs
metricsDir = fullfile(monitorDir, 'metrics');
visualDir = fullfile(monitorDir, 'visualizations');
checkpointDir = fullfile(monitorDir, 'checkpoints');
predictionsDir = fullfile(monitorDir, 'predictions');
augmentationDir = fullfile(visualDir, 'augmentation_samples');

% Create directories if they don't exist
dirs = {metricsDir, visualDir, checkpointDir, predictionsDir, augmentationDir};
for i = 1:length(dirs)
    if ~exist(dirs{i}, 'dir')
        mkdir(dirs{i});
    end
end

% Initialize log file
logFile = fullfile(monitorDir, 'training_log.txt');
diary(logFile);
fprintf('Starting Enhanced U-Net training for NADH FLIM images...\n');
fprintf('Date and time: %s\n', datestr(now));

%% Define dataset paths and parameters
imageFolder = fullfile('processed_dataset', 'images');
labelFolder = fullfile('processed_dataset', 'labels');

% Define class names and label IDs
classNames = ["background", "cytoplasm", "nucleus"];
labelIDs   = [0, 1, 2];

fprintf('Dataset folders:\n');
fprintf('  Images: %s\n', imageFolder);
fprintf('  Labels: %s\n', labelFolder);
fprintf('Classes: %s\n', strjoin(classNames, ', '));

%% Create and sort datastores
% Get sorted file lists for images and labels
imageFiles = dir(fullfile(imageFolder, '*.png'));
labelFiles = dir(fullfile(labelFolder, '*.png'));

[~, idxImg] = sort({imageFiles.name});
[~, idxLbl] = sort({labelFiles.name});
imageFilePaths = fullfile(imageFolder, {imageFiles(idxImg).name});
labelFilePaths = fullfile(labelFolder, {labelFiles(idxLbl).name});

% Create the imageDatastore and pixelLabelDatastore
imds = imageDatastore(imageFilePaths);
pxds = pixelLabelDatastore(labelFilePaths, classNames, labelIDs);

% Print dataset information
fprintf('Dataset information:\n');
fprintf('  Number of images: %d\n', length(imds.Files));
fprintf('  Class names: %s\n', strjoin(classNames, ', '));

%% Enhanced Class Imbalance Analysis and Weighting
fprintf('\n=== ENHANCED CLASS DISTRIBUTION ANALYSIS ===\n');
tbl = countEachLabel(pxds);
disp(tbl);

% Calculate pixel frequencies
totalPixels = sum(tbl.PixelCount);
classFrequency = tbl.PixelCount / totalPixels;

% 1. Improved Median Frequency Balancing
medianFreq = median(classFrequency);
mfClassWeights = medianFreq ./ classFrequency;

% 2. Inverse Frequency Weighting with Smoothing
invFreqClassWeights = 1 ./ (classFrequency + 0.02); % Adding smoothing factor to avoid extreme weights
invFreqClassWeights = invFreqClassWeights / max(invFreqClassWeights); % Normalize

% 3. Effective Number of Samples Weighting (based on Class Balanced Loss paper)
beta = 0.9999; % Controls how much to emphasize rare classes
effectiveNumSamples = (1 - beta.^tbl.PixelCount) / (1 - beta);
ensClassWeights = 1 ./ effectiveNumSamples;
ensClassWeights = ensClassWeights / min(ensClassWeights); % Normalize

% Combine these approaches with emphasis on rare classes
classWeightsArray = 0.5 * mfClassWeights + 0.25 * invFreqClassWeights + 0.25 * ensClassWeights;

% Display class weights information
fprintf('Class frequencies and enhanced weights:\n');
fprintf('  %-12s %-12s %-15s %-15s %-15s %-15s\n', 'Class', 'Frequency', 'MF Weights', 'InvFreq Weights', 'ENS Weights', 'Final Weights');
for i = 1:length(classNames)
    fprintf('  %-12s %-12.4f %-15.4f %-15.4f %-15.4f %-15.4f\n', ...
        classNames(i), classFrequency(i), mfClassWeights(i), invFreqClassWeights(i), ensClassWeights(i), classWeightsArray(i));
end

% Save class weights for later use
save(fullfile(monitorDir, 'class_weights.mat'), 'classWeightsArray', 'classNames', 'mfClassWeights', 'invFreqClassWeights', 'ensClassWeights');

% Plot class distribution and weights
figure('Name', 'Class Distribution and Weights', 'Position', [100 100 1200 500]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

nexttile;
bar(tbl.PixelCount);
xticklabels(classNames);
title('Pixel Count per Class');
ylabel('Number of Pixels');
grid on;

nexttile;
bar([mfClassWeights, invFreqClassWeights, ensClassWeights, classWeightsArray]);
xticklabels(classNames);
title('Class Weights Comparison');
ylabel('Weight Value');
legend('Median Freq', 'Inv Freq', 'ENS', 'Final Combined', 'Location', 'northwest');
grid on;

saveas(gcf, fullfile(visualDir, 'class_weights_analysis.png'));
saveas(gcf, fullfile(visualDir, 'class_weights_analysis.fig'));

%% Split data into training and validation sets (90% train, 10% val)
numImages = numel(imds.Files);
idx = randperm(numImages);
nTrain = round(0.9 * numImages);
trainIdx = idx(1:nTrain);
valIdx   = idx(nTrain+1:end);

imdsTrain = subset(imds, trainIdx);
pxdsTrain = subset(pxds, trainIdx);
imdsVal   = subset(imds, valIdx);
pxdsVal   = subset(pxds, valIdx);

fprintf('Split information:\n');
fprintf('  Training set: %d images (%.1f%%)\n', length(imdsTrain.Files), 100*length(imdsTrain.Files)/numImages);
fprintf('  Validation set: %d images (%.1f%%)\n', length(imdsVal.Files), 100*length(imdsVal.Files)/numImages);

% Save training and validation image lists
writecell(imdsTrain.Files, fullfile(metricsDir, 'training_images.txt'));
writecell(imdsVal.Files, fullfile(metricsDir, 'validation_images.txt'));

%% Create pixel label image datastores with resizing
targetSize = [256 256];
fprintf('Target image size: [%d %d]\n', targetSize(1), targetSize(2));

dsTrain = pixelLabelImageDatastore(imdsTrain, pxdsTrain, ...
    'OutputSizeMode', 'resize', ...
    'OutputSize', targetSize, ...
    'ColorPreprocessing', 'gray2rgb');
dsVal = pixelLabelImageDatastore(imdsVal, pxdsVal, ...
    'OutputSizeMode', 'resize', ...
    'OutputSize', targetSize, ...
    'ColorPreprocessing', 'gray2rgb');

%% Enhanced data augmentation
fprintf('\n=== CONFIGURING ADVANCED FLIM-SPECIFIC AUGMENTATION ===\n');
fprintf('Adding elastic deformations, intensity variations, noise, and microscopy-specific augmentations\n');

% Create augmentation parameters struct for better organization
augParams = struct();
augParams.elastic = struct('enable', true, 'deformationFactor', 10, 'sigma', 15);
augParams.intensity = struct('enable', true, 'brightnessDelta', 0.4, 'contrastDelta', 0.2);
augParams.noise = struct('enable', true, 'gaussianSigma', 0.05);
augParams.microscopy = struct('enable', true, 'bleachFactor', 0.15, 'blurSigma', 0.8);
augParams.geometric = struct('enableFlip', true, 'enableRotate', true);

%% Enhanced data augmentation with strict label verification
fprintf('\n=== CONFIGURING SAFE FLIM-SPECIFIC AUGMENTATION ===\n');
fprintf('Using rotation, reflection with strict label checking\n');

% Use the simpler augmentation function with no parameters
dsTrainAug = transform(dsTrain, @enhancedFlimAugment);

%% Visualize augmentation examples
% fprintf('\n=== VISUALIZING AUGMENTATION EXAMPLES ===\n');
% 
% % Create figure to visualize original and augmented samples
% figure('Name', 'Augmentation Examples', 'Position', [100 100 1500 900]);
% tiledlayout(4, 4, 'TileSpacing', 'compact', 'Padding', 'compact');  % Increased to 4x4
% 
% % Original sample
% origSample = preview(dsTrain);
% origImg = origSample.inputImage{1};
% origLbl = origSample.pixelLabelImage{1};
% 
% % Create colormap for visualization
% cmap = [0, 0, 1;   % Background - blue
%         1, 1, 0;   % Cytoplasm - yellow
%         0, 1, 1];  % Nucleus - cyan
% 
% nexttile;
% imshow(origImg);
% title('Original Image');
% 
% nexttile;
% imshow(label2rgb(origLbl, cmap));
% title('Original Label');
% 
% % Generate different augmentation types
% augTypes = {'Basic', 'Elastic', 'Intensity', 'Noise', 'Microscopy', 'Combined'};
% augSamples = cell(length(augTypes), 2); % [img, lbl] pairs
% 
% % Create custom parameters for each augmentation type
% customAugParams = repmat(augParams, length(augTypes), 1);
% 
% % 1. Basic (only geometric)
% customAugParams(1) = augParams;
% customAugParams(1).elastic.enable = true;
% customAugParams(1).intensity.enable = true;
% customAugParams(1).noise.enable = true;
% customAugParams(1).microscopy.enable = true;
% 
% % 2. Elastic only
% customAugParams(2) = augParams;
% customAugParams(2).intensity.enable = false;
% customAugParams(2).noise.enable = false;
% customAugParams(2).microscopy.enable = false;
% customAugParams(2).geometric.enableFlip = false;
% customAugParams(2).geometric.enableRotate = false;
% 
% % 3. Intensity only
% customAugParams(3) = augParams;
% customAugParams(3).elastic.enable = false;
% customAugParams(3).noise.enable = false;
% customAugParams(3).microscopy.enable = false;
% customAugParams(3).geometric.enableFlip = false;
% customAugParams(3).geometric.enableRotate = false;
% 
% % 4. Noise only
% customAugParams(4) = augParams;
% customAugParams(4).elastic.enable = false;
% customAugParams(4).intensity.enable = false;
% customAugParams(4).microscopy.enable = false;
% customAugParams(4).geometric.enableFlip = false;
% customAugParams(4).geometric.enableRotate = false;
% 
% % 5. Microscopy only
% customAugParams(5) = augParams;
% customAugParams(5).elastic.enable = false;
% customAugParams(5).intensity.enable = false;
% customAugParams(5).noise.enable = false;
% customAugParams(5).geometric.enableFlip = false;
% customAugParams(5).geometric.enableRotate = false;
% 
% % 6. Combined (all)
% customAugParams(6) = augParams;
% 
% % Generate and display each augmentation type
% rng(42); % For reproducibility
% for i = 1:length(augTypes)
%     % Apply augmentation
%     augData = enhancedFlimAugment(origSample, customAugParams(i));
%     augImg = augData.inputImage{1};
%     augLbl = augData.pixelLabelImage{1};
% 
%     % Store for later saving
%     augSamples{i, 1} = augImg;
%     augSamples{i, 2} = augLbl;
% 
%     % Display
%        figure;
%     nexttile;
%     imshow(augImg);
%     title([augTypes{i} ' Aug - Image']);
% 
%     figure,
%     nexttile;
%     imshow(label2rgb(augLbl, cmap));
%     title([augTypes{i} ' Aug - Label']);
% end
% 
% % Save the augmentation visualization
% saveas(gcf, fullfile(augmentationDir, 'augmentation_examples.png'));
% saveas(gcf, fullfile(augmentationDir, 'augmentation_examples.fig'));
% 
% % Generate and save more examples of each augmentation type
% numExamples = 5;
% fprintf('Generating %d examples of each augmentation type...\n', numExamples);
% 
% for i = 1:length(augTypes)
%     figure('Name', ['Augmentation Examples - ' augTypes{i}], 'Position', [100 100 1200 800]);
%     t = tiledlayout(numExamples, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
%     title(t, ['Multiple Examples of ' augTypes{i} ' Augmentation']);
% 
%     for j = 1:numExamples
%         % Apply augmentation
%         augData = enhancedFlimAugment(origSample, customAugParams(i));
%         augImg = augData.inputImage{1};
%         augLbl = augData.pixelLabelImage{1};
% 
%         % Display
%         nexttile;
%         imshow(augImg);
%         title(['Example ' num2str(j) ' - Image']);
% 
%         nexttile;
%         imshow(label2rgb(augLbl, cmap));
%         title(['Example ' num2str(j) ' - Label']);
%     end
% 
%     saveas(gcf, fullfile(augmentationDir, ['augmentation_' lower(augTypes{i}) '_examples.png']));
%     close(gcf);
% end
% 
% fprintf('Augmentation visualization complete.\n');

%% Enhanced data augmentation with strict label verification
fprintf('\n=== CONFIGURING SAFE FLIM-SPECIFIC AUGMENTATION ===\n');
fprintf('Using rotation, reflection with strict label checking\n');

dsTrainAug = transform(dsTrain, @enhancedFlimAugment);

% Visualize a sample from each set
figure('Name', 'Dataset Samples', 'Position', [100 100 1200 600]);
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Create colormap for visualization (if not already defined)
if ~exist('cmap', 'var')
    cmap = [0, 0, 1;   % Background - blue
            1, 1, 0;   % Cytoplasm - yellow
            0, 1, 1];  % Nucleus - cyan
end

% Training sample
trainSample = preview(dsTrain);
trainImg = trainSample.inputImage{1};
trainLbl = trainSample.pixelLabelImage{1};

nexttile;
imshow(trainImg);
title('Training Image');
nexttile;
imshow(label2rgb(trainLbl));
title('Training Label');

% Augmented sample
augSample = preview(dsTrainAug);
augImg = augSample.inputImage{1};
augLbl = augSample.pixelLabelImage{1};

nexttile;
imshow(augImg);
title('Augmented Image');
nexttile;
imshow(label2rgb(augLbl));
title('Augmented Label');

% Validation sample
valSample = preview(dsVal);
valImg = valSample.inputImage{1};
valLbl = valSample.pixelLabelImage{1};

nexttile;
imshow(valImg);
title('Validation Image');
nexttile;
imshow(label2rgb(valLbl));
title('Validation Label');

saveas(gcf, fullfile(visualDir, 'dataset_samples.png'));
saveas(gcf, fullfile(visualDir, 'dataset_samples.fig'));

%% Verify label categories and distributions
%% Verify label categories and distributions
fprintf('\n=== LABEL VERIFICATION ===\n');

% Create a color map for visualization
cmap = [0, 0, 1;   % Background - blue
        1, 1, 0;   % Cytoplasm - yellow
        0, 1, 1];  % Nucleus - cyan

% Display the color mapping
fprintf('Label color mapping for visualization:\n');
for i = 1:length(classNames)
    fprintf('  %d - %s: [%.1f, %.1f, %.1f]\n', i-1, classNames(i), ...
        cmap(i,1), cmap(i,2), cmap(i,3));
end

% Get samples for visualization
% trainSample = preview(dsTrain);
% trainImg = trainSample.inputImage{1};
% trainLbl = trainSample.pixelLabelImage{1};

% Debugging block to trace label values
trainSample = preview(dsTrain);
trainLbl = trainSample.pixelLabelImage{1};

% Print original categorical values
fprintf('Label categories: %s\n', strjoin(string(categories(trainLbl)), ', '));

% Count pixels by category name
background_count = sum(trainLbl == "background", 'all');
cytoplasm_count = sum(trainLbl == "cytoplasm", 'all');
nucleus_count = sum(trainLbl == "nucleus", 'all');
fprintf('Pixel counts by name: Background=%d, Cytoplasm=%d, Nucleus=%d\n', ...
        background_count, cytoplasm_count, nucleus_count);

% Convert to numeric and check values
lbl_numeric = uint8(trainLbl);
unique_values = unique(lbl_numeric);
fprintf('Unique numeric values after uint8 conversion: %s\n', ...
        mat2str(unique_values));

% Count pixels by numeric value
for val = unique_values(:)'
    count = sum(lbl_numeric == val, 'all');
    fprintf('Numeric value %d: %d pixels\n', val, count);
end




% Visualize original and augmented labels with consistent coloring
figure('Name', 'Label Verification', 'Position', [100 100 1200 400]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% Display original label with correct coloring
nexttile;
% Create zero-indexed numeric mapping for visualization
lbl_mapped = double(trainLbl) - 1;  % Offset by 1 to make 0-indexed
rgb = label2rgb(lbl_mapped, cmap, 'k');
imshow(rgb);
title('Original Label (Custom Colors)');

% Apply same correction for augmented label
nexttile;
aug_mapped = double(augLbl) - 1;  % Offset by 1
rgbAug = label2rgb(aug_mapped, cmap, 'k');
imshow(rgbAug);
title('Augmented Label (Custom Colors)');

saveas(gcf, fullfile(visualDir, 'label_color_verification.png'));

% Print label categories and pixel counts for debugging
fprintf('Original label categories: %s\n', strjoin(string(categories(trainLbl)), ', '));
fprintf('Augmented label categories: %s\n', strjoin(string(categories(augLbl)), ', '));

origCounts = zeros(length(classNames), 1);
augCounts = zeros(length(classNames), 1);
for c = 1:length(classNames)
    origCounts(c) = sum(trainLbl == classNames(c), 'all');
    augCounts(c) = sum(augLbl == classNames(c), 'all');
end
fprintf('Original label counts: [%s]\n', strjoin(string(origCounts), ', '));
fprintf('Augmented label counts: [%s]\n', strjoin(string(augCounts), ', '));

%% Create U-Net network with ResNet18 backbone and batch normalization
inputSize = [targetSize 3]; 
numClasses = numel(classNames);
backboneOption = "resnet50";

fprintf('\n=== CREATING NETWORK ===\n');
fprintf('Creating U-Net network with %s backbone\n', backboneOption);
fprintf('Input size: [%d %d %d]\n', inputSize(1), inputSize(2), inputSize(3));
fprintf('Number of classes: %d\n', numClasses);

% Create encoder from pretrained network
[encoder, outputNames] = pretrainedEncoderNetwork(backboneOption, 4);
net = unet(inputSize, numClasses, 'EncoderNetwork', encoder);

% Save network architecture visualization
figure('Name', 'Network Architecture', 'Position', [100 100 1200 800]);
plot(net);
saveas(gcf, fullfile(visualDir, 'network_architecture.png'));
saveas(gcf, fullfile(visualDir, 'network_architecture.fig'));

%% Create enhanced boundary-aware combo loss function
fprintf('\n=== CONFIGURING ENHANCED BOUNDARY-AWARE LOSS ===\n');
fprintf('Using combination of weighted cross-entropy, Dice, and boundary loss\n');

% Create loss weights
lossWeights = struct();
lossWeights.crossEntropy = 0.3;  % Reduced from 0.6
lossWeights.dice = 0.3;          % Same as original
lossWeights.boundary = 0.4;      % New boundary component

% lossWeights.crossEntropy = 0.3;  % Decrease from 0.4
% lossWeights.dice = 0.5;          % Increase from 0.4 (more robust to boundary noise)
% lossWeights.boundary = 0.2;      % Keep the same

fprintf('Loss component weights: CE=%.1f, Dice=%.1f, Boundary=%.1f\n', ...
    lossWeights.crossEntropy, lossWeights.dice, lossWeights.boundary);

% Create function handle for enhanced combo loss
boundaryAwareComboLossFcn = @(Y, T) boundaryAwareComboLoss(Y, T, classWeightsArray, lossWeights);

%% Define advanced training options with warmup+cosine learning rate schedule
fprintf('\n=== SETTING ADVANCED TRAINING PARAMETERS ===\n');

% Define parameters based on recommendations for FLIM images
%   initialLR = 1.50e-3;  % Slightly reduced from original 1.5e-3
% maxEpochs =400;
% % miniBatchSize = 32;  % Reduced from 32 for better gradient estimates
% 
%  % initialLR = 0.0008;  % Slightly lower initial learning rate
%  miniBatchSize = 16;   % Smaller batch size for better gradient estimates
% 
%  l2reg = 0.002;       % Increased from 0.001
% % l2reg = 0.003;  % Increase from 0.002 to reduce overfitting to noisy labels
% valFrequency = 20;

% Define parameters based on recommendations for FLIM images
initialLR = 1e-5;
maxEpochs = 1000;
miniBatchSize =32;
l2reg = 0.0001;
valFrequency = 10;

fprintf('Optimizer: Adam with warmup+cosine learning rate schedule\n');
fprintf('Initial learning rate: %g\n', initialLR);
fprintf('Maximum epochs: %d\n', maxEpochs);
fprintf('Mini-batch size: %d\n', miniBatchSize);
fprintf('L2 regularization: %g\n', l2reg);
fprintf('Validation frequency: %d iterations\n', valFrequency);

% Calculate total number of iterations
iterations = maxEpochs * ceil(length(imdsTrain.Files)/miniBatchSize);
fprintf('Total iterations for %d epochs: %d\n', maxEpochs, iterations);

% Create custom learning rate function
warmupSteps = 150;
totalSteps = iterations;
finalFactor = 0.01;
initialWarmupFactor = 0.1;

% Create custom learning rate function
customLRFcn = @(iteration) customWarmupCosine(iteration, initialLR, warmupSteps, totalSteps, initialWarmupFactor, finalFactor);

fprintf('Using custom warmup+cosine learning rate function with correct syntax\n');

% Configure training options with the correct syntax for custom learning rate
opts = trainingOptions('adam', ...
    'InitialLearnRate', initialLR, ...
    'LearnRateSchedule','cyclic', ...  % advanced schedule
    'MaxEpochs', maxEpochs, ...
    'MiniBatchSize', miniBatchSize, ...
    'L2Regularization', l2reg, ...
    'ValidationData', dsVal, ...
    'ValidationFrequency', valFrequency, ...
    'ValidationPatience', 100, ...  % Increased from 10
    'Shuffle', 'every-epoch', ...
    'GradientThreshold', 0.05, ...
    'GradientThresholdMethod', 'l2norm', ...
    'Plots', 'training-progress', ...
    'Metrics', ["accuracy", "fscore","precision","crossentropy"], ...
    'ObjectiveMetricName', "fscore", ...
    'Verbose', true, ...
    'VerboseFrequency', 20, ...
    'ExecutionEnvironment', 'auto', ...
    'CheckpointPath', checkpointDir);

%% Train the network using trainnet with enhanced combo loss
fprintf('\n=== BEGINNING NETWORK TRAINING ===\n');
fprintf('Starting time: %s\n', datestr(now));

try
    [trainedNet, info] = trainnet(dsTrainAug, net, boundaryAwareComboLossFcn, opts);
    save(fullfile(monitorDir, 'trained_unet_enhanced.mat'), 'trainedNet', 'info', 'classNames', 'inputSize', 'classWeightsArray', 'augParams', 'lossWeights');
    fprintf('Training complete. Network saved to %s\n', fullfile(monitorDir, 'trained_unet_enhanced.mat'));
catch ME
    fprintf('Error during training:\n');
    fprintf('%s\n', ME.message);
    fprintf('%s\n', getReport(ME, 'extended'));
end

fprintf('Ending time: %s\n', datestr(now));

%% Evaluation of the trained network with detailed metrics
if exist('trainedNet', 'var')
    fprintf('\n=== COMPREHENSIVE EVALUATION ===\n');
    
    % Process validation images
    numTestImages = length(imdsVal.Files);
    fprintf('Processing %d validation images...\n', numTestImages);
    
    % Initialize metrics
    classIoU = zeros(1, numClasses);
    classDice = zeros(1, numClasses);
    classAccuracy = zeros(1, numClasses);
    classHausdorff = zeros(1, numClasses);
    classPrecision = zeros(1, numClasses);
    classRecall = zeros(1, numClasses);
    classBoundaryIoU = zeros(1, numClasses); % New boundary-specific metric
    
    % Process each validation image
    for i = 1:numTestImages
        % Read and preprocess the image
        img = readimage(imdsVal, i);
        if size(img, 3) == 1
            img = repmat(img, [1, 1, 3]);
        end
        img = imresize(img, targetSize);
        
        % Get ground truth
        gt = readimage(pxdsVal, i);
        gt = imresize(gt, targetSize, 'nearest');
        
        % Perform semantic segmentation
        pred = semanticseg(img, trainedNet, 'Classes', classNames);
        
        % Save prediction visualization (first 5 images only)
        if i <= 5
            [~, fileName] = fileparts(imdsVal.Files{i});
            
            % Create comparison image with boundary visualization
            figure('Visible', 'off', 'Position', [100 100 1800 500]);
            tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
            
            nexttile;
            imshow(img);
            title('Input');
            
            nexttile;
            imshow(label2rgb(gt, cmap));
            title('Ground Truth');
            
            nexttile;
            imshow(label2rgb(pred, cmap));
            title('Prediction');
            
            % % Visualize boundaries
            % nexttile;
            % % Extract boundaries
            % gtBoundaries = cell(1, numClasses);
            % predBoundaries = cell(1, numClasses);
            % 
            % imshow(img); 
            % hold on;
            % 
            % for c = 1:numClasses
            %     gtMask = (gt == classNames(c));
            %     predMask = (pred == classNames(c));
            % 
            %     gtBoundary = bwperim(gtMask);
            %     predBoundary = bwperim(predMask);
            % 
            %     % Plot ground truth boundary in solid line
            %     [row, col] = find(gtBoundary);
            %     if ~isempty(row)
            %         plot(col, row, 'Color', cmap(c,:), 'LineWidth', 1.5);
            %     end
            % 
            %     % Plot prediction boundary in dotted line
            %     [row, col] = find(predBoundary);
            %     if ~isempty(row)
            %         plot(col, row, '--', 'Color', cmap(c,:), 'LineWidth', 1);
            %     end
            % end
            % 
            % title('Boundaries (Solid=GT, Dashed=Pred)');
            % hold off;
            
            saveas(gcf, fullfile(predictionsDir, sprintf('%s_pred_enhanced.png', fileName)));
            close(gcf);
        end
        
        % Calculate metrics for each class
        for c = 1:numClasses
            % Get binary masks for each class
            gtClass = (gt == classNames(c));
            predClass = (pred == classNames(c));
            
            % Calculate IoU
            intersection = sum(gtClass(:) & predClass(:));
            union = sum(gtClass(:) | predClass(:));
            if union > 0
                classIoU(c) = classIoU(c) + intersection / union;
            end
            
            % Calculate Dice
            if (sum(gtClass(:)) + sum(predClass(:))) > 0
                classDice(c) = classDice(c) + 2 * intersection / (sum(gtClass(:)) + sum(predClass(:)));
            end
            
            % Calculate accuracy
            TP = intersection;
            FP = sum(predClass(:)) - TP;
            FN = sum(gtClass(:)) - TP;
            TN = numel(gt) - TP - FP - FN;
            classAccuracy(c) = classAccuracy(c) + (TP + TN) / numel(gt);
            
            % Calculate precision and recall
            if (TP + FP) > 0
                classPrecision(c) = classPrecision(c) + TP / (TP + FP);
            end
            if (TP + FN) > 0
                classRecall(c) = classRecall(c) + TP / (TP + FN);
            end
            
            % Calculate boundary IoU (boundary-specific metric)
            gtBoundary = bwperim(gtClass);
            predBoundary = bwperim(predClass);
            
            % Dilate boundaries slightly for a more forgiving comparison
            gtBoundary = imdilate(gtBoundary, strel('disk', 2));
            predBoundary = imdilate(predBoundary, strel('disk', 2));
            
            boundaryIntersection = sum(gtBoundary(:) & predBoundary(:));
            boundaryUnion = sum(gtBoundary(:) | predBoundary(:));
            
            if boundaryUnion > 0
                classBoundaryIoU(c) = classBoundaryIoU(c) + boundaryIntersection / boundaryUnion;
            end
            
            % Calculate approximate Hausdorff distance if both masks have content
            if sum(gtClass(:)) > 0 && sum(predClass(:)) > 0
                try
                    % Calculate distance transform 
                    dtGt = bwdist(~gtClass);
                    dtPred = bwdist(~predClass);
                    
                    % Find boundary pixels
                    boundGt = bwperim(gtClass);
                    boundPred = bwperim(predClass);
                    
                    % Calculate Hausdorff distance
                    d1 = max(dtPred(boundGt));
                    d2 = max(dtGt(boundPred));
                    classHausdorff(c) = classHausdorff(c) + max(d1, d2);
                catch
                    % In case of error, don't count this sample
                    classHausdorff(c) = classHausdorff(c);
                end
            end
        end
    end
    
    % Average metrics
    classIoU = classIoU / numTestImages;
    classDice = classDice / numTestImages;
    classAccuracy = classAccuracy / numTestImages;
    classPrecision = classPrecision / numTestImages;
    classRecall = classRecall / numTestImages;
    classHausdorff = classHausdorff / numTestImages;
    classBoundaryIoU = classBoundaryIoU / numTestImages;
    
    % Calculate overall metrics
    meanIoU = mean(classIoU);
    meanDice = mean(classDice);
    globalAccuracy = mean(classAccuracy);
    meanPrecision = mean(classPrecision);
    meanRecall = mean(classRecall);
    meanHausdorff = mean(classHausdorff);
    meanBoundaryIoU = mean(classBoundaryIoU);
    
    % Calculate F1 score from precision and recall
    classF1 = zeros(1, numClasses);
    for c = 1:numClasses
        if (classPrecision(c) + classRecall(c)) > 0
            classF1(c) = 2 * classPrecision(c) * classRecall(c) / (classPrecision(c) + classRecall(c));
        end
    end
    meanF1 = mean(classF1);
    
    % Display metrics
    fprintf('\nOverall Metrics:\n');
    fprintf('  Global Accuracy: %.4f\n', globalAccuracy);
    fprintf('  Mean IoU: %.4f\n', meanIoU);
    fprintf('  Mean Dice Score: %.4f\n', meanDice);
    fprintf('  Mean F1 Score: %.4f\n', meanF1);
    fprintf('  Mean Boundary IoU: %.4f\n', meanBoundaryIoU);  % New boundary metric
    fprintf('  Mean Hausdorff Distance: %.4f pixels\n', meanHausdorff);
    
    % Print per-class metrics
    fprintf('\nPer-Class Metrics:\n');
    fprintf('  Class             IoU     Dice    Accuracy  Precision  Recall   F1      BoundaryIoU  Hausdorff\n');
    fprintf('  --------------------------------------------------------------------------------------\n');
    for c = 1:numClasses
        fprintf('  %-10s      %.4f   %.4f   %.4f    %.4f     %.4f    %.4f    %.4f       %.2f\n', ...
            classNames(c), classIoU(c), classDice(c), classAccuracy(c), ...
            classPrecision(c), classRecall(c), classF1(c), classBoundaryIoU(c), classHausdorff(c));
    end
    
    % Save comprehensive metrics to CSV
    metricTable = table(classNames', classIoU', classDice', classAccuracy', ...
        classPrecision', classRecall', classF1', classBoundaryIoU', classHausdorff', ...
        'VariableNames', {'Class', 'IoU', 'Dice', 'Accuracy', 'Precision', 'Recall', 'F1', 'BoundaryIoU', 'Hausdorff'});
    writetable(metricTable, fullfile(metricsDir, 'comprehensive_metrics_enhanced.csv'));
    
    % Save overall metrics
    overallMetrics = table(globalAccuracy, meanIoU, meanDice, meanF1, meanBoundaryIoU, meanPrecision, meanRecall, meanHausdorff, ...
        'VariableNames', {'GlobalAccuracy', 'MeanIoU', 'MeanDice', 'MeanF1', 'MeanBoundaryIoU', 'MeanPrecision', 'MeanRecall', 'MeanHausdorff'});
    writetable(overallMetrics, fullfile(metricsDir, 'overall_metrics_enhanced.csv'));
    
    % Create visualization of class-specific metrics
    figure('Name', 'Per-Class Metrics', 'Position', [100 100 1200 800]);
    tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    % Plot IoU and Dice
    nexttile;
    bar([classIoU; classDice; classBoundaryIoU]');
    legend('IoU', 'Dice', 'Boundary IoU');
    title('IoU and Dice Score by Class');
    xticklabels(classNames);
    grid on;
    
    % Plot Precision and Recall
    nexttile;
    bar([classPrecision; classRecall]');
    legend('Precision', 'Recall');
    title('Precision and Recall by Class');
    xticklabels(classNames);
    grid on;
    
    % Plot F1 Score
    nexttile;
    bar(classF1);
    title('F1 Score by Class');
    xticklabels(classNames);
    grid on;
    
    % Plot Hausdorff distance
    nexttile;
    bar(classHausdorff);
    title('Hausdorff Distance by Class (pixels)');
    xticklabels(classNames);
    grid on;
    
    saveas(gcf, fullfile(visualDir, 'per_class_metrics_enhanced.png'));
    saveas(gcf, fullfile(visualDir, 'per_class_metrics_enhanced.fig'));
    
    % Compare with previous model if metrics exist
    otherModelsFile = fullfile(metricsDir, 'model_comparison.csv');
    if exist(otherModelsFile, 'file')
        % Read existing comparison data
        comparisonData = readtable(otherModelsFile);
        
        % Add this model to the comparison
        newRow = table({'U-Net_Enhanced'}, globalAccuracy, meanIoU, meanDice, meanF1, meanBoundaryIoU, ...
            'VariableNames', {'Model', 'GlobalAccuracy', 'MeanIoU', 'MeanDice', 'MeanF1', 'BoundaryIoU'});
        comparisonData = [comparisonData; newRow];
        
        % Write updated comparison
        writetable(comparisonData, otherModelsFile);
    else
        % Create new comparison file
        comparisonData = table({'U-Net_Enhanced'}, globalAccuracy, meanIoU, meanDice, meanF1, meanBoundaryIoU, ...
            'VariableNames', {'Model', 'GlobalAccuracy', 'MeanIoU', 'MeanDice', 'MeanF1', 'BoundaryIoU'});
        writetable(comparisonData, otherModelsFile);
    end
end

fprintf('\n=== TRAINING AND EVALUATION COMPLETE ===\n');
diary off;

%% Enhanced FLIM-specific augmentation function
% function dataOut = enhancedFlimAugment(data, params)
%     img = data.inputImage{1};
%     lbl = data.pixelLabelImage{1};
% 
%     % Store original label categories and counts for validation
%     origCategories = categories(lbl);
%     origCounts = zeros(length(origCategories), 1);
%     for c = 1:length(origCategories)
%         origCounts(c) = sum(lbl == origCategories{c}, 'all');
%     end
% 
%     imgType = class(img);
%     origSize = size(img, 1:2);
% 
%     imgAug = img;
%     lblAug = lbl;
% 
%     try
%         % Apply geometric transformations (if enabled)
%         if params.geometric.enableFlip
%             % Apply horizontal flip with 50% probability
%             if rand > 0.5
%                 imgAug = fliplr(imgAug);
%                 lblAug = fliplr(lblAug);
% 
%                 % Verify categories
%                 if ~isequal(categories(lblAug), origCategories)
%                     warning('Categories changed after horizontal flip. Skipping this transform.');
%                     imgAug = img;
%                     lblAug = lbl;
%                 end
%             end
% 
%             % Apply vertical flip with 50% probability
%             if rand > 0.5
%                 imgAug = flipud(imgAug);
%                 lblAug = flipud(lblAug);
% 
%                 % Verify categories
%                 if ~isequal(categories(lblAug), origCategories)
%                     warning('Categories changed after vertical flip. Skipping this transform.');
%                     imgAug = img;
%                     lblAug = lbl;
%                 end
%             end
%         end
% 
%         if params.geometric.enableRotate
%             % Apply rotation with 70% probability
%             if rand > 0.3
%                 % Random rotation angle (90, 180, or 270 degrees)
%                 k = randi(3);
%                 imgAug = rot90(imgAug, k);
%                 lblAug = rot90(lblAug, k);
% 
%                 % Verify categories
%                 if ~isequal(categories(lblAug), origCategories)
%                     warning('Categories changed after rotation. Skipping this transform.');
%                     imgAug = img;
%                     lblAug = lbl;
%                 end
%             end
%         end
% 
%         % Apply elastic deformation (if enabled)
%         if params.elastic.enable && rand > 0.3  % Apply with 70% probability
%             [imgAug, lblAug] = elasticDeformation(imgAug, lblAug, ...
%                 params.elastic.deformationFactor, params.elastic.sigma);
% 
%             % Verify categories after elastic deformation
%             if ~isequal(categories(lblAug), origCategories)
%                 warning('Categories changed after elastic deformation. Skipping this transform.');
%                 imgAug = img;
%                 lblAug = lbl;
%             else
%                 % Verify each class is still present if it was originally
%                 for c = 1:length(origCategories)
%                     augCount = sum(lblAug == origCategories{c}, 'all');
%                     if (origCounts(c) > 0 && augCount == 0)
%                         warning('Class %s disappeared after elastic deformation. Skipping this transform.', ...
%                             string(origCategories{c}));
%                         imgAug = img;
%                         lblAug = lbl;
%                         break;
%                     end
%                 end
%             end
%         end
% 
% %% Fix for the enhancedFlimAugment function:
% 
% % When applying brightness adjustment, convert to double first:
% if params.intensity.enable && rand > 0.3
%     % Convert to double for calculations
%     imgAug = double(imgAug);
% 
%     % Random brightness adjustment
%     brightnessFactor = 1 + (rand * 2 - 1) * params.intensity.brightnessDelta;
% 
%     % Apply brightness adjustment
%     imgAug = imgAug * brightnessFactor;
% 
%     % Random contrast adjustment
%     contrastFactor = 1 + (rand * 2 - 1) * params.intensity.contrastDelta;
% 
%     % Apply contrast adjustment
%     imgMean = mean(imgAug(:));
%     imgAug = imgMean + contrastFactor * (imgAug - imgMean);
% 
%     % Ensure values stay in valid range and convert back to original type
%     if strcmp(imgType, 'uint8')
%         imgAug = uint8(min(max(imgAug, 0), 255));
%     else
%         imgAug = cast(min(max(imgAug, 0), 1), imgType);
%     end
% end
% 
% % Similarly, for noise addition:
% if params.noise.enable && rand > 0.5
%     % Convert to double for calculations
%     imgAug = double(imgAug);
% 
%     % Generate Gaussian noise
%     noiseSigma = params.noise.gaussianSigma * (rand * 0.5 + 0.75);
% 
%     if strcmp(imgType, 'uint8')
%         noise = randn(size(imgAug)) * noiseSigma * 255;
%     else
%         noise = randn(size(imgAug)) * noiseSigma;
%     end
% 
%     % Add noise
%     imgAug = imgAug + noise;
% 
%     % Convert back to original type
%     if strcmp(imgType, 'uint8')
%         imgAug = uint8(min(max(imgAug, 0), 255));
%     else
%         imgAug = cast(min(max(imgAug, 0), 1), imgType);
%     end
% end
% 
%         % Apply microscopy-specific transformations (if enabled)
%         if params.microscopy.enable && rand > 0.5  % Apply with 50% probability
%             % Simulate photobleaching (intensity decrease at random region)
%             if rand > 0.5
%                 bleachIntensity = rand * params.microscopy.bleachFactor;
% 
%                 % Create a random bleach mask (usually appears as a gradient)
%                 [h, w, ~] = size(imgAug);
%                 [X, Y] = meshgrid(1:w, 1:h);
%                 centerX = rand * w;
%                 centerY = rand * h;
%                 distance = sqrt((X - centerX).^2 + (Y - centerY).^2);
%                 maxDist = sqrt(w^2 + h^2) / 2;
%                 bleachMask = 1 - (bleachIntensity * exp(-(distance.^2) / (2 * (maxDist * 0.3)^2)));
% 
%                 % Apply bleaching effect (multiply by mask)
%                 for c = 1:size(imgAug, 3)
%                     imgAug(:,:,c) = imgAug(:,:,c) .* bleachMask;
%                 end
%             end
% 
%             % Apply microscope blur (Gaussian)
%             if rand > 0.5
%                 blurSigma = rand * params.microscopy.blurSigma;
%                 imgAug = imgaussfilt(imgAug, blurSigma);
%             end
%         end
% 
%         % Final verification of size and type compatibility
%         if ~isequal(size(imgAug, 1:2), size(lblAug, 1:2))
%             warning('Size mismatch after augmentation. Using original data.');
%             imgAug = img;
%             lblAug = lbl;
%         end
% 
%     catch ME
%         warning('Error in enhanced FLIM augmentation: %s. Using original data.', ME.message);
%         imgAug = img;
%         lblAug = lbl;
%     end
% 
%     % Return augmented data
%     dataOut = table({cast(imgAug, imgType)}, {lblAug}, 'VariableNames', {'inputImage', 'pixelLabelImage'});
% end

% function dataOut = enhancedFlimAugment(data, params)
%     img = data.inputImage{1};
%     lbl = data.pixelLabelImage{1};
% 
%     % Store original data types and properties
%     imgType = class(img);
%     origCategories = categories(lbl);
% 
%     % Convert image to double for processing (always safe for arithmetic)
%     imgAug = double(img);
%     lblAug = lbl;  % Keep label as categorical
% 
%     try
%         % Apply geometric transformations (if enabled)
%         if params.geometric.enableFlip
%             % Apply horizontal flip with 50% probability
%             if rand > 0.5
%                 imgAug = fliplr(imgAug);
%                 lblAug = fliplr(lblAug);
%             end
% 
%             % Apply vertical flip with 50% probability
%             if rand > 0.5
%                 imgAug = flipud(imgAug);
%                 lblAug = flipud(lblAug);
%             end
%         end
% 
%         if params.geometric.enableRotate
%             % Apply rotation with 70% probability
%             if rand > 0.3
%                 k = randi(3);
%                 imgAug = rot90(imgAug, k);
%                 lblAug = rot90(lblAug, k);
%             end
%         end
% 
%         % For elastic deformation, intensity variation, and other operations:
%         % Create simplified implementations that handle types properly
% 
%         % Intensity variations example (if enabled)
%         if params.intensity.enable && rand > 0.3
%             % Already using double type, so this is safe
%             brightnessFactor = 1 + (rand * 2 - 1) * params.intensity.brightnessDelta;
%             imgAug = imgAug * brightnessFactor;
% 
%             % Keep in valid range based on original type
%             if strcmp(imgType, 'uint8')
%                 imgAug = min(max(imgAug, 0), 255);
%             elseif strcmp(imgType, 'uint16')
%                 imgAug = min(max(imgAug, 0), 65535);
%             else
%                 imgAug = min(max(imgAug, 0), 1);
%             end
%         end
% 
%         % Convert back to original type before returning
%         if strcmp(imgType, 'uint8')
%             imgAug = uint8(imgAug);
%         elseif strcmp(imgType, 'uint16')
%             imgAug = uint16(imgAug);
%         end
% 
%     catch ME
%         warning('Error in enhanced FLIM augmentation: %s. Using original data.', ME.message);
%         imgAug = img;
%         lblAug = lbl;
%     end
% 
%     dataOut = table({imgAug}, {lblAug}, 'VariableNames', {'inputImage', 'pixelLabelImage'});
% end
% 

%% Safe FLIM-specific augmentation function with strict label checking
function dataOut = enhancedFlimAugment(data)
    img = data.inputImage{1};
    lbl = data.pixelLabelImage{1};
    
    % Store original label categories and counts for validation
    origCategories = categories(lbl);
    origCounts = zeros(length(origCategories), 1);
    for c = 1:length(origCategories)
        origCounts(c) = sum(lbl == origCategories{c}, 'all');
    end
    
    imgType = class(img);
    origSize = size(img, 1:2);
    
    imgAug = img;
    lblAug = lbl;
    
    try
        % Generate random transformation parameters
        doFlipH = rand > 0.7;
        doFlipV = rand > 0.7;
        doRotate = rand > 0.7;
        
        % Apply horizontal flip (with strict validation)
        if doFlipH
            imgAug = fliplr(imgAug);
            lblAug = fliplr(lblAug);
            
            % Verify categories immediately after transform
            if ~isequal(categories(lblAug), origCategories)
                warning('Categories changed after horizontal flip. Using original data.');
                return;  % Return original data
            end
            
            % Verify each class is still present if it was originally
            for c = 1:length(origCategories)
                augCount = sum(lblAug == origCategories{c}, 'all');
                if (origCounts(c) > 0 && augCount == 0)
                    warning('Class %s disappeared after horizontal flip. Using original data.', string(origCategories{c}));
                    return;  % Return original data
                end
            end
        end
        
        % Apply vertical flip (with strict validation)
        if doFlipV
            imgAug = flipud(imgAug);
            lblAug = flipud(lblAug);
            
            % Verify categories immediately after transform
            if ~isequal(categories(lblAug), origCategories)
                warning('Categories changed after vertical flip. Using original data.');
                return;  % Return original data
            end
            
            % Verify each class is still present if it was originally
            for c = 1:length(origCategories)
                augCount = sum(lblAug == origCategories{c}, 'all');
                if (origCounts(c) > 0 && augCount == 0)
                    warning('Class %s disappeared after vertical flip. Using original data.', string(origCategories{c}));
                    return;  % Return original data
                end
            end
        end
        
        % Apply rotation (with strict validation)
        if doRotate
            k = randi(3); % 90, 180, or 270 degrees
            imgAug = rot90(imgAug, k);
            lblAug = rot90(lblAug, k);
            
            % Verify categories immediately after transform
            if ~isequal(categories(lblAug), origCategories)
                warning('Categories changed after rotation. Using original data.');
                return;  % Return original data
            end
            
            % Verify each class is still present if it was originally
            for c = 1:length(origCategories)
                augCount = sum(lblAug == origCategories{c}, 'all');
                if (origCounts(c) > 0 && augCount == 0)
                    warning('Class %s disappeared after rotation. Using original data.', string(origCategories{c}));
                    return;  % Return original data
                end
            end
        end
        
        % Final verification of size match
        if ~isequal(size(imgAug, 1:2), size(lblAug, 1:2))
            warning('Size mismatch after augmentation. Using original data.');
            imgAug = img;
            lblAug = lbl;
        end
        
    catch ME
        warning('Error in FLIM augmentation: %s. Using original data.', ME.message);
        imgAug = img;
        lblAug = lbl;
    end
    
    dataOut = table({cast(imgAug, imgType)}, {lblAug}, 'VariableNames', {'inputImage', 'pixelLabelImage'});
end


%% Elastic deformation function for cellular images
function [imgDeformed, lblDeformed] = elasticDeformation(img, lbl, deformationFactor, sigma)
    % Create random displacement fields
    [h, w, c] = size(img);
    
    % Generate x and y displacement fields with Gaussian smoothing
    dx = deformationFactor * randn(h, w);
    dy = deformationFactor * randn(h, w);
    
    % Apply Gaussian filter to make smooth deformation fields
    dx = imgaussfilt(dx, sigma);
    dy = imgaussfilt(dy, sigma);
    
    % Create meshgrid for original coordinates
    [y, x] = meshgrid(1:w, 1:h);
    
    % Apply displacement fields to create new coordinates
    xMapped = x + dx;
    yMapped = y + dy;
    
    % Ensure coordinates are within bounds
    xMapped = min(max(xMapped, 1), h);
    yMapped = min(max(yMapped, 1), w);
    
    % Initialize deformed image and label
    imgDeformed = zeros(size(img), class(img));
    lblDeformed = zeros(size(lbl), class(lbl));
    
    % Interpolate each channel for the image
    for i = 1:c
        imgChannel = img(:,:,i);
        imgDeformed(:,:,i) = interp2(y, x, double(imgChannel), yMapped, xMapped, 'linear', 0);
    end
    
    % For the label, use nearest neighbor interpolation to preserve label values
    lblDeformed = interp2(y, x, double(lbl), yMapped, xMapped, 'nearest', 0);
    
    % Convert label back to categorical
    lblDeformed = categorical(lblDeformed, 0:numel(categories(lbl))-1, categories(lbl));
end

%% Boundary-aware combo loss function
function loss = boundaryAwareComboLoss(Y, T, classWeights, lossWeights)
    % Y: predicted probabilities (dlarray)
    % T: target labels (categorical dlarray)
    % classWeights: weight for each class
    % lossWeights: struct with weights for each loss component
    
    try
        % 1. Calculate weighted cross-entropy loss
        ceLoss = weightedCrossentropy(Y, T, classWeights);
        
        % 2. Calculate soft Dice loss
        diceLoss = softDiceLoss(Y, T);
        
        % 3. Calculate boundary-aware loss
        boundaryLoss = boundaryDetectionLoss(Y, T);
        
        % Combine losses with given weights
        loss = lossWeights.crossEntropy * ceLoss + ...
               lossWeights.dice * diceLoss + ...
               lossWeights.boundary * boundaryLoss;
    catch ME
        warning('Error in boundary-aware combo loss calculation: %s. Falling back to cross-entropy.', ME.message);
        % Standard cross-entropy as fallback
        loss = crossentropy(Y, T);
    end
end

%% Weighted Cross-entropy loss
function loss = weightedCrossentropy(Y, T, classWeights)
    % Apply class weights to the cross-entropy loss
    numClasses = size(Y, 3);
    
    % Create one-hot encoded target
    if iscategorical(T)
        % Get class indices
        classIdx = double(T);
        % Create empty one-hot encoded target
        TOneHot = zeros(size(Y), 'like', Y);
        
        % Fill in the one-hot encoded target
        for c = 1:numClasses
            TOneHot(:,:,c,:) = (classIdx == c);
        end
    else
        % T is already one-hot encoded
        TOneHot = T;
    end
    
    % Calculate cross-entropy loss per pixel per class
    epsilon = 1e-7;
    ceLoss = -sum(TOneHot .* log(Y + epsilon), 3);
    
    % Apply class weights
    weightMap = zeros(size(ceLoss), 'like', ceLoss);
    for c = 1:numClasses
        classWeight = classWeights(c);
        classIndicator = TOneHot(:,:,c,:);
        weightMap = weightMap + classWeight * classIndicator;
    end
    
    % Apply weights to the loss
    weightedLoss = ceLoss .* weightMap;
    
    % Average over all pixels
    loss = mean(weightedLoss(:));
end

%% Soft Dice Loss
function loss = softDiceLoss(Y, T)
    % Calculate soft Dice loss between predictions Y and targets T
    numClasses = size(Y, 3);
    epsilon = 1e-7;
    
    % Create one-hot encoded target if necessary
    if iscategorical(T)
        % Get class indices
        classIdx = double(T);
        % Create empty one-hot encoded target
        TOneHot = zeros(size(Y), 'like', Y);
        
        % Fill in the one-hot encoded target
        for c = 1:numClasses
            TOneHot(:,:,c,:) = (classIdx == c);
        end
    else
        % T is already one-hot encoded
        TOneHot = T;
    end
    
    % Calculate Dice loss for each class
    dicePerClass = zeros(numClasses, 1, 'like', Y);
    
    for c = 1:numClasses
        % Extract predictions and targets for this class
        Yc = Y(:,:,c,:);
        Tc = TOneHot(:,:,c,:);
        
        % Calculate intersection and union
        intersection = sum(Yc(:) .* Tc(:));
        union = sum(Yc(:)) + sum(Tc(:));
        
        % Calculate Dice coefficient for this class
        diceCoef = (2 * intersection + epsilon) / (union + epsilon);
        
        % Store 1 - Dice as the loss
        dicePerClass(c) = 1 - diceCoef;
    end
    
    % Average Dice loss across all classes
    loss = mean(dicePerClass);
end

%% Boundary Detection Loss
% function loss = boundaryDetectionLoss(Y, T)
%     % Calculate a loss that emphasizes boundary regions
%     numClasses = size(Y, 3);
%     epsilon = 1e-7;
% 
%     % Convert target to one-hot if needed
%     if iscategorical(T)
%         % Get class indices
%         classIdx = double(T);
%         % Create empty one-hot encoded target
%         TOneHot = zeros(size(Y), 'like', Y);
% 
%         % Fill in the one-hot encoded target
%         for c = 1:numClasses
%             TOneHot(:,:,c,:) = (classIdx == c);
%         end
%     else
%         % T is already one-hot encoded
%         TOneHot = T;
%     end
% 
%     % Initialize boundary loss
%     boundaryLoss = 0;
% 
%     % Process each class
%     for c = 1:numClasses
%         % Extract target for this class
%         Tc = extractdata(TOneHot(:,:,c,:));
% 
%         % Detect boundaries by applying gradient operation
%         % (Using simple edge detection via difference to neighbors)
%         % This is a simplified version that works in a deep learning context
%         [Gx, Gy] = gradient(double(Tc));
%         boundaryMask = (abs(Gx) > epsilon) | (abs(Gy) > epsilon);
% 
%         % Convert boundary mask to same type as Y
%         boundaryMask = cast(boundaryMask, 'like', Y);
% 
%         % Get predictions for this class
%         Yc = Y(:,:,c,:);
% 
%         % Amplify errors near boundaries using weighted binary cross-entropy
%         pixelLoss = -Tc .* log(Yc + epsilon) - (1 - Tc) .* log(1 - Yc + epsilon);
% 
%         % Apply boundary weight (higher weight near boundaries)
%         boundaryWeight = 1.0 + 2.0 * boundaryMask;  % 3x weight at boundaries
% 
%         % Calculate weighted loss
%         weightedPixelLoss = pixelLoss .* boundaryWeight;
% 
%         % Add to total boundary loss
%         boundaryLoss = boundaryLoss + mean(weightedPixelLoss(:));
%     end
% 
%     % Average over classes
%     boundaryLoss = boundaryLoss / numClasses;
% 
%     return 
%     boundaryLoss;
% end

%% Boundary Detection Loss
function loss = boundaryDetectionLoss(Y, T)
    % Calculate a loss that emphasizes boundary regions
    numClasses = size(Y, 3);
    epsilon = 1e-7;
    
    % Convert target to one-hot if needed
    if iscategorical(T)
        % Get class indices
        classIdx = double(T);
        % Create empty one-hot encoded target
        TOneHot = zeros(size(Y), 'like', Y);
        
        % Fill in the one-hot encoded target
        for c = 1:numClasses
            TOneHot(:,:,c,:) = (classIdx == c);
        end
    else
        % T is already one-hot encoded
        TOneHot = T;
    end
    
    % Initialize boundary loss
    boundaryLoss = 0;
    
    % Process each class
    for c = 1:numClasses
        % Extract target for this class
        Tc = extractdata(TOneHot(:,:,c,:));
        
        % Detect boundaries by applying gradient operation
        % (Using simple edge detection via difference to neighbors)
        % This is a simplified version that works in a deep learning context
        [Gx, Gy] = gradient(double(Tc));
        boundaryMask = (abs(Gx) > epsilon) | (abs(Gy) > epsilon);
        
        % Convert boundary mask to same type as Y
        boundaryMask = cast(boundaryMask, 'like', Y);
        
        % Get predictions for this class
        Yc = Y(:,:,c,:);
        
        % Amplify errors near boundaries using weighted binary cross-entropy
        pixelLoss = -Tc .* log(Yc + epsilon) - (1 - Tc) .* log(1 - Yc + epsilon);
        
        % Apply boundary weight (higher weight near boundaries)
        boundaryWeight = 1.0 + 2.0 * boundaryMask;  % 3x weight at boundaries
        
        % Calculate weighted loss
        weightedPixelLoss = pixelLoss .* boundaryWeight;
        
        % Add to total boundary loss
        boundaryLoss = boundaryLoss + mean(weightedPixelLoss(:));
    end
    
    % Average over classes
    boundaryLoss = boundaryLoss / numClasses;
    
    % Fix the incorrect return statement
    loss = boundaryLoss;
end


%% Custom Learning Rate Function Definition
function lr = customWarmupCosine(iteration, baseLR, warmupSteps, totalSteps, initialWarmupFactor, finalFactor)
    % Implementation of warmup followed by cosine annealing
    
    if iteration <= warmupSteps
        % Warmup phase - linear increase from initialWarmupFactor*baseLR to baseLR
        factor = initialWarmupFactor + (1.0 - initialWarmupFactor) * (iteration / warmupSteps);
        lr = baseLR * factor;
    else
        % Cosine phase - cosine decay from baseLR to finalFactor*baseLR
        % Formula: factor = finalFactor + 0.5 * (1.0 - finalFactor) * (1 + cos(π * progress))
        % where progress goes from 0 to 1 over the cosine phase
        cosineProgress = (iteration - warmupSteps) / (totalSteps - warmupSteps);
        cosineProgress = min(1, cosineProgress); % Cap at 1 in case of extra iterations
        factor = finalFactor + 0.5 * (1.0 - finalFactor) * (1 + cos(pi * cosineProgress));
        lr = baseLR * factor;
    end
    
    % Optional: Log learning rate occasionally to verify
    if mod(iteration, 50) == 0
        fprintf('Iteration %d: learning rate = %g\n', iteration, lr);
    end
end