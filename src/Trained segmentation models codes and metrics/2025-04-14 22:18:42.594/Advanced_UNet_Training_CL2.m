%% Advanced U-Net Training for NADH FLIM Image Segmentation - FIXED VERSION
% This script implements state-of-the-art techniques for training segmentation models
% on NADH FLIM images, with specific optimizations for fine cellular structure detection.
% Fixes applied to address:
% 1. Incorrect learning rate parameters
% 2. Label category issues during augmentation

%% Clean up
clc; clear; close all;

%% Create monitoring directories
monitorDir = 'flim_unet_monitoring';
if ~exist(monitorDir, 'dir')
    mkdir(monitorDir);
end

% Create subdirectories for different types of outputs
metricsDir = fullfile(monitorDir, 'metrics');
visualDir = fullfile(monitorDir, 'visualizations');
checkpointDir = fullfile(monitorDir, 'checkpoints');
predictionsDir = fullfile(monitorDir, 'predictions');

% Create directories if they don't exist
dirs = {metricsDir, visualDir, checkpointDir, predictionsDir};
for i = 1:length(dirs)
    if ~exist(dirs{i}, 'dir')
        mkdir(dirs{i});
    end
end

% Initialize log file
logFile = fullfile(monitorDir, 'training_log.txt');
diary(logFile);
fprintf('Starting Advanced U-Net training for NADH FLIM images (FIXED VERSION)...\n');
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

%% Analyze and display class distribution
fprintf('\n=== CLASS DISTRIBUTION ANALYSIS ===\n');
tbl = countEachLabel(pxds);
disp(tbl);

% Calculate proper class weights based on pixel count
totalPixels = sum(tbl.PixelCount);
classFrequency = tbl.PixelCount / totalPixels;
medianFreq = median(classFrequency);
classWeights = medianFreq ./ classFrequency;
classWeightsArray = classWeights;

% Save class distribution information
classDistFile = fullfile(metricsDir, 'class_distribution.csv');
writetable(tbl, classDistFile);

fprintf('Class frequencies and weights:\n');
for i = 1:length(classNames)
    fprintf('  %s: %.4f of pixels, weight = %.4f\n', ...
        classNames(i), classFrequency(i), classWeights(i));
end

% Save class weights for later use in the custom loss function
save(fullfile(monitorDir, 'class_weights.mat'), 'classWeights', 'classNames');

% Plot class distribution
figure('Name', 'Class Distribution', 'Position', [100 100 800 600]);
bar(tbl.PixelCount);
xticklabels(classNames);
title('Pixel Count per Class');
ylabel('Number of Pixels');
grid on;
saveas(gcf, fullfile(visualDir, 'class_distribution.png'));
saveas(gcf, fullfile(visualDir, 'class_distribution.fig'));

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
trainListFile = fullfile(metricsDir, 'training_images.txt');
valListFile = fullfile(metricsDir, 'validation_images.txt');
writecell(imdsTrain.Files, trainListFile);
writecell(imdsVal.Files, valListFile);

%% Create pixel label image datastores with resizing
targetSize = [512 512];
fprintf('Target image size: [%d %d]\n', targetSize(1), targetSize(2));

dsTrain = pixelLabelImageDatastore(imdsTrain, pxdsTrain, ...
    'OutputSizeMode', 'resize', ...
    'OutputSize', targetSize, ...
    'ColorPreprocessing', 'gray2rgb');
dsVal = pixelLabelImageDatastore(imdsVal, pxdsVal, ...
    'OutputSizeMode', 'resize', ...
    'OutputSize', targetSize, ...
    'ColorPreprocessing', 'gray2rgb');

%% Enhanced data augmentation with strict label verification
fprintf('\n=== CONFIGURING SAFE FLIM-SPECIFIC AUGMENTATION ===\n');
fprintf('Using rotation, reflection with strict label checking\n');

dsTrainAug = transform(dsTrain, @safeFlimAugmentImageAndLabel);

% Visualize a sample from each set
figure('Name', 'Dataset Samples', 'Position', [100 100 1200 600]);
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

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
fprintf('\n=== LABEL VERIFICATION ===\n');

% Create a color map for visualization
colorMap = zeros(length(classNames), 3);
colorMap(1,:) = [0, 0, 1];      % Background - blue
colorMap(2,:) = [1, 1, 0];      % Cytoplasm - yellow
colorMap(3,:) = [0, 1, 1];      % Nucleus - cyan

% Display the color mapping
fprintf('Label color mapping for visualization:\n');
for i = 1:length(classNames)
    fprintf('  %d - %s: [%.1f, %.1f, %.1f]\n', i-1, classNames(i), ...
        colorMap(i,1), colorMap(i,2), colorMap(i,3));
end

% Visualize original and augmented labels with consistent coloring
figure('Name', 'Label Verification', 'Position', [100 100 1200 400]);
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Display original label with consistent coloring
nexttile;
rgb = label2rgb(uint8(trainLbl), colorMap, 'k');
imshow(rgb);
title('Original Label (Custom Colors)');

% Display raw augmented label
nexttile;
augLbl = augSample.pixelLabelImage{1};
imshow(label2rgb(augLbl));
title('Augmented Label (Default Colors)');

% Display augmented label with consistent coloring
nexttile;
rgbAug = label2rgb(uint8(augLbl), colorMap, 'k');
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
backboneOption = "resnet18";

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

%% Create combo loss function (Cross-entropy + Dice)
fprintf('\n=== CONFIGURING CUSTOM COMBO LOSS ===\n');
fprintf('Using combination of weighted cross-entropy and Dice loss\n');
% Create function handle for combo loss
comboLossFcn = @(Y, T) comboLoss(Y, T, classWeightsArray, 0.6);

%% Define advanced training options with CORRECTED warmup+cosine learning rate schedule
fprintf('\n=== SETTING ADVANCED TRAINING PARAMETERS ===\n');

% Define parameters based on recommendations for FLIM images
initialLR = 1.5e-3;
maxEpochs =150;
miniBatchSize =32;
l2reg = 0.001;  % Increased as recommended for small datasets
valFrequency = 30;

fprintf('Optimizer: Adam with warmup+cosine learning rate schedule\n');
fprintf('Initial learning rate: %g\n', initialLR);
fprintf('Maximum epochs: %d\n', maxEpochs);
fprintf('Mini-batch size: %d\n', miniBatchSize);
fprintf('L2 regularization: %g\n', l2reg);
fprintf('Validation frequency: %d iterations\n', valFrequency);

% Calculate total number of iterations
iterations = maxEpochs * ceil(length(imdsTrain.Files)/miniBatchSize);
fprintf('Total iterations for %d epochs: %d\n', maxEpochs, iterations);

% Create warmup learning rate schedule with correct parameters
warmupSteps =100;  % Warm up for 50 iterations
warmupSchedule = warmupLearnRate('InitialFactor', 0.1, ...
                               'FinalFactor', 0.04, ...
                               'NumSteps', warmupSteps);
fprintf('Creating warmup schedule with %d steps, InitialFactor=0.1, FinalFactor=1.0\n', warmupSteps);

% % Create cosine annealing schedule with correct parameters
% cosineSteps = iterations - warmupSteps;
% cosineSchedule = cosineLearnRate('InitialFactor', 1.0, ...
%                              'FinalFactor', 0.01, ...
%                              'Period', cosineSteps);
% fprintf('Creating cosine schedule with Period=%d, InitialFactor=1.0, FinalFactor=0.01\n', cosineSteps);
% 
% % Combine schedules
% combinedSchedule = [warmupSchedule, cosineSchedule];
% 
% % Configure training options with advanced parameters
% opts = trainingOptions('adam', ...
%     'InitialLearnRate', initialLR, ...
%     'LearnRateSchedule', combinedSchedule, ...
%     'MaxEpochs', maxEpochs, ...
%     'MiniBatchSize', miniBatchSize, ...
%     'L2Regularization', l2reg, ...
%     'ValidationData', dsVal, ...
%     'ValidationFrequency', valFrequency, ...
%     'ValidationPatience', 10, ...
%     'Shuffle', 'every-epoch', ...
%     'GradientThreshold', 0.05, ...
%     'GradientThresholdMethod', 'l2norm', ...
%     'Plots', 'training-progress', ...
%     'Metrics', ["accuracy", "dice"], ...
%     'ObjectiveMetricName', "dice", ...
%     'Verbose', true, ...
%     'VerboseFrequency', 20, ...
%     'ExecutionEnvironment', 'auto', ...
%     'Acceleration', 'auto', ...  % Enable mixed-precision training
%     'CheckpointPath', checkpointDir);

%% Fixed Learning Rate Schedule Syntax
% In MATLAB 2024b, the correct way to specify a custom learning rate is to use
% 'piecewise' schedule with a custom function

% Define parameters for our custom schedule
warmupSteps =70;
totalSteps = maxEpochs * ceil(length(imdsTrain.Files)/miniBatchSize);
finalFactor = 0.01;
initialWarmupFactor = 0.1;

% Create custom learning rate function
customLRFcn = @(iteration) customWarmupCosine(iteration, initialLR, warmupSteps, totalSteps, initialWarmupFactor, finalFactor);

fprintf('Using custom warmup+cosine learning rate function with correct syntax\n');

% Configure training options with the correct syntax for custom learning rate
opts = trainingOptions('adam', ...
    'InitialLearnRate', initialLR, ...
    'LearnRateSchedule', ["warmup", "cosine"], ...  % advanced schedule
    'MaxEpochs', maxEpochs, ...
    'MiniBatchSize', miniBatchSize, ...
    'L2Regularization', l2reg, ...
    'ValidationData', dsVal, ...
    'ValidationFrequency', valFrequency, ...
    'ValidationPatience', 10, ...
    'Shuffle', 'every-epoch', ...
    'GradientThreshold', 0.05, ...
    'GradientThresholdMethod', 'l2norm', ...
    'Plots', 'training-progress', ...
    'Metrics', ["accuracy", "fscore"], ...
    'ObjectiveMetricName', "fscore", ...
    'Verbose', true, ...
    'VerboseFrequency', 20, ...
    'ExecutionEnvironment', 'auto', ...
    'Acceleration', 'auto', ...
    'CheckpointPath', checkpointDir);




%% Train the network using trainnet with combo loss
fprintf('\n=== BEGINNING NETWORK TRAINING ===\n');
fprintf('Starting time: %s\n', datestr(now));

try
    [trainedNet, info] = trainnet(dsTrainAug, net, comboLossFcn, opts);
    save(fullfile(monitorDir, 'trained_unet_combo.mat'), 'trainedNet', 'info', 'classNames', 'inputSize', 'classWeights');
    fprintf('Training complete. Network saved to %s\n', fullfile(monitorDir, 'trained_unet_combo.mat'));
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
        
        % Save prediction visualization if desired (first 5 images only)
        if i <= 5
            [~, fileName] = fileparts(imdsVal.Files{i});
            
            % Create comparison image
            figure('Visible', 'off', 'Position', [100 100 1200 400]);
            tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
            
            nexttile;
            imshow(img);
            title('Input');
            
            nexttile;
            imshow(label2rgb(gt));
            title('Ground Truth');
            
            nexttile;
            imshow(label2rgb(pred));
            title('Prediction');
            
            saveas(gcf, fullfile(predictionsDir, sprintf('%s_pred.png', fileName)));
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
    
    % Calculate overall metrics
    meanIoU = mean(classIoU);
    meanDice = mean(classDice);
    globalAccuracy = mean(classAccuracy);
    meanPrecision = mean(classPrecision);
    meanRecall = mean(classRecall);
    meanHausdorff = mean(classHausdorff);
    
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
    fprintf('  Mean Hausdorff Distance: %.4f pixels\n', meanHausdorff);
    
    % Print per-class metrics
    fprintf('\nPer-Class Metrics:\n');
    fprintf('  Class             IoU     Dice    Accuracy  Precision  Recall   F1      Hausdorff\n');
    fprintf('  ----------------------------------------------------------------------------\n');
    for c = 1:numClasses
        fprintf('  %-10s      %.4f   %.4f   %.4f    %.4f     %.4f    %.4f    %.2f\n', ...
            classNames(c), classIoU(c), classDice(c), classAccuracy(c), ...
            classPrecision(c), classRecall(c), classF1(c), classHausdorff(c));
    end
    
    % Save comprehensive metrics to CSV
    metricTable = table(classNames', classIoU', classDice', classAccuracy', ...
        classPrecision', classRecall', classF1', classHausdorff', ...
        'VariableNames', {'Class', 'IoU', 'Dice', 'Accuracy', 'Precision', 'Recall', 'F1', 'Hausdorff'});
    writetable(metricTable, fullfile(metricsDir, 'comprehensive_metrics.csv'));
    
    % Save overall metrics
    overallMetrics = table(globalAccuracy, meanIoU, meanDice, meanF1, meanPrecision, meanRecall, meanHausdorff, ...
        'VariableNames', {'GlobalAccuracy', 'MeanIoU', 'MeanDice', 'MeanF1', 'MeanPrecision', 'MeanRecall', 'MeanHausdorff'});
    writetable(overallMetrics, fullfile(metricsDir, 'overall_metrics.csv'));
    
    % Create visualization of class-specific metrics
    figure('Name', 'Per-Class Metrics', 'Position', [100 100 1200 800]);
    tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
    
    % Plot IoU and Dice
    nexttile;
    bar([classIoU; classDice]');
    legend('IoU', 'Dice');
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
    
    saveas(gcf, fullfile(visualDir, 'per_class_metrics.png'));
    saveas(gcf, fullfile(visualDir, 'per_class_metrics.fig'));
    
    % Compare with other models if metrics exist
    otherModelsFile = fullfile(metricsDir, 'model_comparison.csv');
    if exist(otherModelsFile, 'file')
        % Read existing comparison data
        comparisonData = readtable(otherModelsFile);
        
        % Add this model to the comparison
        newRow = table({'U-Net_ComboLoss'}, globalAccuracy, meanIoU, meanDice, meanF1, ...
            'VariableNames', {'Model', 'GlobalAccuracy', 'MeanIoU', 'MeanDice', 'MeanF1'});
        comparisonData = [comparisonData; newRow];
        
        % Write updated comparison
        writetable(comparisonData, otherModelsFile);
    else
        % Create new comparison file
        comparisonData = table({'U-Net_ComboLoss'}, globalAccuracy, meanIoU, meanDice, meanF1, ...
            'VariableNames', {'Model', 'GlobalAccuracy', 'MeanIoU', 'MeanDice', 'MeanF1'});
        writetable(comparisonData, otherModelsFile);
    end
end

fprintf('\n=== TRAINING AND EVALUATION COMPLETE ===\n');
diary off;

%% Safe FLIM-specific augmentation function with strict label checking
function dataOut = safeFlimAugmentImageAndLabel(data)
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
        doFlipH = rand > 0.5;
        doFlipV = rand > 0.5;
        doRotate = rand > 0.3;
        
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

%% Combo Loss function (Cross-entropy + Dice)
function loss = comboLoss(Y, T, classWeights, alpha)
    % Y: predicted probabilities (dlarray)
    % T: target labels (categorical dlarray)
    % classWeights: weight for each class
    % alpha: weight of crossentropy vs. dice loss (0-1)
    
    try
        % Calculate weighted cross-entropy loss
        ceLoss = weightedCrossentropy(Y, T, classWeights);
        
        % Calculate soft Dice loss
        diceLoss = softDiceLoss(Y, T);
        
        % Combine losses with given alpha
        loss = alpha * ceLoss + (1 - alpha) * diceLoss;
    catch ME
        warning('Error in combo loss calculation: %s. Falling back to cross-entropy.', ME.message);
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
