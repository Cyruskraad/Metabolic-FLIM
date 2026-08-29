%% Advanced U-Net Training for NADH FLIM Image Segmentation - Revised Version
% This script implements state-of-the-art techniques to train a U-Net segmentation
% model on NADH FLIM images. Enhancements include:
% 1. Improved loss function weighting (balanced weighted cross-entropy and soft Dice)
% 2. Conservative but robust image augmentation based on MATLAB documentation:
%    https://ch.mathworks.com/help/deeplearning/ref/augmentedimagedatastore.html
%    https://ch.mathworks.com/help/deeplearning/ref/imagedataaugmenter.html
%    https://ch.mathworks.com/help/images/image-augmentation.html
% 3. Minor adjustments in training parameters and regularization.
%
% Note: Some of the ground truth labels are slightly imperfect, and these
%       imperfections can impact training. A conservative augmentation strategy
%       is used to avoid further label–image misalignment.

%% Clean up and setup
clc; clear; close all;

%% Create monitoring directories
monitorDir = 'flim_unet_monitoring_fineTuned_GPT';
if ~exist(monitorDir, 'dir')
    mkdir(monitorDir);
end
metricsDir = fullfile(monitorDir, 'metrics');
visualDir = fullfile(monitorDir, 'visualizations');
checkpointDir = fullfile(monitorDir, 'checkpoints');
predictionsDir = fullfile(monitorDir, 'predictions');
dirs = {metricsDir, visualDir, checkpointDir, predictionsDir};
for i = 1:length(dirs)
    if ~exist(dirs{i}, 'dir')
        mkdir(dirs{i});
    end
end

% Initialize log file
logFile = fullfile(monitorDir, 'training_log.txt');
diary(logFile);
fprintf('Starting Advanced U-Net training for NADH FLIM images (Revised Version)...\n');
fprintf('Date and time: %s\n', datestr(now));

%% Define dataset paths and parameters
imageFolder = fullfile('processed_dataset', 'images');
labelFolder = fullfile('processed_dataset', 'labels');

% Define class names and label IDs
classNames = ["background", "cytoplasm", "nucleus"];
labelIDs   = [0, 1, 2];

fprintf('Dataset folders:\n  Images: %s\n  Labels: %s\n', imageFolder, labelFolder);
fprintf('Classes: %s\n', strjoin(classNames, ', '));

%% Create and sort datastores
imageFiles = dir(fullfile(imageFolder, '*.png'));
labelFiles = dir(fullfile(labelFolder, '*.png'));

[~, idxImg] = sort({imageFiles.name});
[~, idxLbl] = sort({labelFiles.name});
imageFilePaths = fullfile(imageFolder, {imageFiles(idxImg).name});
labelFilePaths = fullfile(labelFolder, {labelFiles(idxLbl).name});

imds = imageDatastore(imageFilePaths);
pxds = pixelLabelDatastore(labelFilePaths, classNames, labelIDs);

fprintf('Dataset information:\n  Number of images: %d\n  Class names: %s\n',...
    numel(imds.Files), strjoin(classNames, ', '));

%% Class Distribution Analysis and Weight Adjustment
fprintf('\n=== CLASS DISTRIBUTION ANALYSIS ===\n');
tbl = countEachLabel(pxds);
disp(tbl);

totalPixels = sum(tbl.PixelCount);
classFrequency = tbl.PixelCount / totalPixels;
medianFreq = median(classFrequency);
classWeights = medianFreq ./ classFrequency;

% ----- Modification: Cap the cytoplasm class weight to reduce overcompensation -----
for i = 1:length(classNames)
    if classNames(i) == "cytoplasm"
        classWeights(i) = min(classWeights(i), 3.0); % cap cytoplasm weight to 3.0
    end
end
classWeightsArray = classWeights;

% Save class distribution information
classDistFile = fullfile(metricsDir, 'class_distribution.csv');
writetable(tbl, classDistFile);

fprintf('Class frequencies and weights:\n');
for i = 1:length(classNames)
    fprintf('  %s: %.4f of pixels, weight = %.4f\n', ...
        classNames(i), classFrequency(i), classWeights(i));
end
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

%% Split Data into Training and Validation Sets
numImages = numel(imds.Files);
idx = randperm(numImages);
nTrain = round(0.9 * numImages);
trainIdx = idx(1:nTrain);
valIdx   = idx(nTrain+1:end);

imdsTrain = subset(imds, trainIdx);
pxdsTrain = subset(pxds, trainIdx);
imdsVal   = subset(imds, valIdx);
pxdsVal   = subset(pxds, valIdx);

fprintf('Split information:\n  Training set: %d images (%.1f%%)\n  Validation set: %d images (%.1f%%)\n',...
    numel(imdsTrain.Files), 100*numel(imdsTrain.Files)/numImages, ...
    numel(imdsVal.Files), 100*numel(imdsVal.Files)/numImages);

trainListFile = fullfile(metricsDir, 'training_images.txt');
valListFile = fullfile(metricsDir, 'validation_images.txt');
writecell(imdsTrain.Files, trainListFile);
writecell(imdsVal.Files, valListFile);

%% Define Target Size and Create Pixel Label Image Datastores with Resizing
targetSize = [512 512];
fprintf('Target image size: [%d %d]\n', targetSize(1), targetSize(2));

dsTrain = pixelLabelImageDatastore(imdsTrain, pxdsTrain, ...
    'OutputSizeMode', 'resize', 'OutputSize', targetSize, ...
    'ColorPreprocessing', 'gray2rgb');
dsVal = pixelLabelImageDatastore(imdsVal, pxdsVal, ...
    'OutputSizeMode', 'resize', 'OutputSize', targetSize, ...
    'ColorPreprocessing', 'gray2rgb');

%% Data Augmentation: Conservative Approach Using Custom Function
fprintf('\n=== CONFIGURING CONSERVATIVE AUGMENTATION ===\n');
fprintf('Applying horizontal flip (p=0.5) and small random rotation in [-5, 5] degrees\n');

% Instead of extensive augmentation (which caused label inconsistencies), we use a conservative strategy.
% This custom augmentation function applies the same transformation to both image and label.

dsTrainAug = transform(dsTrain, @(data)conservativeAugment(data, targetSize));

% Visualize samples from the original and augmented datastore
figure('Name', 'Dataset Samples', 'Position', [100 100 1200 600]);
tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% Original training sample
trainSample = preview(dsTrain);
trainImg = trainSample.inputImage{1};
trainLbl = trainSample.pixelLabelImage{1};

nexttile;
imshow(trainImg); title('Training Image');
nexttile;
imshow(label2rgb(trainLbl)); title('Training Label');

% Augmented sample
augSample = preview(dsTrainAug);
augImg = augSample.inputImage{1};
augLbl = augSample.pixelLabelImage{1};

nexttile;
imshow(augImg); title('Augmented Image');
nexttile;
imshow(label2rgb(augLbl)); title('Augmented Label');

% Validation sample
valSample = preview(dsVal);
valImg = valSample.inputImage{1};
valLbl = valSample.pixelLabelImage{1};

nexttile;
imshow(valImg); title('Validation Image');
nexttile;
imshow(label2rgb(valLbl)); title('Validation Label');

saveas(gcf, fullfile(visualDir, 'dataset_samples.png'));
saveas(gcf, fullfile(visualDir, 'dataset_samples.fig'));

%% Verify Label Categories and Distributions
fprintf('\n=== LABEL VERIFICATION ===\n');
colorMap = [0 0 1; 1 1 0; 0 1 1]; % blue, yellow, cyan
fprintf('Label color mapping for visualization:\n');
for i = 1:length(classNames)
    fprintf('  %d - %s: [%.1f, %.1f, %.1f]\n', i-1, classNames(i), colorMap(i,:));
end

figure('Name', 'Label Verification', 'Position', [100 100 1200 400]);
tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile; imshow(label2rgb(uint8(trainLbl), colorMap, 'k')); title('Original Label (Custom Colors)');
nexttile; imshow(label2rgb(augLbl)); title('Augmented Label (Default Colors)');
nexttile; imshow(label2rgb(uint8(augLbl), colorMap, 'k')); title('Augmented Label (Custom Colors)');
saveas(gcf, fullfile(visualDir, 'label_color_verification.png'));

fprintf('Original label categories: %s\n', strjoin(string(categories(trainLbl)), ', '));
fprintf('Augmented label categories: %s\n', strjoin(string(categories(augLbl)), ', '));

%% Create U-Net Network with ResNet18 Backbone
inputSize = [targetSize 3];
numClasses = numel(classNames);
backboneOption = "resnet50";

fprintf('\n=== CREATING NETWORK ===\n');
fprintf('Creating U-Net network with %s backbone\n', backboneOption);
fprintf('Input size: [%d %d %d]\n', inputSize);
fprintf('Number of classes: %d\n', numClasses);
[encoder, ~] = pretrainedEncoderNetwork(backboneOption, 4);
net = unet(inputSize, numClasses, 'EncoderNetwork', encoder);

figure('Name', 'Network Architecture', 'Position', [100 100 1200 800]);
plot(net);
saveas(gcf, fullfile(visualDir, 'network_architecture.png'));
saveas(gcf, fullfile(visualDir, 'network_architecture.fig'));

%% Configure Custom Combo Loss Function (Balanced Cross-Entropy + Dice)
fprintf('\n=== CONFIGURING CUSTOM COMBO LOSS ===\n');
fprintf('Using combination of weighted cross-entropy and Dice loss with α=0.5\n');
% Set alpha to 0.5 to equally weigh both components.
comboLossFcn = @(Y, T) comboLoss(Y, T, classWeightsArray, 0.5);

%% Define Advanced Training Options with Custom Warmup+Cosine Learning Rate Schedule
fprintf('\n=== SETTING ADVANCED TRAINING PARAMETERS ===\n');
% initialLR = 1.5e-3;
maxEpochs = 20;
% miniBatchSize = 16;

initialLR = 0.0008;  % Slightly lower initial learning rate
miniBatchSize = 16;   % Smaller batch size for better gradient estimates


l2reg = 0.003;  % Increase from 0.002 to reduce overfitting to noisy labels
valFrequency = 20;
iterations = maxEpochs * ceil(numel(imdsTrain.Files)/miniBatchSize);
fprintf('Optimizer: Adam with custom warmup+cosine learning rate schedule\n');
fprintf('Initial learning rate: %g\n', initialLR);
fprintf('Maximum epochs: %d\n', maxEpochs);
fprintf('Mini-batch size: %d\n', miniBatchSize);
fprintf('L2 regularization: %g\n', l2reg);
fprintf('Validation frequency: %d iterations\n', valFrequency);
fprintf('Total iterations for %d epochs: %d\n', maxEpochs, iterations);

% Parameters for the custom learning rate function
warmupSteps =100;
totalSteps = iterations;
finalFactor = 0.01;
initialWarmupFactor = 0.1;

customLRFcn = @(iteration) customWarmupCosine(iteration, initialLR, warmupSteps, totalSteps, initialWarmupFactor, finalFactor);
fprintf('Using custom warmup+cosine learning rate function\n');

opts = trainingOptions('adam', ...
    'InitialLearnRate', initialLR, ...
    'LearnRateSchedule', ["warmup", "cosine"], ... % advanced schedule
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

%% Train the Network Using trainnet with Combo Loss
fprintf('\n=== BEGINNING NETWORK TRAINING ===\n');
fprintf('Starting time: %s\n', datestr(now));
try
    [trainedNet, info] = trainnet(dsTrainAug, net, comboLossFcn, opts);
    save(fullfile(monitorDir, 'trained_unet_combo.mat'), 'trainedNet', 'info', 'classNames', 'inputSize', 'classWeights');
    fprintf('Training complete. Network saved to %s\n', fullfile(monitorDir, 'trained_unet_combo.mat'));
catch ME
    fprintf('Error during training:\n%s\n%s\n', ME.message, getReport(ME, 'extended'));
end
fprintf('Ending time: %s\n', datestr(now));

%% Comprehensive Evaluation on the Validation Set
if exist('trainedNet', 'var')
    fprintf('\n=== COMPREHENSIVE EVALUATION ===\n');
    numTestImages = numel(imdsVal.Files);
    fprintf('Processing %d validation images...\n', numTestImages);
    
    % Initialize metrics
    classIoU = zeros(1, numClasses);
    classDice = zeros(1, numClasses);
    classAccuracy = zeros(1, numClasses);
    classHausdorff = zeros(1, numClasses);
    classPrecision = zeros(1, numClasses);
    classRecall = zeros(1, numClasses);
    
    for i = 1:numTestImages
        img = readimage(imdsVal, i);
        if size(img,3)==1, img = repmat(img, [1,1,3]); end
        img = imresize(img, targetSize);
        gt = readimage(pxdsVal, i);
        gt = imresize(gt, targetSize, 'nearest');
        pred = semanticseg(img, trainedNet, 'Classes', classNames);
        
        % Save comparison images for first 5 samples
        if i <= 5
            [~, fileName] = fileparts(imdsVal.Files{i});
            figure('Visible','off','Position',[100 100 1200 400]);
            tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
            nexttile; imshow(img); title('Input');
            nexttile; imshow(label2rgb(gt)); title('Ground Truth');
            nexttile; imshow(label2rgb(pred)); title('Prediction');
            saveas(gcf, fullfile(predictionsDir, sprintf('%s_pred.png', fileName)));
            close(gcf);
        end
        
        for c = 1:numClasses
            gtClass = (gt == classNames(c));
            predClass = (pred == classNames(c));
            intersection = sum(gtClass(:) & predClass(:));
            union = sum(gtClass(:) | predClass(:));
            if union > 0
                classIoU(c) = classIoU(c) + intersection/union;
            end
            if (sum(gtClass(:)) + sum(predClass(:))) > 0
                classDice(c) = classDice(c) + 2*intersection/(sum(gtClass(:))+sum(predClass(:)));
            end
            TP = intersection;
            FP = sum(predClass(:)) - TP;
            FN = sum(gtClass(:)) - TP;
            TN = numel(gt) - TP - FP - FN;
            classAccuracy(c) = classAccuracy(c) + (TP+TN)/numel(gt);
            if (TP+FP) > 0
                classPrecision(c) = classPrecision(c) + TP/(TP+FP);
            end
            if (TP+FN) > 0
                classRecall(c) = classRecall(c) + TP/(TP+FN);
            end
            if sum(gtClass(:)) > 0 && sum(predClass(:)) > 0
                try
                    dtGt = bwdist(~gtClass);
                    dtPred = bwdist(~predClass);
                    boundGt = bwperim(gtClass);
                    boundPred = bwperim(predClass);
                    d1 = max(dtPred(boundGt));
                    d2 = max(dtGt(boundPred));
                    classHausdorff(c) = classHausdorff(c) + max(d1,d2);
                catch
                    classHausdorff(c) = classHausdorff(c);
                end
            end
        end
    end
    
    classIoU = classIoU / numTestImages;
    classDice = classDice / numTestImages;
    classAccuracy = classAccuracy / numTestImages;
    classPrecision = classPrecision / numTestImages;
    classRecall = classRecall / numTestImages;
    classHausdorff = classHausdorff / numTestImages;
    
    classF1 = zeros(1, numClasses);
    for c = 1:numClasses
        if (classPrecision(c)+classRecall(c)) > 0
            classF1(c) = 2*classPrecision(c)*classRecall(c) / (classPrecision(c)+classRecall(c));
        end
    end
    meanIoU = mean(classIoU);
    meanDice = mean(classDice);
    globalAccuracy = mean(classAccuracy);
    meanPrecision = mean(classPrecision);
    meanRecall = mean(classRecall);
    meanHausdorff = mean(classHausdorff);
    meanF1 = mean(classF1);
    
    fprintf('\nOverall Metrics:\n  Global Accuracy: %.4f\n  Mean IoU: %.4f\n  Mean Dice Score: %.4f\n  Mean F1 Score: %.4f\n  Mean Hausdorff Distance: %.4f pixels\n',...
        globalAccuracy, meanIoU, meanDice, meanF1, meanHausdorff);
    
    fprintf('\nPer-Class Metrics:\n  Class      IoU     Dice    Accuracy  Precision  Recall   F1      Hausdorff\n');
    fprintf('--------------------------------------------------------------------------\n');
    for c = 1:numClasses
        fprintf('  %-10s  %.4f   %.4f   %.4f    %.4f     %.4f    %.4f    %.2f\n',...
            classNames(c), classIoU(c), classDice(c), classAccuracy(c),...
            classPrecision(c), classRecall(c), classF1(c), classHausdorff(c));
    end
    
    metricTable = table(classNames', classIoU', classDice', classAccuracy', classPrecision', classRecall', classF1', classHausdorff',...
        'VariableNames', {'Class', 'IoU', 'Dice', 'Accuracy', 'Precision', 'Recall', 'F1', 'Hausdorff'});
    writetable(metricTable, fullfile(metricsDir, 'comprehensive_metrics.csv'));
    overallMetrics = table(globalAccuracy, meanIoU, meanDice, meanF1, meanPrecision, meanRecall, meanHausdorff,...
        'VariableNames', {'GlobalAccuracy','MeanIoU','MeanDice','MeanF1','MeanPrecision','MeanRecall','MeanHausdorff'});
    writetable(overallMetrics, fullfile(metricsDir, 'overall_metrics.csv'));
    
    figure('Name', 'Per-Class Metrics', 'Position', [100 100 1200 800]);
    tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
    nexttile; bar([classIoU; classDice]'); legend('IoU','Dice'); title('IoU and Dice by Class'); xticklabels(classNames); grid on;
    nexttile; bar([classPrecision; classRecall]'); legend('Precision','Recall'); title('Precision and Recall by Class'); xticklabels(classNames); grid on;
    nexttile; bar(classF1); title('F1 Score by Class'); xticklabels(classNames); grid on;
    nexttile; bar(classHausdorff); title('Hausdorff Distance by Class (pixels)'); xticklabels(classNames); grid on;
    saveas(gcf, fullfile(visualDir, 'per_class_metrics.png'));
    saveas(gcf, fullfile(visualDir, 'per_class_metrics.fig'));
    
    % Optional: Update model comparison metrics
    otherModelsFile = fullfile(metricsDir, 'model_comparison.csv');
    if exist(otherModelsFile, 'file')
        comparisonData = readtable(otherModelsFile);
        newRow = table({'U-Net_ComboLoss'}, globalAccuracy, meanIoU, meanDice, meanF1,...
            'VariableNames', {'Model','GlobalAccuracy','MeanIoU','MeanDice','MeanF1'});
        comparisonData = [comparisonData; newRow];
        writetable(comparisonData, otherModelsFile);
    else
        comparisonData = table({'U-Net_ComboLoss'}, globalAccuracy, meanIoU, meanDice, meanF1,...
            'VariableNames', {'Model','GlobalAccuracy','MeanIoU','MeanDice','MeanF1'});
        writetable(comparisonData, otherModelsFile);
    end
end

fprintf('\n=== TRAINING AND EVALUATION COMPLETE ===\n');
diary off;

%% --- Helper Functions ---

%% Conservative Augmentation Function
function dataOut = conservativeAugment(data, targetSize)
    % Apply a conservative augmentation: a random rotation in the range [-5,5] degrees
    % and a horizontal flip with probability 0.5. The same transformation is applied
    % to both the image and its corresponding label.
    
    I = data.inputImage{1};
    L = data.pixelLabelImage{1};
    
    % Generate small random rotation angle (in degrees)
    angle = -5 + 10*rand;  % uniformly in [-5,5]
    % Determine horizontal flip (50% chance)
    doFlipH = rand > 0.5;
    
    % Create affine transformation matrix for rotation
    tform = affine2d([cosd(angle) -sind(angle) 0; sind(angle) cosd(angle) 0; 0 0 1]);
    if doFlipH
        % Apply horizontal flip by composing with a reflection matrix
        tformFlip = affine2d([-1 0 0; 0 1 0; size(I,2) 0 1]);
        tform = affine2d(tform.T * tformFlip.T);
    end
    
    % Define output spatial reference based on targetSize
    outputRef = imref2d(targetSize);
    
    % Apply transformation
    Iout = imwarp(I, tform, 'OutputView', outputRef, 'FillValues', 0);
    % Use 'nearest' for label interpolation to keep categorical values intact
    Lout = imwarp(L, tform, 'OutputView', outputRef, 'InterpolationMethod', 'nearest');
    
    % Return augmented data as a table (keeping same variable names)
    dataOut = table({Iout}, {Lout}, 'VariableNames', {'inputImage', 'pixelLabelImage'});
end

%% Combo Loss Function (Weighted Cross-Entropy + Soft Dice)
function loss = comboLoss(Y, T, classWeights, alpha)
    try
        ceLoss = weightedCrossentropy(Y, T, classWeights);
        diceLoss = softDiceLoss(Y, T);
        loss = alpha * ceLoss + (1-alpha) * diceLoss;
    catch ME
        warning('Error in combo loss: %s. Falling back to cross-entropy.', ME.message);
        loss = crossentropy(Y, T);
    end
end

%% Weighted Cross-Entropy Loss
function loss = weightedCrossentropy(Y, T, classWeights)
    numClasses = size(Y,3);
    if iscategorical(T)
        classIdx = double(T);
        TOneHot = zeros(size(Y), 'like', Y);
        for c = 1:numClasses
            TOneHot(:,:,c,:) = (classIdx == c);
        end
    else
        TOneHot = T;
    end
    epsilon = 1e-7;
    ceLoss = -sum(TOneHot .* log(Y+epsilon), 3);
    weightMap = zeros(size(ceLoss), 'like', ceLoss);
    for c = 1:numClasses
        classIndicator = TOneHot(:,:,c,:);
        weightMap = weightMap + classWeights(c) * classIndicator;
    end
    weightedLoss = ceLoss .* weightMap;
    loss = mean(weightedLoss(:));
end

%% Soft Dice Loss Function
function loss = softDiceLoss(Y, T)
    numClasses = size(Y,3);
    epsilon = 1e-7;
    if iscategorical(T)
        classIdx = double(T);
        TOneHot = zeros(size(Y), 'like', Y);
        for c = 1:numClasses
            TOneHot(:,:,c,:) = (classIdx == c);
        end
    else
        TOneHot = T;
    end
    dicePerClass = zeros(numClasses,1, 'like', Y);
    for c = 1:numClasses
        Yc = Y(:,:,c,:);
        Tc = TOneHot(:,:,c,:);
        intersection = sum(Yc(:).*Tc(:));
        union = sum(Yc(:)) + sum(Tc(:));
        diceCoef = (2*intersection + epsilon) / (union + epsilon);
        dicePerClass(c) = 1 - diceCoef;
    end
    loss = mean(dicePerClass);
end

%% Custom Warmup + Cosine Learning Rate Function
function lr = customWarmupCosine(iteration, baseLR, warmupSteps, totalSteps, initialWarmupFactor, finalFactor)
    if iteration <= warmupSteps
        factor = initialWarmupFactor + (1 - initialWarmupFactor)*(iteration/warmupSteps);
        lr = baseLR * factor;
    else
        cosineProgress = (iteration - warmupSteps) / (totalSteps - warmupSteps);
        cosineProgress = min(1, cosineProgress);
        factor = finalFactor + 0.5 * (1 - finalFactor) * (1 + cos(pi * cosineProgress));
        lr = baseLR * factor;
    end
    if mod(iteration, 50) == 0
        fprintf('Iteration %d: learning rate = %g\n', iteration, lr);
    end
end
