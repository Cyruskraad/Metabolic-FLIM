function varargout = segment_Unet(imageInput, varargin)
%% segmentUnet  Initial semantic segmentation using a pretrained U‑Net model
%  [cellMask, cytoplasmMask, nucleiMask] = segmentUnet(imageInput, ...)
%
%  This function performs the *initial* semantic segmentation of cell
%  microscopy images using a pretrained U‑Net. It loads the model only once,
%  preprocesses the input, runs inference, and returns three binary masks:
%    • cellMask       - combined cytoplasm + nucleus mask
%    • cytoplasmMask  - cytoplasm-only mask
%    • nucleiMask     - nucleus-only mask
%
%  PARAMETERS
%    imageInput  - (string or char) filename, or (HxWx1/3 array) image data.
%                  Supported types: uint8, uint16, single, double, etc.
%
%  OPTIONAL NAME-VALUE PAIRS
%    'ModelFile'    - full path to .mat file containing:
%                       trainedNet   (dlnetwork),
%                       inputSize    ([H W C]),
%                       classNames   (string array).
%                     Default: 'trained_unet_enhanced.mat' in this function's folder.
%    'Verbose'      - (logical) print progress/warnings (default: false).
%    'CleanMasks'   - (logical) perform morphological cleanup (default: true).
%    'PreprocessFcn'- (function_handle) custom preprocess function, I->I. Default:
%                     stretch to [0,255] uint8 via mat2gray->im2uint8, then single.
%
%  OUTPUTS
%    cellMask      - HxW logical: cytoplasm ∪ nuclei
%    cytoplasmMask - HxW logical: cytoplasm only
%    nucleiMask    - HxW logical: nucleus only
%
%  NOTES
%    • This is the *initial* segmentation step. Further post-processing and
%      per-cell labeling should be done downstream.
%    • The pretrained model must have classNames = ["background","cytoplasm","nucleus"].
%    • The function uses a persistent model load for efficiency.
%    • Resize is done once using letterboxing to preserve alignment.
%
%  EXAMPLE
%    I = imread('raw32bitImage.tif');
%    [Mcell, Mcyto, Mnuc] = segmentUnet(I, 'Verbose',true);
%    figure; imshow(labeloverlay(I, Mnuc, 'Transparency',0.5));

%% Parse input arguments
p = inputParser;
% defaultModel = fullfile(fileparts(mfilename('fullpath')), 'trained_unet_enhanced_1.mat');

defaultModel = fullfile(fileparts(mfilename('fullpath')), 'trained_deeplab_enhanced_02May.mat');

addParameter(p,'ModelFile',   defaultModel, @(x) isfile(x));
addParameter(p,'Verbose',     false,         @islogical);
addParameter(p,'CleanMasks',  true,          @islogical);
addParameter(p,'PreprocessFcn',[], @(f) isempty(f) || isa(f,'function_handle'));
parse(p, varargin{:});
modelFile     = p.Results.ModelFile;
verbose       = p.Results.Verbose;
cleanMasks    = p.Results.CleanMasks;
preprocessFcn = p.Results.PreprocessFcn;

%% Suppress stray figures
% close all;

%% Load pretrained network (persistent for efficiency)
persistent net inputSize classNames lastModel;
if isempty(net) || ~strcmp(lastModel,modelFile)
    data = load(modelFile,'trainedNet','inputSize','classNames');
    if ~isfield(data,'trainedNet') || ~isfield(data,'inputSize') || ~isfield(data,'classNames')
        error('Model file must contain trainedNet, inputSize, and classNames.');
    end
    net        = data.trainedNet;
    inputSize  = data.inputSize;    % [H W C]
    classNames = data.classNames;    % e.g. ["background","cytoplasm","nucleus"]
    lastModel  = modelFile;
    if verbose
        fprintf('Loaded model: %s\n', modelFile);
        fprintf(' inputSize = [%d %d %d]\n', inputSize);
        fprintf(' classNames = %s\n', strjoin(cellstr(classNames),','));
    end
end

%% Read input image and record original size
if ischar(imageInput) || isstring(imageInput)
    Iorig = imread(imageInput);
else
    Iorig = imageInput;
end
[h0,w0,~] = size(Iorig);

%% Convert grayscale to RGB
if size(Iorig,3)==1
    Iorig = repmat(Iorig, [1 1 3]);
    if verbose, fprintf('Converted grayscale to RGB.\n'); end
end

%% Resize via letterbox to network input
H = inputSize(1); W = inputSize(2);
if h0==H && w0==W
    Ires = Iorig;
else
    scale = min(H/h0, W/w0);
    newSz = round([h0 w0] * scale);
    Itmp  = imresize(Iorig, newSz, 'bicubic');
    padT  = floor((H-newSz(1))/2); padB = H-newSz(1)-padT;
    padL  = floor((W-newSz(2))/2); padR = W-newSz(2)-padL;
    Ires  = padarray(padarray(Itmp, [padT padL], 0, 'pre'), [padB padR], 0, 'post');
end

%% Preprocess intensities
if isempty(preprocessFcn)
    % default: stretch to [0,255]
    Ires = im2uint8(mat2gray(Ires));
    Ires = single(Ires);
else
    Ires = preprocessFcn(Ires);
end

 %% Predict segmentation
% dlI = dlarray(Ires,'SSC');
% if canUseGPU, dlI = gpuArray(dlI); end
% scores = gather(extractdata(predict(net, dlI)));
% [~,segIdx] = max(scores,[],3);

  %% Predict segmentation
  dlI = dlarray(Ires,'SSC');
  if canUseGPU, dlI = gpuArray(dlI); end
  scores = gather(extractdata( predict(net, dlI) ));

  %% Debug: verify which channel corresponds to which class
  if verbose
    order = cellstr(classNames);
    fprintf(' Model''s classNames = %s\n', strjoin(order, ', '));

    % Pick a small known‑cytoplasm patch (e.g. top‑left corner)
    r = 1:min(5,size(scores,1));
    c = 1:min(5,size(scores,2));
    patch = scores(r,c,:);
    avgScore = squeeze(mean(mean(patch,1),2));  
    fprintf('  Average scores per channel: [%s]\n', sprintf(' %.3f', avgScore));
    fprintf('  → highest average for channel %d\n', find(avgScore==max(avgScore),1));
  end

  %% Now assign each pixel to the class with maximum score
  [~, segIdx] = max(scores,[],3);

if verbose
    % Find any pixel labeled “cytoplasm” by your current mapping:
    maskC = (segIdx == idxCyto);
    if ~any(maskC(:))
        warning('No pixels predicted as cytoplasm—cannot test mapping.');
    else
        % Pick the first one
        lin = find(maskC,1);
        [r,c] = ind2sub(size(segIdx), lin);
        sc = squeeze(scores(r,c,:))';  % 1×3 vector of channel scores
        fprintf('At a predicted‐cytoplasm pixel: scores = [%.3f  %.3f  %.3f]\n', sc);
        fprintf('  → highest at channel %d\n', find(sc==max(sc),1));
    end
end

%% Determine channel indices for each class
order = cellstr(classNames);
idxCyto = find(strcmpi(order,'cytoplasm'),1);
idxNuc  = find(strcmpi(order,'nucleus'),1);
if verbose
    fprintf('Channel order: %s\n', strjoin(order,','));
    fprintf('Mapping: cytoplasm→%d, nucleus→%d\n', idxCyto, idxNuc);
end
if isempty(idxCyto) || isempty(idxNuc)
    error('Class names must include cytoplasm and nucleus.');
end

%% Build binary masks
cytoplasmMask = segIdx==idxCyto;
nucleiMask    = segIdx==idxNuc;
cellMask      = cytoplasmMask | nucleiMask;

%% Restore to original size (nearest neighbor)
restore = @(M) imresize(M, [h0 w0], 'bicubic');
cellMask      = restore(cellMask);
cytoplasmMask = restore(cytoplasmMask);
nucleiMask    = restore(nucleiMask);

%% Optional cleanup: fill holes + remove small objects
% if cleanMasks
%     cellMask      = bwareaopen(imfill(cellMask,'holes'),50);
%     cytoplasmMask = bwareaopen(imfill(cytoplasmMask,'holes'),50);
%     nucleiMask    = bwareaopen(imfill(nucleiMask,'holes'),50);
%     if verbose, fprintf('Performed morphological cleanup.\n'); end
% end

%% Return outputs in fixed order
% 1: cellMask, 2: cytoplasmMask, 3: nucleiMask
if nargout==3
    varargout = {cellMask, cytoplasmMask, nucleiMask};
else
    varargout = {{cellMask, cytoplasmMask, nucleiMask}};
    if verbose
        warning('Expected 3 outputs; returning a 1×3 cell array instead.');
    end
end
end
