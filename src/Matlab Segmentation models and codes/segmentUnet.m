% function varargout = segmentUnet(imageInput, varargin)
% % segmentUnet  Semantic segmentation using a pretrained U‑Net model.
% %
% %   [cellMask, cytoplasmMask, nucleiMask] = segmentUnet(imageInput)
% %   returns three binary masks for a cell microscopy image:
% %       cellMask       – union of cytoplasm and nuclei,
% %       cytoplasmMask  – cytoplasm only,
% %       nucleiMask     – nuclei only.
% %
% %   INPUTS:
% %     imageInput : filename (char/string) or image array (32‑bit, uint16, uint8, etc.)
% %
% %   OUTPUTS (in order):
% %     cellMask, cytoplasmMask, nucleiMask
% %
% %   If fewer than three outputs are requested, the function returns a 1×3 cell
% %   array: {cellMask, cytoplasmMask, nucleiMask}.
% %
% %   NAME–VALUE PAIRS:
% %     'ModelFile' : full path to the .mat containing
% %                   trainedNet, inputSize, classNames.
% %                   Default: same folder as this function, file
% %                   'trained_unet_enhanced.mat'.
% %     'Verbose'   : true/false. If true, prints status and warnings
% %                   (default: false).
% %
% %   NOTES:
% %     • The model file must contain:
% %         – trainedNet   : a dlnetwork,
% %         – inputSize    : [H W C],
% %         – classNames   : ["background","cytoplasm","nucleus"].
% %     • Raw images of any bit depth are rescaled to the network’s
% %       uint8 [0–255] range via mat2gray→im2uint8, then cast to single.
% %     • The network was trained on uint8 [0–255] images with
% %       'zerocenter' normalization; our code feeds it single([0–255]).
% %     • Masks are resized back to the original image size.
% %     • Further per-cell labeling (connected components) is out of scope.
% %
% %   EXAMPLE:
% %     I = imread('raw32bitImage.tif');
% %     [cellM, cytoM, nucM] = segmentUnet(I, 'Verbose', true);
% %     imshow(labeloverlay(I, nucM, 'Transparency',0.5));
% %
% %   Author: [Your Name]   Date: [Today’s Date]
% 
%   %% Parse name/value args
%   p = inputParser;
%   defaultModel = fullfile(fileparts(mfilename('fullpath')), 'trained_unet_enhanced_1.mat');
%   addParameter(p, 'ModelFile', defaultModel, @(x) ischar(x)||isstring(x));
%   addParameter(p, 'Verbose',   false,         @islogical);
%   parse(p, varargin{:});
%   modelFile = char(p.Results.ModelFile);
%   verbose   = p.Results.Verbose;
% 
%   %% Close extraneous figures
%   % close all;
% 
%   %% Load model once
%   persistent net inputSize classNames modelUsed
%   if isempty(net) || ~strcmp(modelUsed, modelFile)
%     if ~isfile(modelFile)
%       error('Model file not found: %s', modelFile);
%     end
%     S = load(modelFile, 'trainedNet','inputSize','classNames');
%     if ~isfield(S,'trainedNet') || ~isfield(S,'inputSize') || ~isfield(S,'classNames')
%       error('Model file must contain trainedNet, inputSize, and classNames.');
%     end
%     net        = S.trainedNet;
%     inputSize  = S.inputSize;    % [H W C], e.g. [512 512 3]
%     classNames = S.classNames;    % e.g. ["background","cytoplasm","nucleus"]
%     modelUsed  = modelFile;
%     if verbose
%       fprintf('Loaded model from %s\n', modelFile);
%       fprintf('  inputSize = [%d %d %d]\n', inputSize);
%       fprintf('  classNames = %s\n', strjoin(cellstr(classNames),',')); 
%     end
%   end
% 
%   %% Read & remember original size
%   if ischar(imageInput)||isstring(imageInput)
%     Iorig = imread(imageInput);
%   else
%     Iorig = imageInput;
%   end
%   origSize = size(Iorig,[1 2]);
% 
%   %% Convert to RGB if needed
%   if size(Iorig,3)==1
%     Iorig = repmat(Iorig,[1 1 3]);
%     if verbose, fprintf('Converted grayscale→RGB.\n'); end
%   end
% 
%   %% Resize to network input & rescale intensities
%   netSize = inputSize(1:2);
%   Ires = imresize(Iorig, netSize, 'bilinear');
% 
%   % Bring any data type to uint8 [0,255] via mat2gray
%   Ires = im2uint8(mat2gray(Ires));
% 
%   % Convert to single for the network (no 0–1 scaling)
%   Ires = single(Ires);
% 
%   %% Prepare dlarray & run prediction
%   dlI = dlarray(Ires,'SSC');
%   if canUseGPU, dlI = gpuArray(dlI); end
%   try
%     scores = predict(net, dlI);
%   catch ME
%     error('Error during predict(): %s', ME.message);
%   end
%   scores = gather(extractdata(scores));
% 
%   %% Assign each pixel to the highest‐scoring class
%   [~, idx] = max(scores,[],3);
% 
%   %% Build binary masks & resize back to orig size
%   % Find class indices:
%   idxC = find(strcmpi(cellstr(classNames),'cytoplasm'),1);
%   idxN = find(strcmpi(cellstr(classNames),'nucleus'),1);
%   if isempty(idxC)||isempty(idxN)
%     error('classNames must include "cytoplasm" and "nucleus".');
%   end
%   cytoplasmMask = (idx==idxC);
%   nucleiMask    = (idx==idxN);
%   cellMask      = cytoplasmMask | nucleiMask;
% 
%   % Resize masks back to original image size:
%   cellMask      = imresize(cellMask, origSize,'nearest');
%   cytoplasmMask = imresize(cytoplasmMask, origSize,'nearest');
%   nucleiMask    = imresize(nucleiMask, origSize,'nearest');
% 
%   %% Return outputs in prescribed order
%   % 1: cellMask, 2: cytoplasmMask, 3: nucleiMask
%   if nargout==3
%     varargout = {cellMask, cytoplasmMask, nucleiMask};
%   else
%     varargout = {{cellMask, cytoplasmMask, nucleiMask}};  
%     if verbose
%       warning('Expected 3 outputs; returning a 1×3 cell array instead.');
%     end
%   end
% end

function varargout = segmentUnet(imageInput, varargin)
%% segmentUnet  Initial semantic segmentation using a pretrained U‑Net model
%  [cellMask, cytoplasmMask, nucleiMask] = segmentUnet(imageInput, ...)
%
%  This function performs the initial segmentation of cell microscopy images
%  using a pretrained U‑Net. It loads the model once, preprocesses the input,
%  runs inference, and returns three binary masks:
%    • cellMask       - combined cytoplasm + nuclei
%    • cytoplasmMask  - cytoplasm only
%    • nucleiMask     - nuclei only
%
%  NAME–VALUE PAIRS:
%    'ModelFile'    - full path to .mat with trainedNet,inputSize,classNames
%                     (default: same folder as this .m, 'trained_unet_enhanced.mat')
%    'Verbose'      - true/false to print progress (default: false)
%    'CleanMasks'   - true/false to fill holes/remove speckles (default: true)
%    'PreprocessFcn'- custom preprocess function, I->I (default: stretch→uint8→single)
%
%  OUTPUTS:
%    cellMask      - HxW logical: cytoplasm OR nuclei
%    cytoplasmMask - HxW logical: cytoplasm
%    nucleiMask    - HxW logical: nuclei
%
%  NOTE: This model’s channel order is swapped at training; cytoplasm and
%  nucleus outputs are inverted. We correct that here by swapping masks.

%% Parse inputs
p = inputParser;
defaultModel = fullfile(fileparts(mfilename('fullpath')), 'trained_unet_enhanced_1.mat');
addParameter(p,'ModelFile',   defaultModel, @(x) isfile(x));
addParameter(p,'Verbose',     false,         @islogical);
addParameter(p,'CleanMasks',  true,          @islogical);
addParameter(p,'PreprocessFcn',[], @(f) isempty(f)||isa(f,'function_handle'));
parse(p, varargin{:});
modelFile     = p.Results.ModelFile;
verbose       = p.Results.Verbose;
cleanMasks    = p.Results.CleanMasks;
preprocessFcn = p.Results.PreprocessFcn;

%% Suppress figures
% close all;

%% Load pretrained network once
persistent net inputSize classNames lastModel
if isempty(net)||~strcmp(lastModel,modelFile)
    S = load(modelFile,'trainedNet','inputSize','classNames');
    net        = S.trainedNet;
    inputSize  = S.inputSize;
    classNames = S.classNames;
    lastModel  = modelFile;
    if verbose
        fprintf('Loaded model from %s\n', modelFile);
        fprintf(' inputSize = [%d %d %d]\n', inputSize);
        fprintf(' classNames = %s\n', strjoin(cellstr(classNames),','));
    end
end

%% Read image & record size
if ischar(imageInput)||isstring(imageInput)
    Iorig = imread(imageInput);
else
    Iorig = imageInput;
end
[h0,w0,~] = size(Iorig);

%% Convert grayscale to RGB
if size(Iorig,3)==1
    Iorig = repmat(Iorig,[1 1 3]);
    if verbose, fprintf('Converted to RGB.\n'); end
end

%% Letterbox resize to network input
H = inputSize(1); W = inputSize(2);
if h0==H && w0==W
    Ires = Iorig;
else
    scale = min(H/h0, W/w0);
    newSz = round([h0 w0]*scale);
    tmp   = imresize(Iorig, newSz, 'bilinear');
    padT  = floor((H-newSz(1))/2); padB = H-newSz(1)-padT;
    padL  = floor((W-newSz(2))/2); padR = W-newSz(2)-padL;
    Ires  = padarray(padarray(tmp,[padT padL],0,'pre'),[padB padR],0,'post');
end

%% Preprocess intensities
autoproc = @(I) single(im2uint8(mat2gray(I)));
if isempty(preprocessFcn)
    Ires = autoproc(Ires);
else
    Ires = preprocessFcn(Ires);
end

%% Predict segmentation
dlI = dlarray(Ires,'SSC');
if canUseGPU, dlI = gpuArray(dlI); end
scores = gather(extractdata(predict(net,dlI)));
[~,segIdx] = max(scores,[],3);

%% Determine correct channel mapping
order = cellstr(classNames);
% original mapping: cytoplasm→2, nucleus→3
idxCyto = find(strcmpi(order,'cytoplasm'),1);
idxNuc  = find(strcmpi(order,'nucleus'  ),1);
% swap indices since training produced inverted channels
tmp     = idxCyto; idxCyto = idxNuc; idxNuc = tmp;
if verbose
    fprintf('Channel order: %s\n', strjoin(order,','));
    fprintf('Swapped mapping: cytoplasm→%d, nucleus→%d\n', idxCyto, idxNuc);
end

%% Build masks
cytoplasmMask = segIdx==idxCyto;
nucleiMask    = segIdx==idxNuc;
cellMask      = cytoplasmMask | nucleiMask;

%% Restore original size
restore = @(M) imresize(M,[h0 w0],'nearest');
cellMask      = restore(cellMask);
cytoplasmMask = restore(cytoplasmMask);
nucleiMask    = restore(nucleiMask);

%% Optional cleanup
% if cleanMasks
%     cellMask      = bwareaopen(imfill(cellMask,'holes'),50);
%     cytoplasmMask = bwareaopen(imfill(cytoplasmMask,'holes'),50);
%     nucleiMask    = bwareaopen(imfill(nucleiMask,'holes'),50);
%     if verbose, fprintf('Cleaned masks.\n'); end
% end

%% Return outputs: 1=cell, 2=cytoplasm, 3=nucleus
if nargout==3
    varargout = {cellMask,cytoplasmMask,nucleiMask};
else
    varargout = {{cellMask,cytoplasmMask,nucleiMask}};
    if verbose, warning('Expected 3 outputs; returning cell array.'); end
end
end