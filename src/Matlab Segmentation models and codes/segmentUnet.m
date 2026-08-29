% NOTE: An earlier, fully superseded draft implementation of this function
% (~140 lines, never executed -- entirely commented out) was removed during
% a professional cleanup pass on 2026-08-29. The original file, including
% that retired draft, is preserved in
% backup_before_cleanup_2026-08-29/segmentUnet.m alongside this file.
% Nothing in the executable code below was changed.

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
