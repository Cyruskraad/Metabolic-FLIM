function results = segmentCellsEnhanced(Iorig, varargin)
% segmentCellsEnhanced  End-to-end NADH FLIM segmentation pipeline
%   Performs preprocessing, U-Net segmentation, post-processing,
%   individual cell labeling, feature extraction, and mitochondrial
%   network segmentation (updated algorithm from classical code).

%% Parse inputs
p = inputParser;
addRequired(p,'Iorig',@(x)isnumeric(x)&&ismatrix(x));
addParameter(p,'MinCellArea',500,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'MinNucleusArea',100,@(x)isnumeric(x)&&isscalar(x));
addParameter(p,'MaxNucleusArea',Inf, @(x)isnumeric(x)&&isscalar(x));
addParameter(p,'CleanMasks', true, @islogical);
addParameter(p,'Verbose',    false, @islogical);
parse(p,Iorig,varargin{:});
opts = p.Results;

%% Preprocess (adaptive hist eq + bilateral)
Iproc = im2double(Iorig);
 Iproc = rescale(Iproc);
 % Iproc = adapthisteq(Iproc,'ClipLimit',0.001,'NumTiles',[4 4]);
 % Iproc = rescale(Iproc);
Iproc = imadjust(Iproc, stretchlim(Iproc), []);



%% 1) Initial segmentation
[cellMask, cytoMask, nucMask] = segmentUnet(Iproc, 'Verbose', opts.Verbose, 'CleanMasks', opts.CleanMasks);

%% 2) Post-cleaning & cell labeling
if opts.CleanMasks
    % Smooth cell mask with morphological operations
    cellMask = imfill(cellMask,'holes');
    cellMask = bwareaopen(cellMask,opts.MinCellArea);
    cellMask = imdilate(cellMask, strel('disk', 1));
    cellMask = imclose(cellMask, strel('disk', 1)); % Smoother boundaries
    cellMask = imfill(cellMask,'holes');
    
% Clean nucleus mask with enhanced distance criteria
    nucMask = imfill(nucMask,'holes');
    nucMask = bwareaopen(nucMask, opts.MinNucleusArea);
    nucMask = imclose(nucMask, strel('disk', 1)); % Light smoothing
    nucMask = imfill(nucMask, 'holes');
    
    % Process each cell separately
    [labeledCells, numCells] = bwlabel(cellMask);
    
    % For each cell, check for multiple nuclei and apply filtering
    for cellIdx = 1:numCells
        % Get current cell mask
        currentCellMask = (labeledCells == cellIdx);
        
        % Extract nuclei within this cell
        currentCellNuclei = nucMask & currentCellMask;
        
        % Label individual nuclei in this cell
        [labeledNuclei, numNuclei] = bwlabel(currentCellNuclei);
        
        % Only apply filtering if this cell has multiple nuclei
        if numNuclei > 1
            % Get properties of all nuclei in this cell
            props = regionprops(labeledNuclei, 'Area', 'Centroid', 'Solidity');
            
            % Find the largest nucleus in this cell (main one)
            areas = [props.Area];
            [~, mainNucleiIdx] = sort(areas, 'descend');
            mainNucleus = mainNucleiIdx(1);
            mainCentroid = props(mainNucleus).Centroid;
            
            % Check each smaller nucleus in this cell
            toRemove = false(1, numNuclei);
            for i = 1:numNuclei
                if i ~= mainNucleus
                    % Calculate distance to main nucleus
                    currentCentroid = props(i).Centroid;
                    distance = sqrt(sum((currentCentroid - mainCentroid).^2));
                    
                    % Calculate relative size
                    relativeSize = props(i).Area / props(mainNucleus).Area;
                    
                    % More aggressive criteria for small nuclei
                    % 1. Small relative size OR
                    % 2. Far distance relative to cell size OR
                    % 3. Non-solid shape (not a typical nucleus characteristic)
                    if (relativeSize < 0.4) || ...
                       (distance > 3 * sqrt(props(mainNucleus).Area)) || ...
                       (props(i).Solidity < 0.8 && relativeSize < 0.7)
                        toRemove(i) = true;
                    end
                end
            end
            
            % Remove the identified artifacts only within this cell
            for i = find(toRemove)
                nucMask(labeledNuclei == i) = 0;
            end
        end
    end
end

% Filter cells based on size
CC = bwconncomp(cellMask);
stats = regionprops(CC,'Area');
keep = find([stats.Area]>=opts.MinCellArea);
cellMask = ismember(labelmatrix(CC),keep);
cellMask = imclose(cellMask, strel('disk', 1)); % Final smoothing of cell boundaries
cellMask = imfill(cellMask,'holes');

% Ensure cell regions have both nucleus and cytoplasm
CC = bwconncomp(cellMask);
Lcell = labelmatrix(CC);
validCells = [];

% Ensure proper mask relationships
cytoMask = cellMask & ~nucMask;

% Process each cell region
for i = 1:CC.NumObjects
    currentCellMask = (Lcell == i);
    
    % Check if this cell region contains a nucleus
    hasNucleus = any(currentCellMask & nucMask, 'all');
    
    % Check if this cell region contains cytoplasm
    hasCytoplasm = any(currentCellMask & cytoMask, 'all');
    
    % Only keep valid cells with both nucleus and cytoplasm
    if hasNucleus && hasCytoplasm
        validCells = [validCells, i];
    end
end

% Update cell mask to only include valid regions
cellMask = ismember(Lcell, validCells);

% Update cytoplasm mask (cell excluding nucleus)
cytoMask = cellMask & ~nucMask;

%% 3) Enhanced mitochondrial network segmentation with refinement
% 3a) Preprocessing for mitochondria detection - less aggressive
Imito = rescale(Iorig);

% Gentle contrast enhancement and noise reduction
Imito = adapthisteq(Imito, 'ClipLimit', 0.003, 'NumTiles', [4 4]);
Imito = imgaussfilt(Imito, 0.5); % Light Gaussian filter to reduce noise
Imito = imadjust(Imito);

% Moderate sharpening
Imito = imsharpen(Imito, 'Amount', 0.8, 'Radius', 1.2, 'Threshold', 0.05);

% 3b) Feature enhancement with fiber metrics
hess = fibermetric(Imito, 'ObjectPolarity', 'bright', 'StructureSensitivity', 0.5);
tophatFeat = imtophat(Imito, strel('disk', 3));
tophatFeat = rescale(tophatFeat);

% Combine features with adjusted weights
mitoFeat = hess * 0.8 + tophatFeat * 0.2; 
mitoFeat = rescale(mitoFeat);

% 3c) Restrict to cytoplasm
mitoFeat = mitoFeat .* cytoMask;

% 3d) Thresholding - slightly more conservative
level = graythresh(mitoFeat(cytoMask));
mitoMask = imbinarize(mitoFeat, level * 0.5);

% 3e) Enhanced multi-step refinement for mitochondrial network
% First remove very small objects
mitoMask = bwareaopen(mitoMask, 5);

% Connect nearby structures with small closing
mitoMask = imclose(mitoMask, strel('disk', 1));

% Preserve network structure with bridge operation
mitoMask = bwmorph(mitoMask, 'bridge');

% Remove small spurs that create jagged appearance
mitoMask = bwmorph(mitoMask, 'spur', 2);

% Final size cleaning - more reasonable size threshold
goodSize = max(5, round(opts.MinCellArea * 0.01)); % 1% of cell area or minimum 5 pixels
mitoMask = bwareaopen(mitoMask, goodSize);

% Final constraints: must be in cytoplasm, not in nuclei
% Add a small buffer around nuclei where mitochondria shouldn't be
nucleiBuffer = imdilate(nucMask, strel('disk', 1));
mitoMask = mitoMask & cytoMask & ~nucleiBuffer;

% Update Lcell after filtering
CC = bwconncomp(cellMask);
Lcell = labelmatrix(CC);

%% Store results
results.Masks = struct( ...
    'Combined'     , cellMask, ...
    'Cytoplasm'    , cytoMask, ...
    'Nuclei'       , nucMask,  ...
    'Mitochondria' , mitoMask, ...
    'LabelMatrix'  , Lcell);
end
