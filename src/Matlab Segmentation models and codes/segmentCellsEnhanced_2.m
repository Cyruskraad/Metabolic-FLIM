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
% Iproc = imnlmfilt(Iproc);
Iproc = rescale(Iproc);
% Iproc = adapthisteq(Iproc,'ClipLimit',0.001,'NumTiles',[4 4]);
Iproc = imadjust(Iproc, stretchlim(Iproc), []);
% Iproc = imadjust(Iproc);

%% 1) Initial segmentation
[cellMask, cytoMask, nucMask] = segmentUnet(Iproc, 'Verbose', opts.Verbose, 'CleanMasks', opts.CleanMasks);

%% 2) CONSERVATIVE Post-cleaning (avoid merging cells)
if opts.CleanMasks
    % CONSERVATIVE cell mask cleaning - avoid operations that merge cells
    cellMask = imfill(cellMask,'holes');
    cellMask = bwareaopen(cellMask, opts.MinCellArea);
    
    % CRITICAL: Use much smaller structuring elements to avoid merging
    % Original used strel('disk', 5) which merges nearby cells
    cellMask = imclose(cellMask, strel('disk', 1)); % REDUCED from 5 to 1
    cellMask = imfill(cellMask,'holes');
    
    % Clean nucleus mask with conservative morphology
    nucMask = imfill(nucMask,'holes');
    nucMask = bwareaopen(nucMask, opts.MinNucleusArea);
    nucMask = imclose(nucMask, strel('disk', 2)); % REDUCED from 4 to 2
    nucMask = imfill(nucMask, 'holes');
    
    % Process each preliminary cell region for multi-nuclei filtering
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

%% 3) WATERSHED-BASED CELL SEPARATION (replaces problematic bwconncomp approach)

% Clean nucleus mask for reliable seeds
nucMask_clean = imfill(nucMask,'holes');
nucMask_clean = bwareaopen(nucMask_clean, opts.MinNucleusArea);

% Get individual nuclei as watershed seeds
nuclei_labeled = bwlabel(nucMask_clean);
num_nuclei = max(nuclei_labeled(:));

if num_nuclei > 0 && any(cellMask(:))
    % Use watershed segmentation to separate touching cells
    
    % 1) Create distance transform of inverted cell mask
    dist_transform = -bwdist(~cellMask);
    
    % 2) Impose minima at nuclei locations to force watershed divisions
    dist_transform = imimposemin(dist_transform, nuclei_labeled > 0);
    
    % 3) Apply watershed segmentation
    watershed_labels = watershed(dist_transform);
    
    % 4) Create final cell labels ensuring each region has a nucleus
    final_cell_labels = zeros(size(cellMask));
    valid_cell_count = 0;
    
    for nuc_id = 1:num_nuclei
        % Find watershed region containing this nucleus
        nuc_pixels = find(nuclei_labeled == nuc_id);
        if ~isempty(nuc_pixels)
            % Get the watershed region for this nucleus
            watershed_region_id = watershed_labels(nuc_pixels(1));
            
            if watershed_region_id > 0
                % Assign this watershed region as a valid cell
                region_mask = (watershed_labels == watershed_region_id) & cellMask;
                
                if sum(region_mask(:)) >= opts.MinCellArea
                    valid_cell_count = valid_cell_count + 1;
                    final_cell_labels(region_mask) = valid_cell_count;
                end
            end
        end
    end
    
    % Update masks based on watershed results
    cellMask = final_cell_labels > 0;
    Lcell = final_cell_labels;
    
    if opts.Verbose
        fprintf('Watershed separation: Found %d nuclei, created %d valid cells\n', ...
                num_nuclei, valid_cell_count);
    end
else
    % Fallback to size filtering only if no nuclei found
    cellMask = bwareaopen(cellMask, opts.MinCellArea);
    CC = bwconncomp(cellMask);
    Lcell = labelmatrix(CC);
    
    if opts.Verbose
        fprintf('No nuclei found, using basic connected components\n');
    end
end

% REMOVE problematic final smoothing that re-merges cells
% cellMask = imclose(cellMask, strel('disk', 2)); % REMOVED - this re-merges separated cells!

% Ensure proper mask relationships after watershed separation
cytoMask = cellMask & ~nucMask;

% Validate that each cell has both nucleus and cytoplasm
validCells = [];
for i = 1:max(Lcell(:))
    currentCellMask = (Lcell == i);
    hasNucleus = any(currentCellMask & nucMask, 'all');
    hasCytoplasm = any(currentCellMask & cytoMask, 'all');
    
    if hasNucleus && hasCytoplasm
        validCells = [validCells, i];
    end
end

% Update masks to only include valid cells
cellMask = ismember(Lcell, validCells);
Lcell_temp = zeros(size(Lcell));
for idx = 1:length(validCells)
    Lcell_temp(Lcell == validCells(idx)) = idx;
end
Lcell = Lcell_temp;

% Update cytoplasm mask
cytoMask = cellMask & ~nucMask;

%% 4) Enhanced mitochondrial network segmentation with refinement
% 4a) Preprocessing for mitochondria detection - less aggressive
Imito = rescale(Iorig);

% Gentle contrast enhancement and noise reduction
Imito = adapthisteq(Imito, 'ClipLimit', 0.003, 'NumTiles', [4 4]);
% Imito = imgaussfilt(Imito, 0.5); % Light Gaussian filter to reduce noise
Imito = imnlmfilt(Imito);
Imito = imadjust(Imito);

% Moderate sharpening
Imito = imsharpen(Imito, 'Amount', 0.8, 'Radius', 1.2, 'Threshold', 0.05);

% 4b) Feature enhancement with fiber metrics
hess = fibermetric(Imito, 'ObjectPolarity', 'bright', 'StructureSensitivity', 0.5);
tophatFeat = imtophat(Imito, strel('disk', 3));
tophatFeat = rescale(tophatFeat);

% Combine features with adjusted weights
mitoFeat = hess * 0.8 + tophatFeat * 0.2; 
mitoFeat = rescale(mitoFeat);

% 4c) Restrict to cytoplasm
mitoFeat = mitoFeat .* cytoMask;

% 4d) Thresholding - slightly more conservative
level = graythresh(mitoFeat(cytoMask));
mitoMask = imbinarize(mitoFeat, level * 0.6);

% 4e) Enhanced multi-step refinement for mitochondrial network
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

%% Store results
results.Masks = struct( ...
    'Combined'     , cellMask, ...
    'Cytoplasm'    , cytoMask, ...
    'Nuclei'       , nucMask,  ...
    'Mitochondria' , mitoMask, ...
    'LabelMatrix'  , Lcell);
end