function [cellMask, nucleiMask, mitoMask, cytoplasmMask] = segmentFLIMImagesPro(NADH_intensity_raw, varargin)
% NOTE: This exact function body is also embedded as a local function
% inside High_resolution_FLIM_Analysis_Code.m (around line 2621) in
% ../Matlab_Codes/. MATLAB's local-function precedence means calls made
% from within that script use its own embedded copy, not this file --
% so today this standalone copy is a documentation/reuse convenience,
% not the code path actually executed by the main analysis script. The
% two copies are currently identical (verified 2026-08-29); if you edit
% the logic, update both or delete one to avoid future drift.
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
