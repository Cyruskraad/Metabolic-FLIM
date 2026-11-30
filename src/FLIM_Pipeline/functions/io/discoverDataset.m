function dataset = discoverDataset(datasetRoot)
%DISCOVERDATASET Enumerate and validate sample labels for a FLIM dataset.
%
%   DATASET = DISCOVERDATASET(DATASETROOT) lists the sample-label
%   subfolders under <datasetRoot>/NADH and <datasetRoot>/FAD and
%   validates that both channels define the SAME set of labels.
%
%   Neither original script validated NADH/FAD label parity before
%   processing (confirmed gap, ENGINEERING_LOG.md / docx audit section
%   3.1: "neither script validates channel completeness ... before
%   processing"). This function closes that gap: a mismatch is reported
%   clearly, up front, before any image processing begins, rather than
%   surfacing as a confusing error deep inside the main loop.
%
%   Expected layout (see README.md):
%       <datasetRoot>/NADH/<sample-label>/<sample-label>_<token>.tiff
%       <datasetRoot>/FAD/<sample-label>/<sample-label>_<token>.tiff
%
%   Output DATASET fields:
%       root       - datasetRoot
%       nadhDir, fadDir - full paths to the two channel folders
%       labels     - sorted cellstr of sample labels present in BOTH channels
%       labelDirs  - struct array (one per label) with fields
%                    .label, .nadhPath, .fadPath
%
%   See also VALIDATEINPUTDATA, DETECTRESOLUTIONMODE, LOADCHANNELIMAGES.

nadhDir = fullfile(datasetRoot, 'NADH');
fadDir  = fullfile(datasetRoot, 'FAD');

if ~isfolder(datasetRoot)
    error('discoverDataset:RootNotFound', 'Dataset root not found:\n  %s', datasetRoot);
end
if ~isfolder(nadhDir)
    error('discoverDataset:MissingNADH', ...
        'Expected a "NADH" subfolder under the dataset root:\n  %s', nadhDir);
end
if ~isfolder(fadDir)
    error('discoverDataset:MissingFAD', ...
        'Expected a "FAD" subfolder under the dataset root:\n  %s', fadDir);
end

nadhLabels = listSubfolders(nadhDir);
fadLabels  = listSubfolders(fadDir);

if isempty(nadhLabels)
    error('discoverDataset:NoSamples', 'No sample-label subfolders found under:\n  %s', nadhDir);
end

missingFromFAD  = setdiff(nadhLabels, fadLabels);
missingFromNADH = setdiff(fadLabels, nadhLabels);

if ~isempty(missingFromFAD) || ~isempty(missingFromNADH)
    msg = sprintf('NADH and FAD sample-label folders do not match for dataset:\n  %s\n', datasetRoot);
    if ~isempty(missingFromFAD)
        msg = [msg, sprintf('  Present in NADH but missing from FAD: %s\n', strjoin(missingFromFAD, ', '))];
    end
    if ~isempty(missingFromNADH)
        msg = [msg, sprintf('  Present in FAD but missing from NADH: %s\n', strjoin(missingFromNADH, ', '))];
    end
    error('discoverDataset:LabelMismatch', '%s', msg);
end

labels = sort(nadhLabels);

dataset = struct();
dataset.root    = datasetRoot;
dataset.nadhDir = nadhDir;
dataset.fadDir  = fadDir;
dataset.labels  = labels;

n = numel(labels);
labelDirs = repmat(struct('label', '', 'nadhPath', '', 'fadPath', ''), n, 1);
for i = 1:n
    labelDirs(i).label    = labels{i};
    labelDirs(i).nadhPath = fullfile(nadhDir, labels{i});
    labelDirs(i).fadPath  = fullfile(fadDir, labels{i});
end
dataset.labelDirs = labelDirs;

end

function labels = listSubfolders(parentDir)
entries = dir(parentDir);
entries = entries([entries.isdir] & ~startsWith({entries.name}, '.'));
labels  = {entries.name};
end
