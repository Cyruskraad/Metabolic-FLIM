function addPipelinePaths()
%ADDPIPELINEPATHS Add functions/ to the MATLAB path for test execution.
%
%   ADDPIPELINEPATHS() adds the pipeline root plus functions/ directory
%   (and all its subfolders) to the MATLAB path, relative to this file's own
%   location, so that test files can call pipeline functions without
%   requiring the user to manually configure the path first. Called from
%   each test class's TestClassSetup method.
%
%   See also RUN_FLIM_ANALYSIS.

testsDir = fileparts(mfilename('fullpath'));
pipelineDir = fileparts(testsDir);
addpath(pipelineDir);
addpath(genpath(fullfile(pipelineDir, 'functions')));

end
