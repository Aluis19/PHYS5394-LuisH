labRoot = fileparts(mfilename('fullpath'));  % Lab 6 Final
projectRoot = fileparts(labRoot);            % Statistics_Methods

courseRoot = fullfile(projectRoot, 'DATASCIENCE_COURSE-main');
psoFolder = fullfile(projectRoot, 'SDMBIGDAT19-master', ...
    'CODES', 'MatlabCodes');

% Extract PSO into Statistics_Methods if it is still zipped.
if ~isfolder(psoFolder)
    unzip(fullfile(projectRoot, 'SDMBIGDAT19-master.zip'), projectRoot);
end

addpath(labRoot);
addpath(fullfile(courseRoot, 'DETEST'));
addpath(fullfile(courseRoot, 'NOISE'));
addpath(fullfile(courseRoot, 'SIGNALS'));
addpath(psoFolder);

which innerprodpsd
which statgaussnoisegen
which s2rv
which crcbpso

test_glrtqcsig4pso
