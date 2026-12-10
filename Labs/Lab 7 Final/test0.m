unzip('DATASCIENCE_COURSE-main.zip');

courseRoot = fullfile(pwd, 'DATASCIENCE_COURSE-main');

addpath(fullfile(courseRoot, 'DETEST'));
addpath(fullfile(courseRoot, 'NOISE'));
addpath(fullfile(courseRoot, 'SIGNALS'));

which innerprodpsd
which normsig4psd
which statgaussnoisegen
which crcbgenqcsig