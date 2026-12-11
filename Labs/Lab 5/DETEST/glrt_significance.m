%% Set 4: fixed-template GLRT and noise-only significance
clear; clc;
codeDir = fileparts(mfilename('fullpath'));
addpath(codeDir,fullfile(codeDir,'..','SIGNALS'),fullfile(codeDir,'..','NOISE'));
rng(5394,'twister');
Fs = 1024;
coefs = [10,3,3];
fileNames = {'data1.txt','data2.txt','data3.txt'};
firstData = load(fullfile(codeDir,fileNames{1}));
n = numel(firstData);
assert(mod(n,2)==0,'This data set uses an even sample count.');
t = (0:n-1)/Fs;
f = (0:n/2)*Fs/n;
psd = (f>=100 & f<=300).*(f-100).*(300-f)/10000 + 1;

observed = zeros(1,3);
projection = zeros(1,3);
for k = 1:numel(fileNames)
    y = load(fullfile(codeDir,fileNames{k}));
    [observed(k),projection(k),qbar] = glrtqcsig(y,t,psd,coefs);
end

% Express the fixed-template inner product as y times a real weight column.
psdFull = [psd,psd(end-1:-1:2)];
weights = ifft(fft(qbar)./psdFull,'symmetric').'/Fs;
assert(abs(firstData(:).'*weights-projection(1))<1e-10);

% Same FIR and zero initial conditions as statgaussnoisegen.
% Push the FIR through the linear projection using its transpose.
% Each row of whiteNoise below represents one complete noise realization.
b = fir2(100,f(:)/(Fs/2),sqrt(psd(:)));
b = b(:).';
nullWeights = sqrt(Fs)*flipud(filter(b,1,flipud(weights)));
probe = randn(1,n);
direct = sqrt(Fs)*fftfilt(b,probe);
assert(abs(probe*nullWeights-innerprodpsd(direct,qbar,Fs,psd))<1e-10);

% The projection is Gaussian with variance norm(nullWeights)^2 for this
% finite-record FIR generator. This tail is a benchmark for Monte Carlo.
nullVariance = sum(nullWeights.^2);
pExactFIR = erfc(sqrt(observed/(2*nullVariance)));
disp(table(fileNames(:),projection(:),observed(:),pExactFIR(:), ...
    'VariableNames',{'File','Projection','GLRT','FIR_GaussianTail'}));

checkpoints = [1000,10000,100000,1000000];
batchSize = 512;
counts = zeros(size(observed));
estimates = zeros(numel(checkpoints),numel(observed));
nDone = 0;
for c = 1:numel(checkpoints)
    M = checkpoints(c);
    while nDone < M
        nBatch = min(batchSize,M-nDone);
        whiteNoise = randn(nBatch,n);
        nullStats = (whiteNoise*nullWeights).^2;
        counts = counts + sum(nullStats >= observed,1);
        nDone = nDone + nBatch;
    end
    estimates(c,:) = counts/M;
    fprintf('\nM = %d\n',M);
    for k = 1:numel(fileNames)
        p = estimates(c,k);
        if counts(k)==0
            fprintf('%s: 0 exceedances, 95%% upper bound %.4g\n', ...
                fileNames{k},-expm1(log(0.05)/M));
        else
            fprintf('%s: %d exceedances, p = %.6g, MC SE = %.3g\n', ...
                fileNames{k},counts(k),p,sqrt(p*(1-p)/M));
        end
    end
end
figure;
semilogx(checkpoints,estimates,'o-'); grid on;
xlabel('Number of null realizations'); ylabel('Estimated tail probability');
legend(fileNames,'Location','best');
title('Set 4: cumulative Monte Carlo significance');
