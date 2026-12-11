%% Lab 3.1 Set 2: iLIGO SNR on the whitened DFT grid
clear; clc;
codeDir = fileparts(mfilename('fullpath'));
addpath(fullfile(codeDir,'..','SIGNALS'));
rng(5394,'twister');

targetSNR = 10;
nSamples = 2048;
sampFreq = 1024;
nTrials = 1000;
timeVec = (0:nSamples-1)/sampFreq;
posFreq = (0:nSamples/2)*sampFreq/nSamples;

% Column 2 is the one-sided ASD. Interpolate the PSD and convert to
% the course's two-sided convention. Hold the first tabulated value at DC.
asdTable = load(fullfile(codeDir,'..','NOISE','iLIGOSensitivity.txt'));
queryFreq = min(max(posFreq,asdTable(1,1)),asdTable(end,1));
psdPosFreq = interp1(asdTable(:,1),asdTable(:,2).^2,queryFreq,'linear')/2;
assert(all(isfinite(psdPosFreq) & psdPosFreq>0));
psdFull = [psdPosFreq,psdPosFreq(end-1:-1:2)];

% With MATLAB's FFT, DFT noise variance at bin k is N*Fs*S2(k).
% Apply the same whitening scale to the chirp and simulated data.
chirp = crcbgenqcsig(timeVec,1,[10,3,3]);
noiseScale = sqrt(sampFreq*psdFull);
chirpWhite = fft(chirp)./noiseScale;
chirpWhite = chirpWhite*(targetSNR*sqrt(nSamples)/norm(chirpWhite));
measuredNorm = norm(chirpWhite)/sqrt(nSamples);
assert(abs(measuredNorm-targetSNR)<1e-10);

% For modeled colored noise FFT(w).*noiseScale, division by noiseScale
% returns FFT(w). Generate directly in these whitened coordinates to
% avoid an ill-conditioned IFFT/FFT round trip and loss of the injection.
llrH0 = zeros(nTrials,1);
llrH1 = zeros(nTrials,1);
for trial = 1:nTrials
    noiseWhite0 = fft(randn(1,nSamples));
    noiseWhite1 = fft(randn(1,nSamples));
    dataWhite1 = noiseWhite1 + chirpWhite;
    llrH0(trial) = real(noiseWhite0*chirpWhite')/nSamples;
    llrH1(trial) = real(dataWhite1*chirpWhite')/nSamples;
end

nullStd = std(llrH0);
meanShift = mean(llrH1)-mean(llrH0);
estSNR = meanShift/nullStd;
fprintf('Target SNR %.3f | PSD norm %.3f | empirical SNR %.4f\n', ...
    targetSNR,measuredNorm,estSNR);
fprintf('Null SD %.4f (expected %.1f) | mean shift %.4f (expected %.1f)\n', ...
    nullStd,targetSNR,meanShift,targetSNR^2);
fprintf('PSD dynamic range: %.1f dB\n',10*log10(max(psdFull)/min(psdFull)));

figure('Name','Set 2: iLIGO design PSD');
semilogy(posFreq,psdPosFreq); grid on;
xlabel('Frequency (Hz)'); ylabel('Two-sided PSD (strain^2/Hz)');

figure('Name','Set 2: iLIGO LR statistic');
edges = linspace(min([llrH0;llrH1]),max([llrH0;llrH1]),41);
histogram(llrH0,edges); hold on; histogram(llrH1,edges);
xlabel('PSD-weighted projection'); ylabel('Count');
legend('H_0','H_1'); title(sprintf('Estimated SNR = %.4f',estSNR));
