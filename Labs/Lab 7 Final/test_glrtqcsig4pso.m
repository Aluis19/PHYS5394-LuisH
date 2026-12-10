% Lab Topic 4.2, slide 29. The course DETEST and NOISE directories and
% Add course DETEST, NOISE, and SIGNALS, plus
rng(5394, 'twister');

nSamples = 512;
sampFreq = 512;
dataX = (0:nSamples-1)/sampFreq;
posFreq = (0:floor(nSamples/2))*sampFreq/nSamples;
noisePSD = @(f) (f>=50 & f<=100).*(f-50).*(100-f)/625 + 1;
psd = noisePSD(posFreq);
trueCoefs = [10, 3, 3];
targetSNR = 10;

% FIR order 100 follows the course GLRTcalc example.
noise = statgaussnoisegen(nSamples, [posFreq(:), psd(:)], 100, sampFreq);
rawChirp = crcbgenqcsig(dataX, 1, trueCoefs);
trueSignal = normsig4psd(rawChirp, sampFreq, psd, targetSNR);
P = struct('dataY', noise + trueSignal, 'dataX', dataX, ...
    'dataXSq', dataX.^2, 'dataXCb', dataX.^3, ...
    'sampFreq', sampFreq, 'psd', psd, ...
    'rmin', [1, 1, 1], 'rmax', [180, 10, 10]);

% Check the same physical candidate via the original chirp generator
% and the profiled statistic in its unnormalized-template form.
trialCoefs = [trueCoefs; 10.4, 2.8, 3.2];
Xtrial = (trialCoefs - P.rmin)./(P.rmax - P.rmin);
[Ftrial, Rtrial, Strial] = glrtqcsig4pso(Xtrial, P);
assert(norm(Rtrial - trialCoefs, 'fro') < 1e-12);
invalidFitness = glrtqcsig4pso([-0.1, 0.5, 0.5], P);
assert(invalidFitness == Inf);

for row = 1:size(trialCoefs,1)
    rawTemplate = crcbgenqcsig(dataX, 1, trialCoefs(row,:));
    numerator = innerprodpsd(P.dataY, rawTemplate, sampFreq, psd);
    denominator = innerprodpsd(rawTemplate, rawTemplate, sampFreq, psd);
    expectedFitness = -numerator^2/denominator;
    assert(abs(Ftrial(row)-expectedFitness) < 1e-10*max(1,abs(expectedFitness)));
    assert(abs(innerprodpsd(Strial(row,:), Strial(row,:), sampFreq, psd)-1) < 1e-10);
end

fprintf('Injected SNR: %.12g\n', ...
    sqrt(innerprodpsd(trueSignal, trueSignal, sampFreq, psd)));
fprintf('Fitness at true coefficients: %.8f\n', Ftrial(1));

% Scan a1 while holding a2 and a3 at the injected values.
deltaA1 = 0.05;
A = (P.rmin(1):deltaA1:P.rmax(1)).';
scanCoefs = [A, repmat(trueCoefs(2:3), numel(A), 1)];
Xscan = (scanCoefs - P.rmin)./(P.rmax - P.rmin);
Fscan = glrtqcsig4pso(Xscan, P);
[bestScanFitness, idx] = min(Fscan);
fprintf('Scan minimum: a1 = %.2f Hz, fitness = %.8f\n', A(idx), bestScanFitness);

figure
plot(A, Fscan, 'DisplayName', 'Fitness')
hold on
xline(trueCoefs(1), '--', 'DisplayName', 'Injected a_1');
plot(A(idx), bestScanFitness, 'o', 'DisplayName', 'Scan minimum')
xlabel('a_1 (Hz)')
ylabel('Negative squared matched-filter response')
title('Quadratic-chirp fitness slice in colored Gaussian noise')
legend('Location','best')
grid on
