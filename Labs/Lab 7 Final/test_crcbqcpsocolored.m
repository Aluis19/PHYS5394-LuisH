% Lab Topic 4.2, slides 30–42. Run with the course and PSO paths on MATLAB's path.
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

psoOptions = struct('maxSteps', 1000);
O = crcbqcpsocolored(P, psoOptions, 8);
runs = O.allRunsOutput;
coefficients = vertcat(runs.qcCoefs);
runTable = table((1:numel(runs)).', O.runSeeds(:), coefficients(:,1), ...
    coefficients(:,2), coefficients(:,3), [runs.estAmplitude].', ...
    [runs.fitVal].', [runs.totalFuncEvals].', 'VariableNames', ...
    {'Run','Seed','a1_Hz','a2_HzPerS','a3_HzPerS2','Amplitude','Fitness','Evals'});
disp(runTable)
fprintf('Winning run: %d\n', O.bestRun);
fprintf('Best coefficients: [%.8f %.8f %.8f]\n', O.bestQcCoefs);
fprintf('Best fitness: %.8f | 2 log Lambda: %.8f\n', ...
    O.bestFitness, O.twoLogLambda);

% Compare with the injected coefficients on the same noise realization.
xTrue = (trueCoefs-P.rmin)./(P.rmax-P.rmin);
fitnessAtTruth = glrtqcsig4pso(xTrue, P);
fprintf('Fitness at injected coefficients: %.8f\n', fitnessAtTruth);
matlabVersion = version;

fig = figure;
plot(dataX, P.dataY, 'Color', [0.65 0.65 0.65], 'DisplayName', 'Data')
hold on
plot(dataX, trueSignal, 'LineWidth', 1.5, 'DisplayName', 'Injected chirp')
plot(dataX, O.bestSig, '--', 'LineWidth', 1.5, 'DisplayName', 'Best PSO estimate')
xlabel('Time (s)')
ylabel('Amplitude')
title('Quadratic-chirp reconstruction in colored Gaussian noise')
legend('Location','best')
grid on

outputDir = fileparts(mfilename('fullpath'));
save(fullfile(outputDir, 'Lab_4_2_PSO_results.mat'), 'O', 'runTable', ...
    'P', 'psoOptions', 'noise', 'trueCoefs', 'trueSignal', 'targetSNR', ...
    'fitnessAtTruth', 'matlabVersion');
exportgraphics(fig, fullfile(outputDir, 'Lab_4_2_PSO_overlay.png'), 'Resolution', 200);
