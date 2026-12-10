function O = crcbqcpso_colored(I, P, nRuns)
%CRCBQCPSO_COLORED Best-of-nRuns quadratic chirp search in colored noise.
% I contains the data, PSD, sampling frequency, and coefficient bounds.
% P contains the options passed to crcbpso.

% Restore the caller's RNG state when the function exits.
previousRng = rng;
restoreRng = onCleanup(@() rng(previousRng));

fitnessHandle = @(X) glrtqcsig4pso(X, I);
data = I.dataY(:).';
psd = I.psd(:).';

runTemplate = struct('fitVal', Inf, 'qcCoefs', [], ...
    'estSig', [], 'totalFuncEvals', 0);
allRuns = repmat(runTemplate, 1, nRuns);

for k = 1:nRuns
    rng(5394 + k, 'twister');
    psoOut = crcbpso(fitnessHandle, 3, P);

    [fitVal, qcCoefs, unitChirp] = ...
        glrtqcsig4pso(psoOut.bestLocation(:).', I);

    estAmp = innerprodpsd(data, unitChirp, I.sampFreq, psd);

    allRuns(k).fitVal = fitVal;
    allRuns(k).qcCoefs = qcCoefs;
    allRuns(k).estSig = estAmp * unitChirp;
    allRuns(k).totalFuncEvals = psoOut.totalFuncEvals;
end

[bestFitness, bestRun] = min([allRuns.fitVal]);

O.allRunsOutput = allRuns;
O.bestRun = bestRun;
O.bestFitness = bestFitness;
O.bestSig = allRuns(bestRun).estSig;
O.bestQcCoefs = allRuns(bestRun).qcCoefs;
end