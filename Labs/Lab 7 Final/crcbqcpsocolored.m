function O = crcbqcpsocolored(I, P, N)
%CRCBQCPSOCOLORED Fit a quadratic chirp in stationary colored Gaussian noise.
% I supplies the data, time powers, PSD, sample rate, and physical bounds.
% P contains crcbpso options. N is the number of independently seeded runs.

    validateattributes(N, {'numeric'}, {'scalar','integer','positive','finite'});
    savedRng = rng;
    restoreRng = onCleanup(@() rng(savedRng));

    objective = @(X) glrtqcsig4pso(X, I);
    runSeeds = 6000 + (1:N);
    runs = repmat(struct('fitVal', Inf, 'qcCoefs', [], 'estSig', [], ...
        'totalFuncEvals', 0, 'estAmplitude', NaN), 1, N);
    data = I.dataY(:).';
    psd = I.psd(:).';

    for runIdx = 1:N
        rng(runSeeds(runIdx), 'twister');
        result = crcbpso(objective, 3, P);
        [fitness, coefs, template] = glrtqcsig4pso(result.bestLocation(:).', I);
        if ~isfinite(fitness)
            error('crcbqcpsocolored:InvalidSolution', ...
                'Run %d did not return a finite fitness.', runIdx);
        end

        amplitude = innerprodpsd(data, template, I.sampFreq, psd);
        runs(runIdx) = struct('fitVal', fitness, 'qcCoefs', coefs, ...
            'estSig', amplitude*template, 'totalFuncEvals', result.totalFuncEvals, ...
            'estAmplitude', amplitude);
    end

    [O.bestFitness, O.bestRun] = min([runs.fitVal]);
    winner = runs(O.bestRun);
    O.allRunsOutput = runs;
    O.bestSig = winner.estSig;
    O.bestQcCoefs = winner.qcCoefs;
    O.bestAmplitude = winner.estAmplitude;
    O.runSeeds = runSeeds;
    O.twoLogLambda = -O.bestFitness;
end
