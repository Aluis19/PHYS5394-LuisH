% Each row is [number of dimensions, symmetric bound].
% The search interval in every coordinate is [-bound, bound].
cases = [20, 5;
    5, 5;
    20, 2];

results = zeros(size(cases, 1), 5);

for k = 1:size(cases, 1)
    nDim = cases(k, 1);
    bound = cases(k, 2);

    bounds = struct('rmin', -bound * ones(1, nDim), ...
        'rmax',  bound * ones(1, nDim));
    fitness = @(x) crcbpsotestfunc(x, bounds);

    rng(1);
    out = crcbpso(fitness, nDim);
    bestLocation = s2rv(out.bestLocation, bounds);

    results(k, :) = [nDim, bound, out.bestFitness, ...
        norm(bestLocation), out.totalFuncEvals];
end

disp(array2table(results, 'VariableNames', ...
    {'Dimension', 'Bound', 'BestFitness', ...
    'DistanceToOrigin', 'FitnessEvaluations'}));