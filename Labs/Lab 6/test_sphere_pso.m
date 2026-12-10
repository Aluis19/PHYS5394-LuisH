%% Sphere benchmark — iteration budget and best-of-M runs
D = 30;
params = struct('rmin', -100 * ones(1,D), ...
    'rmax',  100 * ones(1,D));
fitness = @(x) sphereFitness(x, params);

stepBudgets = [500, 2000];
runCounts = [1, 5];

results = zeros(numel(stepBudgets) * numel(runCounts), 6);
bestLocations = zeros(size(results, 1), D);
row = 0;

for maxSteps = stepBudgets
    psoParams = struct('maxSteps', maxSteps);
    runs = cell(1, max(runCounts));

    for runIdx = 1:numel(runs)
        rng(runIdx, 'twister');
        runs{runIdx} = crcbpso(fitness, D, psoParams);
    end

    for M = runCounts
        selectedRuns = [runs{1:M}];
        [bestFitness, winner] = min([selectedRuns.bestFitness]);

        xBest = s2rv(selectedRuns(winner).bestLocation, params);
        totalEvals = sum([selectedRuns.totalFuncEvals]);

        row = row + 1;
        bestLocations(row, :) = xBest;
        results(row, :) = [maxSteps, M, winner, bestFitness, ...
            norm(xBest), totalEvals];
    end
end

summary = array2table(results, 'VariableNames', ...
    {'MaxSteps', 'M', 'BestRun', 'BestFitness', ...
    'DistanceToOrigin', 'TotalFitnessEvaluations'});
disp(summary)

[~, bestRow] = min(summary.BestFitness);
fprintf('Overall best fitness: %.6e\n', summary.BestFitness(bestRow));
disp('Overall best minimizer in physical coordinates:')
disp(bestLocations(bestRow, :))