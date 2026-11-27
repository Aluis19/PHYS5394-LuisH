%% 1. Compare samples from rand and randn
nTrials = 10000;
nBins = 40;

% Fix the seed and generator so the histogram results are reproducible.
rng(42, 'twister');

uniformTrials = rand(nTrials, 1);       % Uniform on (0, 1)
gaussianTrials = randn(nTrials, 1);     % Standard normal N(0, 1)

figure('Name', 'Lab Topic 2.1 - Pseudorandom Numbers');
tiledlayout(1, 2);

nexttile;
histogram(uniformTrials, nBins, 'Normalization', 'pdf');
xlabel('Trial value');
ylabel('Probability density');
title('rand: Uniform, 10,000 trials');
grid on;

nexttile;
histogram(gaussianTrials, nBins, 'Normalization', 'pdf');
xlabel('Trial value');
ylabel('Probability density');
title('randn: Standard normal, 10,000 trials');
grid on;

%% 2. Check reproducibility by resetting the same seed
nRepeat = 5000;
repeatSeed = 123;

rng(repeatSeed, 'twister');
gaussianSet1 = randn(nRepeat, 1);

rng(repeatSeed, 'twister');
gaussianSet2 = randn(nRepeat, 1);

sameValues = isequal(gaussianSet1, gaussianSet2);
maxDifference = max(abs(gaussianSet1 - gaussianSet2));

fprintf('Sequences identical (1 = yes, 0 = no): %d\n', sameValues);
fprintf('Maximum absolute difference: %g\n', maxDifference);