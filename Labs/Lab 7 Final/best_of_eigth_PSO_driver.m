test

psoOptions = struct('maxSteps', 1000);
O = crcbqcpso_colored(P, psoOptions, 8);

fprintf('Best run: %d of 8\n', O.bestRun);
fprintf('Best fitness: %.8f\n', O.bestFitness);
fprintf('Injected coefficients:  [%.6f %.6f %.6f]\n', trueCoefs);
fprintf('Estimated coefficients: [%.6f %.6f %.6f]\n', O.bestQcCoefs);

figure
plot(dataX, P.dataY, 'Color', [0.65 0.65 0.65])
hold on
plot(dataX, trueSignal, 'b-', 'LineWidth', 1.5)
plot(dataX, O.bestSig, 'r--', 'LineWidth', 1.5)
xlabel('Time (s)')
ylabel('Amplitude')
title('Quadratic chirp recovery with best-of-eight PSO')
legend('Noisy data', 'Injected chirp', 'Best PSO estimate', ...
    'Location', 'best')
grid on