%% Set 1 — Check the struct interface and plot the AM-FM signal
Fs = 700;                     % Sampling frequency in Hz
duration = 1;                 % Duration in seconds
N = Fs * duration;
dataX = (0:N-1) / Fs;

P = struct('fmModulationIndexRad', 4, ...
    'carrierFrequencyHz', 40, ...
    'modulationFrequencyHz', 5);
snr = 10;

sigOriginal = crcbgenamfmsig(dataX, snr, [4, 40, 5]);
sigStruct = crcbgenamfmsig_struct(dataX, snr, P);

assert(isequal(sigOriginal, sigStruct), ...
    'The vector and struct interfaces produced different samples.');
fprintf('Maximum absolute difference: %.3g\n', ...
    max(abs(sigOriginal - sigStruct)));

% One-sided periodogram with a rectangular window and no zero-padding.
X = fft(sigStruct);
nPositive = floor(N/2);
f = (0:nPositive) * Fs/N;
psd = abs(X(1:nPositive+1)).^2 / (Fs*N);

% Double bins with negative-frequency partners.
% N is even, so DC and Nyquist retain their original weights.
psd(2:end-1) = 2 * psd(2:end-1);

figure;
tiledlayout(2,1);

nexttile;
plot(dataX, sigStruct);
xlabel('Time (s)');
ylabel('Signal amplitude');
title('AM-FM time series at SNR 10');
grid on;

nexttile;
plot(f(2:end), psd(2:end));
xlabel('Frequency (Hz)');
ylabel('PSD (amplitude^2/Hz)');
title('Positive-frequency periodogram');
grid on;

%% Set 2 — Fix the time grid and waveform parameters with a handle
H = @(snrValue) crcbgenamfmsig_struct(dataX, snrValue, P);
snrValues = [10, 12, 15];

figure;
hold on;
for snrValue = snrValues
    sigVec = H(snrValue);
    plot(dataX, sigVec, 'DisplayName', sprintf('SNR %g', snrValue));
    fprintf('Requested SNR %g, signal norm %.12g\n', ...
        snrValue, norm(sigVec));
end
hold off;

xlabel('Time (s)');
ylabel('Signal amplitude');
title('AM-FM waveform at three SNR values');
legend('Location', 'best');
grid on;