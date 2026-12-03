# Feedback: Lab Topic 1_2

- Lab specification: `LABS/Lab Topic 1_2.pdf`
- Submission folder: `PHYS5394-LuisH`
- Review date: 2026-12-03
- Review method: Static inspection only; student and instructor code were not executed.

## Overview

The Lab 2 scripts and report address all three parts: rate comparisons for all eight signals, FIR filtering of the specified three-tone input, and spectrograms for each signal. The report explains important Nyquist and time-frequency limitations, and the code includes checks for filter selectivity and PSD normalization. The main point to confirm is that the handout names MATLAB `fir1` and `spectrogram`, while this submission uses those MATLAB functions as instructed.

## Submission identification and files reviewed

The matching work is in `Labs/Lab 2/`. Reviewed `lab2_signalParameters.m`, `lab2_nyquistComparison.m`, `lab2_filtering.m`, `lab2_report.m`, all eight `testcrcbgen*.m` files, and `lab2_report.pdf`. The report script selects all eight signals and calls the spectrogram sections in the corresponding test scripts; the PDF contains the submitted report material and was not treated as independently reproduced evidence.

## Instructor reference material

- `DATASCIENCE_COURSE/DSP/LowPassFilterDemo.m`: reference FIR design and filtering workflow.
- `DATASCIENCE_COURSE/DSP/SpecgrmQCDemo.m`: reference MATLAB spectrogram call and time-frequency plotting.
- `DATASCIENCE_COURSE/SIGNALS/testcrcbgenqcsig.m`: reference signal-generator interface and FFT conventions.

## Lab objectives and requirements

| Requirement | Status | Code evidence and feedback |
|---|---|---|
| Estimate maximum instantaneous frequencies and compare all signals at Nyquist, 2x Nyquist, and 10x Nyquist (Part 1: “Application of Nyquist theorem”) | Addressed in code | `lab2_signalParameters.m` defines all eight signals and calculates their rates; `lab2_report.m` calls `reportNyquist` for each one, and `lab2_nyquistComparison.m` produces time and Fourier-domain plots. The comments distinguish the instantaneous-frequency approximation from a strict bandwidth guarantee. |
| Generate the 2048-sample, 1024-Hz three-tone input, state the maximum representable frequency, apply three FIR filters, and plot input/output periodograms (Part 2: “Filtering”) | Addressed in code | `lab2_filtering.m` uses the requested frequencies, amplitudes, phases, sample count, and sampling rate. It reports the 512-Hz Nyquist frequency, designs low-, band-, and high-pass filters with `fir1`, applies them, and plots the input and outputs. The script also documents startup transients and verifies its PSD normalization and tone response in code. |
| Generate spectrograms for the coded signals at appropriate sampling rates (Part 3: “Time frequency analysis”) | Addressed in code | Each of the eight `testcrcbgen*.m` files has a spectrogram section, and `lab2_report.m` calls those sections for the eight signal types. The settings and interpretation notes describe the time-frequency resolution tradeoff. |

## Code correctness and suggested improvements

No obvious syntax or semantic errors were identified in the reviewed code through static inspection. This does not establish runtime or numerical correctness. `lab2_nyquistComparison.m` displays a one-sided power spectral density rather than the magnitude spectrum used in the earlier lab; the axes and normalization are labeled, and the handout asks for Fourier-domain plots, so this is a documented analysis choice rather than a clear defect.

## Documentation feedback

### What works well

The report is organized by signal and lab part. It explains sampling rates, the phase-dependent zero-valued Nyquist samples, the AM sidebands, filter delay, startup effects, and the spectrogram time-frequency tradeoff. Function and test-script comments describe parameter meanings and units.

### Suggested improvements

The main report dispatches work by editing script text and evaluating it. A future maintainability improvement would be to move the shared calculations into functions that accept the selected signal as an argument, avoiding text replacement and `eval`. This is optional and is not an unmet lab requirement.

## Recommended next steps

1. Keep the existing comments that distinguish instantaneous-frequency estimates from strict spectral bandwidth.
2. Optionally replace the report script's text substitution and `eval` with ordinary function calls for easier maintenance.

## Review limitations

Student and instructor code were not executed. Runtime behavior, numerical checks, and figures in the submitted PDF were not independently verified. The review is based on static inspection of the listed scripts and report.