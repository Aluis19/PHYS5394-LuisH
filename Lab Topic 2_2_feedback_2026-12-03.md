# Feedback: Lab Topic 2_2

- Lab specification: `LABS/Lab Topic 2_2.pdf`
- Submission folder: `PHYS5394-LuisH`
- Review date: 2026-12-03
- Review method: Static inspection only; student and instructor code were not executed.

## Overview

The submission includes scripts and detailed reports for all three lab parts: colored Gaussian noise, whitening the provided data, and initial-LIGO noise simulation. The reports explain PSD conventions, Welch estimates, filter design, and limitations of the visual and numerical comparisons. The Part 3 report explicitly says simulation outputs and plots are not yet included, so its conclusions remain a plan for expected behavior rather than a documented comparison of generated results.

## Submission identification and files reviewed

Reviewed `Labs/Lab 4/lab4_part1.m`, `Labs/Lab 4/lab4_part2.m`, `Labs/Lab 4/lab4_part3.m`, `Labs/Lab 4/statgaussnoisegen.m`, `Labs/Lab 4/testData.txt`, `Labs/Lab 4/iLIGOSensitivity.txt`, and `Labs/Lab 4/Lab_Topic_2_2_Part_1_Report.md`, `Lab_Topic_2_2_Part_2_Report.md`, and `Lab_Topic_2_2_Part_3_Report.md`. The lab code is grouped under `Labs/Lab 4/`; the filenames and report contents identify the three Lab Topic 2_2 parts.

## Instructor reference material

- `DATASCIENCE_COURSE/NOISE/colGaussNoiseDemo.m`: colored-noise example and Welch estimation workflow.
- `DATASCIENCE_COURSE/NOISE/statgaussnoisegen.m`: reference generator and its two-sided PSD convention.

## Lab objectives and requirements

| Requirement | Status | Code evidence and feedback |
|---|---|---|
| Generate colored Gaussian noise, estimate and compare PSDs at different record lengths, inspect time-series structure, and check the histogram (PDF section “Colored Gaussian Noise”) | Addressed in code | `lab4_part1.m` generates 1x/2x/4x records with fixed Welch settings and plots PSD comparisons, time series, and a histogram. The accompanying Part 1 report explains two-sided versus one-sided PSD conventions and why more Welch averages reduce estimate fluctuations. |
| Estimate PSD from signal-free `testData.txt`, design a whitening filter, whiten the data, and compare time series and spectrograms (PDF section “Tasks”) | Addressed in code | `lab4_part2.m` isolates the interval before 5 seconds, estimates a Welch PSD, designs an inverse-square-root-PSD FIR filter, applies it, and compares time series and spectrograms. The report explains boundary handling, noise-only validation, and the time-frequency interpretation. |
| Simulate initial-LIGO noise from `iLIGOSensitivity.txt`, estimate its PSD, and compare it with the modified target (PDF section “Simulating LIGO noise”) | Partially addressed | `lab4_part3.m` prepares the sensitivity curve, modifies it outside 50–700 Hz, converts the ASD to a two-sided PSD, generates strain noise, and contains PSD/ASD comparison plots and variance diagnostics. However, `Lab_Topic_2_2_Part_3_Report.md` states that the numerical output and plots have not yet been included. Include the generated comparison and discuss how well the simulation follows the target before drawing a result. |

## Code correctness and suggested improvements

No obvious syntax or semantic errors were identified in the reviewed MATLAB scripts through static inspection. This does not establish runtime or numerical correctness. For Part 3, the script contains the comparison logic, but the report itself notes that its generated results are not included; this is a reporting gap rather than a confirmed code failure.

## Documentation feedback

### What works well

The three reports are organized by part and explain units, PSD conventions, Welch settings, transient removal, and the limitations of whitening and finite-length PSD estimates. Part 2 clearly distinguishes noise-only validation from signal-containing data.

### Suggested improvements

Add the Part 3 output figures and a concise interpretation of the actual target-versus-estimated PSD and variance diagnostics. A brief top-level README could link the three part scripts and reports.

## Recommended next steps

1. Include the generated Part 3 PSD/ASD comparisons and discuss observed agreement with the target.
2. Keep the PSD convention and signal-free interval assumptions explicit in future revisions.
3. Add a short index linking the three scripts and their reports.

## Review limitations

Student and instructor code were not executed. Runtime behavior, numerical outputs, and plots were not independently verified. The Part 3 report explicitly lacks generated output; other conclusions are based on static inspection of source and documentation.