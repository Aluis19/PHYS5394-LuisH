# Feedback: Lab Topic 3_1

- Lab specification: `LABS/Lab Topic 3_1.pdf`
- Submission folder: `PHYS5394-LuisH`
- Review date: 2026-12-07
- Review method: Static inspection only; student and instructor code were not executed.

## Overview

I did not locate a Lab Topic 3_1 submission (ROC/WUN + Sets 1–4) in the reviewed files. The only “Lab 3” content found appears to be pseudorandom-number work (consistent with Lab Topic 2_1 content), not the detection/estimation tasks in Lab Topic 3_1.

If the Lab Topic 3_1 work exists under a different path or naming convention, adding a short README pointing to the entry-point scripts would make it easy to review.

## Submission identification and files reviewed

The folder was searched recursively for files matching Lab Topic 3_1 keywords (ROC, WUN, SNRcalcMod, GLRT, significance, Lab Topic 3_1, lab3_1, data1.txt/data2.txt/data3.txt, etc.).

The following file was found under a `Lab 3` directory, but it appears to address pseudorandom-number tasks rather than Lab Topic 3_1:

- `Labs/Lab 3/RandNum.m`

No files corresponding to the Lab Topic 3_1 deliverables were identified.

## Instructor reference material

The following instructor files were consulted to interpret the expected Lab Topic 3_1 deliverables:

- `DATASCIENCE_COURSE/DETEST/roc_demo.mlx`
- `DATASCIENCE_COURSE/DETEST/SNRcalc.m`
- `DATASCIENCE_COURSE/DETEST/GLRTcalc.m`

## Lab objectives and requirements

| Requirement | Status | Code evidence and feedback |
|---|---|---|
| ROC curve: implement DC-signal LR test in WUN, plot ROC curves for two signal values, and submit analytic LR derivation in a PDF note (PDF “ROC curve”, page 2) | Not found | No `roc_demo_wun.*` (or equivalent) and no LR-derivation PDF note were located. |
| Set 1: `SNRcalcMod1.m` using an assigned earlier-lab signal, keeping original noise generation, plus time series / periodogram / spectrogram plots (PDF “Tasks: Set 1”, page 5) | Not found | No `SNRcalcMod1.m` (or equivalent) was located. |
| Set 2: `SNRcalcMod2.m` using assigned signal and initial-LIGO sensitivity PSD with `interp1` (PDF “Tasks: Set 2”, page 6) | Not found | No `SNRcalcMod2.m` (or equivalent) was located. |
| Set 3: write `glrtqcsig.m` (quadratic chirp GLRT with unknown amplitude) (PDF “Tasks: Set 3”, page 7) | Not found | No `glrtqcsig.m` was located. |
| Set 4: compute GLRT for `data1.txt`, `data2.txt`, `data3.txt`, then estimate significance via many H0 trials and increase M until stabilization (PDF “Tasks: Set 4”, page 8) | Not found | No provided-data GLRT + significance estimation script was located. |

## Code correctness and suggested improvements

Because the required Lab Topic 3_1 deliverables were not located, code correctness for those tasks could not be assessed.

Suggested improvement: place Lab Topic 3_1 materials under a clearly named folder (e.g., `Lab3_1/` or `Labs/Lab Topic 3_1/`) and add a short README listing the entry-point scripts for ROC + Sets 1–4.

## Documentation feedback

### Suggested improvements

- Add a short README mapping Lab Topic 3_1 requirements to filenames and expected outputs.

## Recommended next steps

1. Add the ROC/WUN script(s) and the LR-derivation PDF note.
2. Add Set 1–4 scripts (`SNRcalcMod1.m`, `SNRcalcMod2.m`, `glrtqcsig.m`, and a significance-estimation script).
3. Include a short README identifying what to run for each task set.

## Review limitations

Student and instructor code were not executed, and runtime behavior / numerical outputs were not verified.

No submission clearly corresponding to `LABS/Lab Topic 3_1.pdf` was identified in the reviewed files.

