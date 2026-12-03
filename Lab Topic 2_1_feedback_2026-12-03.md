# Feedback: Lab Topic 2_1

- Lab specification: `LABS/Lab Topic 2_1.pdf`
- Submission folder: `PHYS5394-LuisH`
- Review date: 2026-12-03
- Review method: Static inspection only; student and instructor code were not executed.

## Overview

The folder contains a MATLAB script for the `rand`/`randn` experiment and a four-page scanned notebook write-up covering the expectation/variance identities, Gaussian-sum derivation, and covariance of independent variables. The script documents the sample sizes and repeatable seed comparison; the written pages show the requested mathematical steps. A useful addition would be a source citation for the pseudorandom-number reading task and clearer cross-referencing between the scan and `RandNum.m`.

## Submission identification and files reviewed

Reviewed `Labs/Lab 3/RandNum.m` and `Labs/Lab 3/Lab3.pdf`. Although the directory is named `Lab 3`, the scanned pages are headed “Lab 2-1” and the script content matches the pseudorandom-number assignment. The PDF has no searchable text layer; all four page images were visually inspected.

## Instructor reference material

None needed. The lab specifies derivations and standard MATLAB functions, not an instructor code template.

## Lab objectives and requirements

| Requirement | Status | Code evidence and feedback |
|---|---|---|
| Derive expectation linearity, the constant-shift and scaling rules, variance scaling, and the variance of a sum (PDF sections “Simple identities Pt. 1”) | Not applicable (written derivation submitted) | `Labs/Lab 3/Lab3.pdf`, pages 1–3, shows the expectation rules and derives the variance-of-a-sum identity using centered variables and covariance. Some steps are compact, but the main algebra is visible. |
| Generate 10,000 values each from `rand` and `randn`, plot histograms, then reset `rng` before two 5,000-value `randn` sets and compare them (PDF section “Pseudo-random numbers”) | Addressed in code | `Labs/Lab 3/RandNum.m` generates both 10,000-value sets, plots normalized histograms, resets the seed before each 5,000-value `randn` draw, and compares the results. The script uses descriptive names and labels the distributions. |
| Show that the sum of two independent Gaussian variables is Gaussian using convolution (PDF section “Sum of Gaussian random variables”) | Not applicable (written derivation submitted) | `Labs/Lab 3/Lab3.pdf`, page 4, starts from the convolution, applies the Fourier-transform product, and gives the Gaussian sum with summed means and variances. The handwritten derivation is readable overall; label the Fourier-transform convention explicitly to make the normalization easier to follow. |
| Prove independent random variables have zero covariance using the joint PDF (PDF section “Simple identities Pt. 1,” covariance) | Not applicable (written derivation submitted) | `Labs/Lab 3/Lab3.pdf`, page 3, factors the joint PDF into the two marginal PDFs and separates the centered expectation terms, obtaining zero covariance. |

## Code correctness and suggested improvements

No obvious syntax or semantic errors were identified in `Labs/Lab 3/RandNum.m` through static inspection. This does not establish runtime or numerical correctness. The scanned derivations were reviewed visually and were not independently reproduced.

## Documentation feedback

### What works well

The script has section headings, uses descriptive variable names, explains the fixed seed, and labels the histogram axes. The handwritten PDF separates the theory tasks and identifies the convolution and independence arguments.

### Suggested improvements

Add a source citation for the online PRNG reading task. Reference `RandNum.m` by filename in the written report, and specify the Fourier-transform convention in the Gaussian-sum derivation.

## Recommended next steps

1. Add the online PRNG source and cross-reference the random-number script in the report.
2. State the Fourier-transform convention in the Gaussian convolution proof.

## Review limitations

Student and instructor code were not executed. The four-page written submission is an image-only scan and was visually inspected. Runtime behavior and numerical outputs were not verified. The folder name differs from the lab number, but the PDF heading and code content support the association.