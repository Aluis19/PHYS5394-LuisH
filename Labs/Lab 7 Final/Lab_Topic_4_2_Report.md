# Lab Topic 4.2 — Quadratic-Chirp Detection and Estimation in Colored Gaussian Noise

**Author** Luis Alonso Hernández Galván  
**Course** PHYS 5394 — Advanced Statistical Methods for Modern Astronomy  
**Instructor** Prof. Soumya D. Mohanty, University of Texas Rio Grande Valley

## Abstract

This lab implemented a generalized likelihood-ratio test (GLRT) for a quadratic chirp in simulated colored Gaussian noise. The amplitude was maximized analytically at each trial set of phase coefficients, and particle swarm optimization (PSO) searched over the three remaining coefficients. A one-dimensional validation scan recovered the injected initial frequency of 10.00 Hz on the scan grid. The full search used eight PSO runs with 1,000 iterations each on the same SNR-10 data realization. Run 6 returned the best coefficients, $[10.21975511,\ 2.11536179,\ 3.72039624]$, with $2\ln\Lambda=100.94649766$. The reconstructed waveform nearly overlapped the injection over the observation interval, even though the individual coefficients shifted.

## 1. Objective and signal model

The experiment had two stages. First, it tested the PSO fitness function by varying only $a_1$ and holding $a_2$ and $a_3$ at their injected values. Second, it searched jointly over all three coefficients and reconstructed the signal using the best fit across eight independently seeded swarms.

The data vector $\mathbf y$ consisted of 512 real samples. The hypotheses were

$$
H_0:\ \mathbf y=\mathbf n,\qquad
H_1:\ \mathbf y=A\mathbf q_{\mathbf{a}}+\mathbf n.
$$

The raw template and its phase in cycles were

$$
q_{\mathbf{a}}(t)=\sin[2\pi\phi_{\mathbf{a}}(t)],\qquad
\phi_{\mathbf{a}}(t)=a_1t+a_2t^2+a_3t^3.
$$

The instantaneous frequency is the time derivative of phase in cycles,

$$
f_{\mathbf{a}}(t)=a_1+2a_2t+3a_3t^2.
$$

Thus $a_1$ is the initial frequency in Hz, $a_2$ has units Hz/s, and $a_3$ has units Hz/s². The initial frequency slope is $2a_2$. The name *quadratic chirp* refers to the quadratic instantaneous frequency. The phase is cubic and the initial phase is fixed at zero. The amplitude $A$ is a real, signed coefficient and is initially defined relative to the raw template.

## 2. Likelihood and fitness derivation

The noise model is zero-mean Gaussian with the same covariance $C$ under both hypotheses. Define the noise-weighted product and norm by

$$
\langle\mathbf u,\mathbf v\rangle_C=\mathbf u^T C^{-1}\mathbf v,\qquad
\|\mathbf u\|_C^2=\langle\mathbf u,\mathbf u\rangle_C.
$$

The equal covariance gives the Gaussian densities the same normalization constant. Their log ratio reduces to the difference in weighted squared residuals. Expanding the residual gives

$$
\begin{aligned}
\ln\Lambda(A,\mathbf{a})
&=-\tfrac12\bigl[\|\mathbf y-A\mathbf q_{\mathbf{a}}\|_C^2-\|\mathbf y\|_C^2\bigr]\\
&=A\langle\mathbf y,\mathbf q_{\mathbf{a}}\rangle_C
-\tfrac12A^2\|\mathbf q_{\mathbf{a}}\|_C^2.
\end{aligned}
$$

The derivative with respect to $A$ is $\langle\mathbf y,\mathbf q_{\mathbf{a}}\rangle_C-A\|\mathbf q_{\mathbf{a}}\|_C^2$. The second derivative is strictly negative for a nonzero template, so the stationary point is the maximum. Substitution yields

$$
\widehat A_{\rm raw}(\mathbf{a})=
\frac{\langle\mathbf y,\mathbf q_{\mathbf{a}}\rangle_C}{\|\mathbf q_{\mathbf{a}}\|_C^2},
\qquad
2\ln\Lambda_{\rm prof}(\mathbf{a})=
\frac{\langle\mathbf y,\mathbf q_{\mathbf{a}}\rangle_C^2}{\|\mathbf q_{\mathbf{a}}\|_C^2}.
$$

The MATLAB implementation uses the course PSD-weighted DFT inner product, denoted by $\langle\cdot,\cdot\rangle_{\rm PSD}$. The inverse noise PSD downweights frequency bins with higher noise power. Equivalently, in the frequency-domain weighting convention, the data and template can both be weighted by the inverse square root of the noise PSD before correlation. The helper routines supply the DFT scaling and one-sided PSD convention consistently.

For the PSD-unit-norm template $\bar{\mathbf q}_{\mathbf{a}}=\mathbf q_{\mathbf{a}}/\|\mathbf q_{\mathbf{a}}\|_{\rm PSD}$, define the signed matched-filter response $\widehat A_{\rm unit}=\langle\mathbf y,\bar{\mathbf q}_{\mathbf{a}}\rangle_{\rm PSD}$. PSO minimizes

$$
F(\mathbf{a})=-\widehat A_{\rm unit}^2=-2\ln\Lambda_{\rm prof}(\mathbf{a}).
$$

The negative sign converts likelihood maximization into fitness minimization. The reconstruction uses $\widehat{\mathbf s}=\widehat A_{\rm unit}\bar{\mathbf q}_{\widehat{\mathbf{a}}}$. The sign of the response is retained for reconstruction because squaring discards it. The fitted amplitude of approximately 10.047 is measured in PSD-unit-template coordinates. The plotted waveform uses the sample amplitudes after multiplying by the normalized template.

## 3. Simulation and search settings

| Quantity | Setting |
|---|---|
| Sample count and rate | $N=512$, $F_s=512$ Hz |
| Time grid | $t_n=n/F_s$ for $n=0,\ldots,511$, with last sample at 0.998046875 s |
| PSD evaluation grid | $f_k=kF_s/N$ for $k=0,\ldots,256$, including DC and Nyquist |
| Noise simulation | Course function statgaussnoisegen, FIR order 100, Twister seed 5394 |
| Injected phase coefficients | $[10,\ 3,\ 3]$ in Hz, Hz/s, and Hz/s² |
| Injected linear matched-filter SNR | 10 |
| Physical search box | $a_1\in[1,180]$ Hz, $a_2\in[1,10]$ Hz/s, $a_3\in[1,10]$ Hz/s² |
| PSO budget and seeds | Eight serial runs, maxSteps = 1000 per run, Twister seeds 6001–6008 |

The assigned one-sided noise PSD on the DFT grid was

$$
S_n(f)=1+\mathbf 1_{[50,100]}(f)\frac{(f-50)(100-f)}{625}.
$$

The PSD rises from a baseline of 1 to 2 at 75 Hz. The signal generator supplied the chirp shape, and normsig4psd rescaled it so that the injected signal had PSD norm 10. The test and the full search used the same simulation settings and injection seed. The prescribed positive coefficient bounds give a nominal final-frequency range of 6–230 Hz at $t=1$ s. The initial-frequency range is 1–180 Hz since $f_{\mathbf{a}}(0)=a_1$. The injected chirp sweeps from 10 Hz to a nominal 25 Hz at $t=1$ s.

## 4. MATLAB implementation

| File | Role |
|---|---|
| glrtqcsig4pso.m | Accepts an $M\times 3$ matrix of standardized particles and a data structure containing the time stamps, precomputed time powers, PSD, sample rate, and physical bounds. Returns $M$ fitness values and optionally the physical coefficients and sampled PSD-unit-norm templates. |
| test_glrtqcsig4pso.m | Generates the SNR-10 data, checks the objective at two trial points, and scans $a_1$ with the two higher-order terms fixed. |
| crcbqcpsocolored.m | Calls the course solver crcbpso for each seed, decodes the best particle from each run, estimates its signed amplitude, and selects the lowest reevaluated fitness across runs. |
| test_crcbqcpsocolored.m | Generates the lab data, runs the driver, prints the run table and reference fitness, and executes the commands to save a MAT file and export the waveform overlay. |

For a valid particle with standardized coordinates $x_j\in[0,1]$, the objective maps to physical coefficients via $a_j=r_{\min,j}+x_j(r_{\max,j}-r_{\min,j})$. The fitness is initialized to positive infinity so that nonfinite or out-of-bounds candidates cannot win the minimization. The code precomputes $t^2$ and $t^3$ once, evaluates the sinusoid at each valid candidate, and calls normsig4psd and innerprodpsd to score the candidate.

Each PSO run sees the same data and bounds. The driver sets a distinct seed before each run and restores the caller's RNG state when it exits. Each candidate fit comes from the best particle returned by the corresponding run. Its standardized coordinates are decoded with the same objective used during optimization, which also returns the template needed for waveform reconstruction. Other solver settings use the course defaults.

## 5. Fitness validation

The validation script checks the standardized-to-physical round trip, the infinite penalty for a candidate outside the unit cube, the unit PSD norm of the sampled templates, and agreement with the equivalent unnormalized-template objective at two trial points. The MATLAB output reached the final print statements after the assertions. Agreement with the analytical expression was checked through the independent raw-template calculation. A direct comparison against the earlier glrtqcsig.m function was unverified.

The one-dimensional scan covered 1–180 Hz in increments of 0.05 Hz, for 3,581 candidates. The coefficients $a_2$ and $a_3$ were held at 3 Hz/s and 3 Hz/s², respectively.

| Validation quantity | Recorded value |
|---|---:|
| PSD norm of injected signal | 10 |
| Fitness at the injected coefficients | −99.61540174 |
| Location of the scan minimum | 10.00 Hz |
| Fitness at the scan minimum | −99.61540174 |

**Figure 1.** Fitness as a function of $a_1$ with $a_2$ and $a_3$ held fixed. The vertical line indicates the injection, and the marker indicates the minimum on the tested grid. Their coincidence validates the expected behavior of this slice for the recorded noise realization. [Fitness scan](https://chatgpt.com/library?file_id=libfile_e581505f8118819187dd3de441f13032&account_id=personal) · [MATLAB validation output](https://chatgpt.com/library?file_id=libfile_cd970ca38ff48191b2eb6f5e8dd655f3&account_id=personal)

## 6. Full three-parameter search results

Table 1 preserves the precision displayed in the MATLAB run table. The evaluation counts are those reported by the solver and total 281,299 across eight runs.

| Run | Seed | $a_1$ (Hz) | $a_2$ (Hz/s) | $a_3$ (Hz/s²) | PSD-normalized amplitude | Fitness | Evaluations |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 6001 | 10.228 | 2.0851 | 3.745 | 10.047 | −100.94 | 34,959 |
| 2 | 6002 | 10.233 | 2.0693 | 3.7564 | 10.047 | −100.94 | 35,589 |
| 3 | 6003 | 10.238 | 2.0521 | 3.769 | 10.047 | −100.94 | 35,011 |
| 4 | 6004 | 10.211 | 2.1341 | 3.7112 | 10.047 | −100.94 | 35,524 |
| 5 | 6005 | 10.207 | 2.1578 | 3.689 | 10.047 | −100.95 | 35,325 |
| 6 | 6006 | 10.22 | 2.1154 | 3.7204 | 10.047 | −100.95 | 35,088 |
| 7 | 6007 | 10.239 | 2.0562 | 3.7631 | 10.047 | −100.94 | 35,073 |
| 8 | 6008 | 10.196 | 2.2024 | 3.6518 | 10.047 | −100.94 | 34,730 |

Run 6 produced the lowest fitness at the precision used by the MATLAB selection. Runs 5 and 6 have the same displayed fitness to two decimal places. MATLAB printed the winner with the following additional digits.

| Quantity | Recorded value |
|---|---:|
| Winning run and seed | 6, seed 6006 |
| $\widehat a_1$ | 10.21975511 Hz |
| $\widehat a_2$ | 2.11536179 Hz/s |
| $\widehat a_3$ | 3.72039624 Hz/s² |
| Best fitness | −100.94649766 |
| Best $2\ln\Lambda_{\rm prof}$ | 100.94649766 |
| $2\ln\Lambda_{\rm prof}$ evaluated at the injection | 99.61540174 |
| Increase in $2\ln\Lambda_{\rm prof}$ | 1.33109592 |

Both likelihood values use an amplitude fitted to the same data. The reference value fixes the phase coefficients at their injected values. The winning value frees the phase coefficients within the prescribed search box. The observed improvement is consistent with optimizing over noise-perturbed data.

## 7. Waveform reconstruction and interpretation

**Figure 2.** Data, injected signal, and best PSO reconstruction over the recorded interval. The gray trace is the measured simulation data $\mathbf y$, the solid orange trace is the noise-free injection, and the dashed yellow trace is the reconstructed waveform from run 6. The two chirps closely overlap in the plot, with small visible phase differences toward the end. [MATLAB reconstruction figure](https://chatgpt.com/library?file_id=libfile_cc26ff5c84dc81918ffbe3520bb2e4a2&account_id=personal)

Relative to the injection, run 6 shifted $a_1$ by $+0.21975511$ Hz, $a_2$ by $-0.88463821$ Hz/s, and $a_3$ by $+0.72039624$ Hz/s². The shifts have opposite contributions to the phase over much of the record. With time measured in seconds, the fitted phase minus the injected phase is

$$
\Delta\phi(t)=0.21975511t-0.88463821t^2+0.72039624t^3
$$

in cycles. At $t=0.5$ s this is approximately $-0.02123$ cycles ($-0.1334$ rad). At the final sample it is approximately $+0.05432$ cycles ($+0.3413$ rad). The small accumulated phase differences help explain the close waveform agreement despite visible shifts in the fitted coefficients.

The eight swarms found nearby fits with nearly identical displayed fitness for this data realization. Their spread measures sensitivity to the optimizer initialization, since only the PSO seed changed. A study of parameter uncertainty would require variation in the noise realizations or a separate likelihood-based uncertainty calculation. A false-alarm probability would require calibration of the maximized statistic under the noise-only hypothesis using the same search procedure. The finite PSO budget supports the reported best-found fit without certifying the global optimum.

## 8. Conclusion

The one-dimensional validation recovered the injected initial frequency on the prescribed grid. The full PSO search found a higher profiled likelihood on the same noise realization and produced a waveform that visually tracks the injection over the sampled record. The two stages demonstrate how analytic amplitude profiling reduces the numerical search to three phase coefficients and how PSD weighting incorporates the colored-noise model into both detection and reconstruction.

## 9. Reproducibility and source material

The two test scripts run with the four lab files on the MATLAB path, along with the course DETEST, NOISE, and SIGNALS directories and the SDMBIGDAT19 CODES/MatlabCodes directory. The full-search script is written to save Lab_4_2_PSO_results.mat and Lab_4_2_PSO_overlay.png beside the script. The available results are the transcribed MATLAB console output and the overlay screenshot. The MAT file, exported PNG, and MATLAB release for the recorded run were unavailable for inspection. The handout marks an overlay of all eight reconstructions as optional. Figure 2 contains the required three traces.

- [Lab Topic 4_2.pdf — assignment, slides 21–42](https://chatgpt.com/library?file_id=libfile_49337a641bb481918a1fa9f6679d017b&account_id=personal)
- [USER_GUIDE_MATLAB.pdf — course MATLAB PSO interface](https://chatgpt.com/library?file_id=libfile_785917b0f73081919fcd614e913366f9&account_id=personal)
- [glrtqcsig4pso.m](https://chatgpt.com/library?file_id=libfile_ef04b2872ec081919225539feb607187&account_id=personal) · [test_glrtqcsig4pso.m](https://chatgpt.com/library?file_id=libfile_f6f9bb6f9da88191bd61def99c4d1a87&account_id=personal)
- [crcbqcpsocolored.m](https://chatgpt.com/library?file_id=libfile_85cb4e1e2b888191b2c9d6e2dc5750b7&account_id=personal) · [test_crcbqcpsocolored.m](https://chatgpt.com/library?file_id=libfile_95f9b5c0f4e08191bdfb9bd7f509be7c&account_id=personal)
- [PHYS 5394 results log — transcribed run output and figure provenance](https://chatgpt.com/library?file_id=libfile_e62c3dbcbff48191bf0cc654348c8b07&account_id=personal)
