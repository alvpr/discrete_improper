# Discrete improper signaling for SISO superposition coding

> Á. Pendás-Recondo, J. A. López-Fernández and R. González Ayestarán, “Study of SISO Superposition Coding Performance From Improper Discrete Signaling Perspective,” *IEEE Wireless Communications Letters*, vol. 13, no. 3, pp. 884–888, March 2024. DOI [10.1109/LWC.2023.3349170](https://doi.org/10.1109/LWC.2023.3349170).

This MATLAB implementation reproduces Figures 1–4, Tables I–II and the 64-symbol example in Section V-A. The figures closely follow the published plots. The only substantive numerical difference found is in the 64-symbol example [discussed below](#64-symbol-example).

## Run

Open the repository folder in MATLAB. The code uses base MATLAB and was tested with R2025b.

```matlab
reproduce                 % All figures and tables
reproduce(3)              % Only Figure 3 (choose 1 to 4)
reproduce("figures")      % Figures 1–4
reproduce("tables")       % Tables I–II and the 64-symbol example
```

Each command recomputes and overwrites the corresponding files in [results](results/). The supplied PDFs, PNGs, MAT files and CSVs can also be inspected directly. The default is 100,000 Monte Carlo trials per SNR point with fixed seeds. An optional second argument sets the trial count, e.g. `reproduce(4,500000)`.

## Model and parameters

| Approach | User 1 | User 2 |
|---|---|---|
| (a) | QAM | Rotated PAM at κ₂ = 1, with intermediate κ₂ also studied in Table II |
| (b) | QAM | Rotated QAM |
| (c) | PAM | PAM on the orthogonal axis |

[alphabetPair.m](alphabetPair.m) sets p₁ = 1 for the geometry and scales user 2 by √(p₂/p₁). For (a) and (b), it searches 1,000 angles from 0° to 90° for the largest geometric mean of the two user-specific minimum distances. The CSV angle gives the orientation of the first point of user 2 after rotation.

[reproduce.m](reproduce.m) sets the rate experiments. [information.m](information.m) averages the information density over transmitted symbols, unit-variance complex Gaussian noise and, for fading, a known unit-variance Rayleigh channel with complex Gaussian coefficients. It sums over the interfering symbols without successive cancellation. [rateStudy.m](rateStudy.m) integrates the gap to interference-free QAM at p₁ on a Gaussian channel using the trapezoidal rule with 1 dB spacing.

To try another power ratio or SNR range without overwriting the supplied files, run

```matlab
% M, p2/p1, SNR1 in dB, [kappa1 kappa2] rows, trials, seed, include fading
r = rateStudy(16, 0.25, 0:2:30, [0 1; 0 0; 1 1], 100000, 42, true);
plot(r(1).snrDB, r(1).I(:,:,1).')
xlabel('SNR_1 (dB)')
ylabel('Mutual information (bits/channel use)')
legend('User 1','User 2')
```

The same structure is stored in [rates.mat](results/rates.mat). The indices of `I` are user, SNR point and channel (1 Gaussian, 2 Rayleigh). The CSV columns `L1G`, `L2G`, `L1R` and `L2R` are integrated losses. Each `SE_` column estimates the Monte Carlo standard error of one loss. Rows in the same experiment share a reference curve.

## Comparison with the paper

### [Figure 1](results/Fig1.pdf) · Broadcast channel

The diagram redraws the two-user signal model with the same superposition, channel gains and receiver noises. There is no simulation in this figure.

### [Figure 2](results/Fig2.pdf) · Decision regions

The 16 sums of QPSK and rotated 4-PAM at p₂ = 0.5p₁ give the same constellation geometry as in the paper. The selected PAM angle is 26.58°. [drawFigure.m](drawFigure.m) groups nearest-point cells by the intended symbol of user 1.

### [Figure 3](results/Fig3.pdf) · Mutual information

For M = 16 and p₂ = 0.1p₁, the five discrete-input curves each differ from the published points by less than 0.004 bits/channel use on average in absolute value over 0–30 dB. The two analytical Gaussian curves agree to plotting precision. They use aligned Gaussian pseudovariances. The discrete PAM inputs in (c) occupy orthogonal axes.

### [Figure 4](results/Fig4.pdf) · Symbol error rate

With M = 4 and equal powers, [symbolErrors.m](symbolErrors.m) finds the nearest superposition point and counts only errors in the intended symbol, as in (2). The vertical axis is log₁₀(SER). [Fig4.mat](results/Fig4.mat) contains linear probabilities and error counts.

The published curves for (b) coincide at all 16 points. The two users have equal expected SER by symmetry. Here each receiver has its own noise samples, so the estimates can separate slightly. The small differences across the plot are consistent with Monte Carlo variation.

### [Table I](results/TableI.csv) and [Table II](results/TableII.csv)

Table I uses 0–20 dB for M = 4 and 0–30 dB for M = 16 in both channels. Table II varies κ₂ at equal powers with M = 4. Across both tables, all integrated losses are within 0.09 of the published values, consistent with Monte Carlo variation and rounding.

### 64-symbol example

Section V-A reports the following Gaussian-channel losses for M = 64, p₂ = 0.1p₁ and 0–35 dB. Each pair is (L₁,G, L₂,G).

| Approach | Paper | [Reproduction](results/Example64.csv) |
|---|---:|---:|
| (a) | (22.5, 113.7) | (22.54, 112.80) |
| (b) | (51.4, 107.7) | (51.13, 106.56) |
| (c) | (44.1, 89.9) | (41.89, 90.21) |

A check follows from the chain rule. With identical Gaussian channel laws, we can use a common observation Y to write

`I₁ − I₂ = I(X₁; Y | X₂) − I(X₂; Y | X₁).`

In (a), the first conditional rate is the QAM reference. The second is the interference-free PAM rate of user 2, which is also its rate in (c) by orthogonality. Integrating gives **L₂,G(a) − L₁,G(a) = L₂,G(c)**.

The paper gives 113.7 − 22.5 = 91.2 versus 89.9. Here the comparison is 90.26 versus 90.21 using the displayed values. Independent numerical integration of the two scalar PAM channels gives approximately (41.99, 90.25) for (c). The precise cause of the published difference is unknown, although it is probably due to not enough realizations during Monte Carlo runs for that specific case. The ordering by loss remains unchanged for both users.
