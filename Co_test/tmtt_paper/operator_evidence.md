# Operator evidence for Sections III and V

## Shared coordinates and arithmetic boundary

The modal commands $c=(u_1+u_2)/2$ and $d=(u_1-u_2)/2$ obey $q_c+q_d=1$ for outphasing commands with $|u_1|=|u_2|=1/2$, where $q_c=4|c|^2$ and $q_d=4|d|^2$. For each four-tap modal main path the substitution $q_d=1-q_c$ induces a Pascal coefficient transform. The entries are $P_{jk}=(-1)^j\binom{k}{j}$ for $j\leq k$ and zero otherwise, when the input and output coefficient vectors are in ascending degree order. Two substitutions restore the original polynomial, so $P^2=I$. This identity concerns the command basis prior to the nonlinear mapping. The actual PA drives can differ in both envelope and phase.

The deployed R4 instance has four taps and a degree-three main polynomial per mode. Two zero-delay cross-mode slots per output multiply the opposite modal signal by $1$ and $q_c^3$. Thus the fitted model uses $2[4(3+1)+2]=36$ independent complex coefficients. Its current configuration uses $q_c$ and the original unsigned shared-state arithmetic. An alternate implementation may evaluate the main polynomial using $q_c=\alpha+\beta\xi$, with transformed coefficients $a'_j=\sum_{k=j}^K a_k\binom{k}{j}\alpha^{k-j}\beta^j$. Keeping the two cross-mode slots in $q_c$ preserves the original family and retains 36 stored coefficients. Expanding the cubic cross-mode polynomial into all powers of $\xi$ would store 40 complex numbers under the same 36-parameter constraint. The additional two coefficients per output obey relationships imposed by the original cubic. On the frozen training set, projecting each opposite-mode $q_c^3$ feature onto its $(1,\xi^3)$ counterpart yields relative feature residuals of 79.4% and 34.4% for CM and DM. The sparse cross-feature set must account for the change of variable. [Affine coordinate evidence](data/operator_coordinates.csv)

Figure 5(a)–(b) uses the 8,192 frozen direct-learning command samples and keeps the original cross-mode columns fixed. For cubic main polynomials, changing from $q_c$ to $\xi=2q_c-1$ increases the cubic monomial RMS from 0.201 to 0.541. After column RMS scaling, $\kappa_2$ decreases from 263.7 to 31.3 for the CM design, while it increases from 97.7 to 105.9 for DM. The maximum real or imaginary coefficient component decreases from 5.924 to 0.850 when the main coefficients are converted with the cross terms retained. The maximum floating-point drive difference across training and all three test records is $1.91\times10^{-15}$. A signed 18-bit state with 16 fractional bits can form the alternate coordinate as $\xi_{\mathrm{word}}=2q_{c,\mathrm{word}}-65536$. A separate stagewise integer software replay of this alternative gives median output NMSE of −24.769 dB versus −24.776 dB for the original $q_c$ evaluation at 18/14, with a maximum I/Q difference of eight LSBs. The changes in condition number and coefficient span are distinct from integer-output error. [Condition numbers](data/operator_conditioning.csv) · [Affine integer replay](data/operator_affine_integer.csv)

## Table I. Model complexity and linearization accuracy

Each entry is a median across three independent held-out records. The archived public-SCS dataset uses a 2.58-GHz load-modulated behavioral PA with dissipative memory, a fixed 10 W peak target, and a 20 MHz periodic 64-QAM multicarrier excitation at 737.28 MS/s. Its worst-side ACPR integrates one period by FFT over adjacent 20 MHz bands. The current cold-OPA dataset uses three 4,096-sample QPSK-OFDM records with a 20 W full-scale target definition and 737.28 MS/s. Its worst-side ACPR comes from a continuous-window Welch estimate with adjacent bands of 20.88 MHz. The source PA models, reference allocations, waveform protocols, and numerical ACPR estimators differ between panels. NMSE uses the fixed complex target in each protocol.

| Protocol | Model | Active complex coefficients | Output NMSE (dB) | Worst-side ACPR (dBc) |
|---|---|---:|---:|---:|
| Archived public SCS | Fixed calibration | 0 | −13.929 | −26.100 |
| Archived public SCS | Full $2\times2$ FIR, one tap | 4 | −17.109 | −24.439 |
| Archived public SCS | R0 | 32 | −8.416 | −14.115 |
| Archived public SCS | R2 | 34 | −28.585 | −36.248 |
| Archived public SCS | R4 | 36 | **−28.669** | **−36.251** |
| Archived public SCS | R6 budget, four active cross terms | 36 | −28.669 | −36.251 |
| Archived public SCS | Full CM/DM | 64 | −28.683 | −36.306 |
| Archived public SCS | Cross-memory | 112 | −29.226 | −36.461 |
| Current cold OPA | Uncorrected equal-amplitude drive | 0 | −7.152 | −17.544 |
| Current cold OPA | Full $2\times2$ FIR, one tap | 4 | −16.334 | −18.631 |
| Current cold OPA | One-tap R4 dictionary | 12 | −24.839 | −20.007 |
| Current cold OPA | R0 | 32 | −22.118 | −19.516 |
| Current cold OPA | R2 | 34 | −22.463 | −19.704 |
| Current cold OPA | R4 | 36 | **−24.776** | **−20.011** |
| Current cold OPA | Full CM/DM | 64 | −27.163 | −20.139 |

Under the archived public-SCS protocol, R4 uses 43.75% fewer complex coefficients than full CM/DM and trails the latter by 0.014 dB in output NMSE. The R0 dictionary lacks a cross-mode linear term that the full FIR includes. The R2 dictionary restores that direction, and the R4 dictionary introduces a cubic cross-mode term. The R6 budget selects the same four active cross terms under the archived validation rule. The cold-OPA benchmark yields a 2.387 dB NMSE difference between R4 and full CM/DM. The one-tap R4 dictionary reaches almost the same accuracy as four-tap R4 in that quasi-static model. Together these results motivate R4 as a complexity choice, with the attainable accuracy depending on the PA and the reference trajectory. [Tabulated data with min–max intervals](data/operator_model_comparison.csv) · [Archived raw comparison](../../1015/conditioning/input_snapshot/experiment2/comparison.json) · [Current test metrics](../results/test_metrics.csv)

**Fig. 5.** Coordinate conditioning and complexity. (a) RMS magnitude of sampled monomials in the frozen training commands. (b) Two-norm condition number of the column-RMS-scaled design with four taps, varying main degree, and fixed cross-mode columns. (c) Output NMSE and (d) worst-side ACPR for the archived public-SCS behavioral benchmark. Markers show medians and error bars span the three independent records. The R6 budget coincides with R4 and is omitted from panels (c) and (d). [Vector PDF](figures/fig05_operator_conditioning.pdf)

## Table II. Stagewise R4 fixed-point replay

The format column gives total coefficient bits / fractional bits. For 18/12 the signed coefficients and Horner gains cover $[-32,32-2^{-12}]$. For 18/14 they cover $[-8,8-2^{-14}]$. With the original state, the archived public-SCS fit reaches an absolute real or imaginary coefficient component of 27.943942 and has 18 of 72 components outside the 18/14 range. Its 18/12 and 20/14 results are stagewise integer simulations. The archived CW calibration fit is a distinct coefficient set evaluated on the same underlying wideband behavioral test waveforms. CW designates null calibration. The current cold-OPA fit at 18/14 is supported by a separate B/C RTL replay using the deployed coefficient bank. The entries below are software PA-output evaluations across three records. [Precision data and counters](data/operator_fixed_precision.csv) · [Archived integer records](../../1015/conditioning/integer_bridge_results.json) · [Current per-seed counters](../results/fixed_point.csv)

| Protocol | Format | Floating NMSE (dB) | Fixed NMSE (dB) | Fixed minus float (dB) | Horner / cross feature / accumulator / output events |
|---|---:|---:|---:|---:|---:|
| Archived public SCS | 18/12 | −28.669 | −28.559 | +0.110 | 0 / 0 / 0 / 0 |
| Archived public SCS | 20/14 | −28.669 | −28.566 | +0.103 | 0 / 0 / 0 / 0 |
| Archived CW calibration | 18/14 | −22.876 | −22.889 | −0.013 | 0 / 0 / 0 / 0 |
| Current cold OPA | 12/8 | −24.776 | −23.867 | +0.909 | 0 / 0 / 0 / 0 |
| Current cold OPA | 14/10 | −24.776 | −24.515 | +0.262 | 0 / 0 / 0 / 0 |
| Current cold OPA | 18/12 | −24.776 | −24.731 | +0.045 | 0 / 0 / 0 / 0 |
| Current cold OPA | 18/14 | −24.776 | −24.776 | +0.001 | 0 / 0 / 0 / 0 |
| Current cold OPA | 20/14 | −24.776 | −24.776 | +0.001 | 0 / 0 / 0 / 0 |

The archived CW integer summary records one upper state clamp, separately from the saturation and overflow events in Table II. In the current replay, B and C agree word for word with shared state, and A and D agree word for word with independent state. An algebraic conversion between $q_d$ and $q_c$ is exact over real arithmetic. Mixed architectures can produce different output words after input and state quantization. [Current integer equality and precision counters](../results/fixed_point.csv) · [Routed replay evidence](../results/hardware_current.json)

## Reproduction

From `Co_test`, run `python -B tmtt_paper/scripts/operator_study.py`. The script verifies the archived distribution medians from per-record values, evaluates both affine representations on the original R4 training and test records, establishes that the $q_c$ integer implementation produces the same words as the original, and writes five CSVs and the two Fig. 5 exports. [Script](scripts/operator_study.py) · [SHA-256 of inputs](data/operator_source_sha256.json)
