# OPA modeling, equal-output trajectory, and cold-PA linearization

## Suggested Section II text

The two device overdrives are modeled as clipped cosines

$$
i_{0,i}(\theta)=g_i(h_i)[b_i+a_i\cos(\theta+\phi_i)]_+,\qquad
a_i=\kappa_i |w_i|,\qquad
g_i(h_i)=\frac{g_{m,i}}{1+\beta_i h_i/P_{\mathrm{ref}}}.
$$

Here, $b_1=0.1$ V and $b_2=-4.2$ V, $\kappa_1=16.0$ V and $\kappa_2=24.295$ V, $g_{m,1}=0.235$ S and $g_{m,2}=0.245$ S, and the drain supply is $V_{\mathrm{DD}}=28$ V. Under the default input reference, $P_{\mathrm{in},i}=1\,\mathrm{W}\,(|w_i|/w_{\mathrm{ref}})^2$, with $w_{\mathrm{ref}}=1/\sqrt 2$. The conduction half-angle for $a_i>0$ is $\alpha_i=\cos^{-1}[\operatorname{clip}(-b_i/a_i,-1,1)]$. At zero drive, it is $\pi$ for the AB main device and zero for the C auxiliary device. The resulting class-C onset is $|w_2|=0.17288$, or 59.77 mW at the auxiliary RF input port. This follows from the gate-overdrive model. The loaded PA can induce a voltage at the auxiliary port while its drain current is zero.

Eliminating the loaded third port of the combiner gives

$$
Y_{\mathrm{red}}=Y_{bb}-Y_{bo}(Y_{oo}+Y_L)^{-1}Y_{ob},\qquad
v_o=-(Y_{oo}+Y_L)^{-1}Y_{ob}v_b.
$$

The device drain waveform incorporates the knee factor, $i_{d,i}(\theta)=i_{0,i}(\theta)\tanh[(V_{\mathrm{DD}}+\operatorname{Re}\{v_{b,i}e^{j\theta}\})/V_{k,i}]$, where $V_{k,1}=3.0$ V and $V_{k,2}=3.2$ V. With the combiner current orientation in the model, $J_i=-2\langle i_{d,i}(\theta)e^{-j\theta}\rangle_\theta$. The complex peak voltage $v_b$ is obtained by solving $Y_{\mathrm{red}}v_b-J(v_b)=0$. The branch mean drain current is $I_{\mathrm{DC},i}=\langle i_{d,i}\rangle_\theta$, so the same carrier-period current produces both RF and DC observables. For $R_L=50$ Ω, $y_{\mathrm{PA}}=v_o/\sqrt{2R_L}$ and $P_{\mathrm{DC}}=V_{\mathrm{DD}}(I_{\mathrm{DC},1}+I_{\mathrm{DC},2})$. Branch dissipation is $P_{\mathrm{diss},i}=V_{\mathrm{DD}}I_{\mathrm{DC},i}-\tfrac12\operatorname{Re}\{v_{b,i}J_i^*\}$.

For the single-carrier envelope representation, the continuous minimum drain voltage is $V_{\mathrm{DD}}-|v_{b,i}|$. The operational filter checks both drain minima, the branch dissipations, conservation across the combiner, and the nonlinear solve residual. The offline trajectory imposes $P_{\mathrm{in},i}\le1$ W and a 0.45-V drain margin. At 1 W per branch, $+40^\circ$ gives 27.892 W of output and 65.03% DE. The $-40^\circ$ solution has a negative drain minimum of $-3.143$ V and is outside the model's operational range. On 105 scalar audit points the batch solver and the original solver differ by at most $5.19\times10^{-12}$ W in output power. The agreement checks the solver on the specified model. The device and combiner parameters require separate measurements for a hardware prediction. [Model audit](../model_audit.md) · [Numerical audit](../results/opa_audit.json)

For a block of samples, efficiencies are computed as ratios of accumulated powers. In particular, $\mathrm{DE}=100\langle P_{\mathrm{out}}\rangle/\langle P_{\mathrm{DC}}\rangle$ and $\mathrm{PAE}=100(\langle P_{\mathrm{out}}\rangle-\langle P_{\mathrm{in},1}+P_{\mathrm{in},2}\rangle)/\langle P_{\mathrm{DC}}\rangle$. The model fixes $h=0$ in the primary waveform experiment. For a sensitivity test, we closed $h_i=\langle P_{\mathrm{diss},i}(w,h)\rangle$ separately for each held-out record and each fixed coefficient set. This corresponds to a periodically repeated 5.556-µs record in the limit of a much slower thermal state and uses the model's $\beta_i=0.06$ and $P_{\mathrm{ref}}=25$ W. For the mixed-mode R4, equilibrium states were 1.857–1.974 W in the main branch and 0.1107–0.1559 W in the auxiliary branch. Holding the drives fixed, the equilibrium reduced mean RF output by 0.356–0.406% and DE by 0.048–0.060 percentage points. The matched-record equal-amplitude fit lost 0.533–0.554% in mean RF and 0.102–0.108 percentage points in DE under the same modeled closure. The sensitivity contains no fitted thermal resistance, temperature, or time constant, and does not provide a prediction of device transient memory. [Slow-state numerical results](data/rf_thermal_slow_state.csv)

**Fig. 2.** (a) Coupled AB/C Chireix envelope model with an optional slow-state feedback path. (b) Conduction half-angles and loaded mean drain currents at equal drive and $\phi_1-\phi_2=+40^\circ$. (c) Cold-state DE versus output back-off relative to the common 20-W design reference. The symmetric and asymmetric equal-amplitude cases use the same AB/C device model and $+40^\circ$ drive phase. The auxiliary-off curve retains the asymmetric network and ends at the largest feasible single-branch output on the sweep. All curves respect the 0.45-V drain-headroom constraint. [PDF](figures/fig02_forward_model.pdf) · [Conduction data](data/rf_conduction.csv) · [Back-off data](data/rf_obo.csv)

## Suggested Section III cross-reference

At fixed $h$ and a regular operating point, the complex-output equation removes two real degrees of freedom from the two complex drives. By phase equivariance, the common drive phase can be selected after the search to set the output phase. The remaining equal-power problem is a scalar constraint on the two magnitudes and the signed relative phase. We select feasible candidates by drain DC at the required output, optionally adding $(P_{\mathrm{in},1}+P_{\mathrm{in},2})/\eta_{\mathrm{drv}}$ when driver supply is part of the objective. A smooth trajectory chosen on calibration samples supplies the supervised drive targets for the FPGA fit. The 10-point constrained multistart sweep characterizes candidate values under the same physical model and has no global certificate. At 8 W, the equal-amplitude +40° drive consumes 17.054 W of DC for 46.91% DE. The lowest-DC candidate at +107.484° consumes 12.606 W for 63.46% DE and has a 0.452-V minimum drain voltage. The 4.448-W difference reflects the specific equal-output feasible pair shown. [Equal-output point data](data/rf_equal_output_points.csv) · [Original multistart sweep](../results/pointwise_reference.csv)

**Fig. 3.** (a) Offline reference-drive selection and supervised identification of the frozen online operator. (b), (c) Drain DC and RF power contours on two distinct signed-phase slices of the asymmetric combiner. The circle denotes the equal-drive 8-W solution. The diamond denotes the lowest-drain-DC multistart candidate at the same output. Gray denotes cells excluded by physical checks or the 0.45-V drain-headroom criterion. The markers are independently evaluated continuous operating points on their respective slices. [PDF](figures/fig03_trajectory.pdf) · [Contour maps](data/rf_contour_maps.npz)

## Suggested Section V cross-reference

We evaluated the equal-drive baseline, a fitted $2\times2$ FIR, floating-point R4, 18/14 fixed-point R4 with Q1.15 input and output, and a floating-point full CM/DM model with the same cold OPA, fixed target $s[n]=\sqrt{20}\,x[n]$, and three held-out records (8101–8103). The unpredistorted equal-drive pair uses constant complex branch gains anchored by the +40° equal-drive inverse at full scale. The fitted models use the same optimized drive targets and frozen coefficients from the mixed reference. The four rectangular OFDM symbols per record carry 28 active QPSK tones at a sample rate of 737.28 MS/s with a 1,024-point FFT. The complex waveform NMSE uses the specified target without output gain or phase fitting. 

| Method | Median output NMSE (dB) | Median worse-side Welch ACPR (dBc) |
|---|---:|---:|
| Unpredistorted equal-drive | −7.152 | −17.544 |
| $2\times2$ FIR, floating point | −16.334 | −18.631 |
| R4, floating point | −24.776 | −20.011 |
| R4, 18/14 fixed point | −24.776 | −20.014 |
| Full CM/DM, floating point | −27.163 | −20.139 |

The spectra are Welch averages with 1,024-sample Hann windows, 512-sample overlap, and the original inter-symbol transitions. The in-band set is $|k|\le14$ and the two adjacent bands are $15\le|k|\le43$, or 20.88 MHz per integration band. The plotted spectra are normalized by each method's aggregate integrated in-band power. The ideal OFDM curve uses the same processing and makes the waveform leakage floor visible. The ACPR values above are the median of the per-record worse sides. They are specific to the unwindowed rectangular waveform and current OPA experiment, while archived design-sweep ACPR numbers use a different PA/model and measurement configuration. [Cold replay per record](data/rf_cold_linearization.csv) · [Waveforms](data/rf_held_out_waveforms.npz) · [Spectral density](data/rf_psd.csv)

**Fig. 8.** (a) AM/AM and (b) AM/PM for a subsample of held-out record 8101 under the cold asymmetric OPA. AM/PM is $\arg(y_{\mathrm{PA}}s^*)$, shown for $|s|\ge0.1\,\sqrt{\mathrm W}$. (c) Welch power spectral density for the same methods over three held-out records, referenced to the integrated in-band power for each method. Shading identifies the adjacent integration bands. The ideal waveform underwent the same spectral analysis. [PDF](figures/fig08_linearization.pdf)

## Reproduction

From the manuscript directory run

    python -B scripts/rf_figures.py

The script reads the OPA solver, measurement conventions, frozen coefficient files, and held-out input records from Co_test. It writes the three two-column vector PDFs, 600-dpi PNGs, and figure data listed above.
