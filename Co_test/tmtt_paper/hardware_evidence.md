# FPGA implementation and power evidence

## IV. RFSoC Streaming Architecture

The R4 core accepts two complex Q1.15 command streams in beats of four consecutive sample pairs. Its state stage forms the CM and DM butterflies, quantizes the shared state $q_c=4|u_c|^2$ to Q2.16, and advances the sample history on accepted beats. Three preceding samples and the current sample provide the four taps. The mapped hardware uses the uncentered state $q_c$ and Q4.14 coefficients. Horner intermediates use signed 18-bit arithmetic and the modal sums use signed 32-bit accumulators. The wider-range 18/12 format is evaluated in the integer-arithmetic experiment in Table II. The routed results in Table III use 18/14.

Each modal engine evaluates four third-order main polynomials and two programmable cross-mode terms for one lane. In the folded design, the state pipeline issues the CM operands to four engines, holds the corresponding data and state, and issues the DM operands in the next cycle. The bank tag travels with each beat and the mode selects the coefficient and cross-term addresses. CM results are held until the DM results arrive. The output then forms $w_1=z_c+z_d$ and $w_2=z_c-z_d$ and saturates to Q1.15. Valid/ready backpressure stops the pipeline. Figure 6 shows mode dispatch after the state pipeline, with a single clock throughout the arithmetic core.

The A–D ablation changes state sharing and scheduling independently. A and D compute the DM main state independently and retain $q_c$ for cross-mode terms. Parallel scheduling instantiates eight modal engines at 184.32 MHz with an initiation interval of one cycle. Folding uses four engines at 368.64 MHz with an interval of two cycles. The two configurations both support a nominal throughput of 737.28 million dual-branch sample pairs per second. Each modal engine maps to 52 DSP48E2 slices. Comparing A to C, the state front end saves 12 DSPs and folding saves 208, giving a total reduction of 220 of 448 DSPs (49.11%). Relative to the shared-state parallel core B, C uses 47.71% fewer DSPs.

**Table III. Routed resource use and functional equivalence for four R4 cores at 737.28 MS/s.**

| Core | Main state | Schedule | Clock (MHz) | II (cycles) | State / mode DSP | Total DSP48E2 | LUT | FF | WNS (ns) | Identical RTL peer | PA NMSE (dB) |
|:--:|:--|:--|--:|--:|--:|--:|--:|--:|--:|:--:|--:|
| A | Independent | Parallel | 184.32 | 1 | 32 / 416 | 448 | 13,769 | 11,086 | +0.733 | D | −22.8858 |
| B | Shared | Parallel | 184.32 | 1 | 20 / 416 | 436 | 13,654 | 10,890 | +0.578 | C | −22.8889 |
| C | Shared | Folded | 368.64 | 2 | 20 / 208 | 228 | 8,703 | 9,872 | +0.151 | B | −22.8889 |
| D | Independent | Folded | 368.64 | 2 | 32 / 208 | 240 | 8,853 | 10,496 | +0.088 | A | −22.8858 |

The cores were implemented out of context (OOC) in Vivado 2020.2 for xczu28dr-ffvg1517-2-e, the RFSoC device used by ZCU111. The 0.10-ns clock uncertainty applies to internal paths. External I/O delays are unconstrained. For each pair with the same state representation, the folded and parallel cores produce identical captured RTL words on three historical records of 4096 sample pairs each. The captured shared-state and independent-state outputs differ by up to ten Q1.15 LSBs in this historical test. The NMSE column reports medians from the historical, CW-calibrated PA-model experiment. The current physical-model coefficients use the same hardware interface and are replayed separately in Table IV. [Resource rows](data/hardware_resources.csv) · [Historical audit](../hardware_notes.md)

## V. Throughput-Dependent FPGA Power

The baseline vectorless OOC estimates and workload-specific RTL switching activity interchange format (SAIF) estimates are reported separately in Table IV. The latter replay one held-out OFDM record with the frozen R4 coefficients, compare 2176 complex sample pairs against the fixed-point oracle, and capture 2048 pairs after 128 warm-up pairs. The three matched-throughput comparisons use the same accepted samples and configuration. At 1 MS/s, both cores run at 100 MHz and accept one four-pair beat every 400 cycles. At 368.64 and 737.28 MS/s, B and C use 184.32 and 368.64 MHz, respectively. The intermediate schedule accepts one beat every two clocks in B and four clocks in C. The full-rate schedule accepts one beat every one and two clocks, respectively.

**Table IV. Routed power estimates at matched effective throughputs.**

| Activity source | Rate (MS/s) | Core | Clock (MHz) | Accepted beat interval | Clock / CLB / Signals / DSP (W) | Dynamic (W) | Device static (W) | Dynamic (nJ/pair) |
|:--|--:|:--:|--:|--:|:--|--:|--:|--:|
| Vectorless | 737.28 | A | 184.32 | 1 | 0.091 / 0.197 / 0.296 / 0.553 | 1.137 | 1.095 | 1.542 |
| Vectorless | 737.28 | B | 184.32 | 1 | 0.088 / 0.194 / 0.291 / 0.535 | 1.108 | 1.094 | 1.503 |
| Vectorless | 737.28 | C | 368.64 | 2 | 0.150 / 0.313 / 0.486 / 0.686 | 1.635 | 1.099 | 2.218 |
| Vectorless | 737.28 | D | 368.64 | 2 | 0.160 / 0.321 / 0.512 / 0.708 | 1.701 | 1.100 | 2.307 |
| RTL SAIF | 1.00 | B | 100.00 | 400 | 0.052 / 0.055 / 0.081 / 0.201 | 0.389 | 1.088 | 389.0 |
| RTL SAIF | 1.00 | C | 100.00 | 400 | 0.040 / 0.026 / 0.047 / 0.105 | 0.218 | 1.086 | 218.0 |
| RTL SAIF | 368.64 | B | 184.32 | 2 | 0.099 / 0.165 / 0.234 / 0.440 | 0.937 | 1.093 | 2.542 |
| RTL SAIF | 368.64 | C | 368.64 | 4 | 0.154 / 0.254 / 0.360 / 0.528 | 1.295 | 1.096 | 3.513 |
| RTL SAIF | 368.64 | C* | 184.32 | 2 | 0.079 / 0.177 / 0.245 / 0.308 | 0.809 | 1.092 | 2.195 |
| RTL SAIF | 737.28 | B | 184.32 | 1 | 0.101 / 0.202 / 0.281 / 0.495 | 1.079 | 1.094 | 1.463 |
| RTL SAIF | 737.28 | C | 368.64 | 2 | 0.159 / 0.353 / 0.489 / 0.616 | 1.617 | 1.099 | 2.193 |

Power-component totals can differ by 1 mW due to reporting precision. The directly matched net fractions are 8.42% for B and 12.15% for C and Vivado reports Medium confidence. The tool propagates or estimates activity on the remaining nets. One sample pair consists of the two simultaneous complex branch samples. Its dynamic energy is the dynamic power divided by the effective sample-pair rate. At 1 MS/s, C consumes 43.96% less estimated dynamic power than B. At 368.64 and 737.28 MS/s with the tested doubled-clock schedules, C consumes 38.21% and 49.86% more, respectively. At full rate the largest absolute components of the 0.538-W B-to-C increment are interconnects (0.208 W) and CLB logic (0.151 W). The C* control replays C at 184.32 MHz, the same clock, stimulus, input cadence and 368.64-MS/s rate as B. C* again produces identical RTL words and its 0.809-W estimate is 13.66% lower than B. Internal WNS for C* is +2.863 ns. The three midpoint estimates therefore distinguish clock scheduling from effective sample rate. [Power rows](data/hardware_power.csv) · [Midpoint replay](data/hardware_mid/summary.json) · [Same-clock control](data/hardware_mid_equal_clock/summary.json) · [Endpoint replay](../results/hardware_current.json)

At equal modeled receiver DC power of 110.867 µW, the reference consumes 6.675 W for the PA drains and driver. The optimized trajectory consumes 5.742 W for those terms, yielding a break-even incremental DPD allowance of 0.933 W. Figure 10 adds the dynamic OOC kernel power for each schedule and assumes 40-dB link loss, 40% driver efficiency, and zero additional common power. The equal-amplitude reference is charged zero incremental DPD power. This boundary yields B/C source-power reductions of 8.15%/10.71% at 1 MS/s, −0.06%/−5.42% at 368.64 MS/s, and −2.18%/−10.25% at 737.28 MS/s. The B midpoint is effectively at break-even relative to estimate precision. The same-clock C* schedule gives a 1.86% modeled reduction at the midpoint. All cases use the RF powers of the same normalized capture window to isolate the digital scheduling effect. The 1 and 368.64 MS/s schedules are hypothetical digital service rates for that window. The RF waveform was simulated at 737.28 MS/s. The reported efficiency divides modeled received DC by the modeled transmitter supply. Board-level supply, RF data converters, splitter and rest of the digital chain require separate measurement. [Supply assumptions and common-overhead sensitivity](data/hardware_supply.csv)

## Figure captions

**Fig. 6.** R4 streaming architecture with one four-lane modal engine bank and one shared state stream. (a) The state, operand selection, coefficient bank, and branch reconstruction path. (b) Modal issue order after the state pipeline at 368.64 MHz. [Vector PDF](figures/fig06_streaming_rtl.pdf)

**Fig. 7.** (a) Routed resources for the A–D state-sharing and scheduling ablation on xczu28dr. (b) Routed dynamic power estimated from RTL SAIF for the same B/C stimulus at each matched effective throughput. Stacked categories are Vivado report components. C* is C using B's 184.32-MHz clock. [Vector PDF](figures/fig07_hardware_ablation.pdf)

**Fig. 10.** Modeled source power and received load DC per watt of modeled supply for the same 110.867-µW load. Only kernel dynamic power changes across the compared schedules. The dashed reference represents the equal-amplitude PA and driver operating point with zero incremental DPD charge. C* uses B's 184.32-MHz clock at the midpoint. [Vector PDF](figures/fig10_supply_efficiency.pdf)

## Reproduction

From the paper directory, run the commands below to replay the intermediate activity against the routed checkpoints and regenerate the CSV and vector assets. The rerun checks the frozen stimulus, DCP and coefficient hashes, exact outputs, SAIF capture duration and clock transition count. Old endpoint and A–D artifacts are read in place.

```powershell
python -B scripts/hardware_mid_replay.py
python -B scripts/hardware_mid_replay.py --same-clock
python -B scripts/hardware_figures.py
```

A complete, instrumented ZCU111–OPA–rectifier platform photograph and calibrated RF/rail measurements could not be verified in the supplied project evidence. The repository documents the OOC arithmetic-core implementation and the evidence for its timing and power estimates. The planned integrated prototype figure requires the assembled PA, splitter and rectifier chain, instrumentation, calibration planes, and measured data keyed to the documented conditions. [Hardware scope](../../hardware/README.md)
