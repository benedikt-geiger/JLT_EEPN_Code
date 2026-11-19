# Iterative blind timing recovery

## Unambiguous comparison of the three estimators

Run `experiments/compare_timing_recovery_awgn_bandwidth.m` (which calls
`compare_timing_estimators_common_bandwidth.m`) for the simplified
AWGN comparison. It shows exactly two horizontal simulation references, four
simulation curves, and one HIWI prediction:

- CPR reference: phase-based CPR with no timing correction.
- CPR + ideal TR reference: phase and timing known from the simulated LO
  phase, with unrestricted timing bandwidth and the same fine filter.
- Phase-based curve: local linear fit to the known LO phase trajectory.
- Data-aided curve: phase and timing estimated using the true transmit symbols.
- Blind DD curves: BPS initialization, two continuous phase passes, then one
  or two decision-feedback rounds after the initial timing estimate.
- HIWI curve: theoretical untracked timing-spectrum power plus the simulated
  unrestricted TR reference, following HIWI.pdf pp.24-26, Eq.(7) and Fig.8.

All curves now use the same actual ideal timing low-pass cutoff in Hz. Data-aided
and blind estimators both use fixed 450-symbol observation blocks and 15
one-sided correlation lags, centered interpolation, and the same compensation
filter with 120 one-sided taps and 500-symbol blocks. The timing low-pass also acts inside each
blind feedback round. Phase-estimation windows remain fixed. This changes the
sweep definition from the older heuristic symbol-rate/block-length plots;
those old plots and experiments remain available.

The optional `cfg.timing_recovery_cutoff_hz` enables this ideal, noncausal FFT
mask in the public timing-recovery function. Without the field, behavior is
unchanged. Zero cutoff retains DC; Nyquist cutoff is an exact pass-through.
For phase-based recovery, the returned model power includes the residual-slope
projection term when bandwidth limiting is enabled. Discard signal boundaries.

Ensemble theory is the expectation over indefinitely many independent
realizations under the analytical model. A simulation reference uses the
finite simulated signals, the implemented FIR filter, and the moving-error
variance metric. Sampling variability, finite-filter effects, and the model
approximation can all separate them. To keep this plot readable, additional
horizontal ensemble-reference lines are omitted. The HIWI curve is explicitly
anchored to simulated TR, as in HIWI Fig.8, rather than labeled as a pure
ensemble prediction. Its penalty uses the continuous-window projection factor
from HIWI and the equivalent discrete increment-kernel timing PSD, integrated
over temporal frequency. It is not fitted to the CPR endpoint. AWGN is already
in the simulated baseline and is not added a second time.

In the blind curves, the transmit reference is used only once for the global
QAM quadrant ambiguity. It is not used for phase/timing tracking. The receiver
estimates both phase and timing from decisions; it is not a phase-only method.

The common-cutoff AWGN run (three seeds, 13.3 dB input SNR) gives CPR/TR
simulation references of 12.751845/13.079111 dB. At 100 MHz, phase-based,
data-aided, blind DD with one feedback round, and blind DD with two rounds
give approximately 13.079, 13.085, 13.064, and 13.075 dB respectively. The
TR reference is a specific LO-phase-based compensation benchmark, not a
universal upper bound on the finite-sample error-power metric: fitting phase
and timing from received samples can also change the measured AWGN residual.

## Run

Run `experiments/compare_timing_recovery_bandwidth.m` for the full comparison.
It retains legacy data-aided xcorr, blind xcorr, Zero-Crossing and
Mueller-Muller PLLs, the brick-wall oracle, and the original reference filter.
It adds centered data-aided xcorr, iterative blind xcorr, a matched block-average
oracle, and an oracle with the finer compensation filter.

To use the new receiver with an already initialized channel configuration:

```matlab
addpath('configs');
receiver = timing_recovery_preset(cfg, 'terrestrial_iterative');
[corrected, modelPower, fit] = timing_recovery(rx, rxUp, tx, phi, receiver);
```

The preset changes receiver parameters only. It selects
`timing_recovery_blind_algorithm = 'xcorr_iterative'`, BPS with 8 trial angles,
a 500-symbol phase window, a 450-symbol correlation window, 15 one-sided lags,
two initial continuous phase passes, and two further timing/decision rounds.
The compensation filter uses 120 one-sided taps, 500-symbol blocks, and 50%
overlap. It was validated for the Terrestrial configuration: noise-free
16-QAM, 130 GBd, 115 kHz linewidth, CD memory 7308, roll-off 0.01 and span 200.
These are a tested preset, not established optima for other links or SNRs.

The existing default blind algorithm remains `symbolsync`. Existing `xcorr`
and `xcorr_fft` calls retain the original block overwrite behavior. Setting
`timing_recovery_xcorr_alignment = 'center'` explicitly opts those estimators
into interpolation at the observation-window centers. The iterative mode
always uses centered interpolation.

## Algorithm and boundaries

The initial BPS phase selects QAM decisions. Continuous phase re-estimation
uses the original received samples and these decisions, removing the BPS
angular-grid steps. The correlation estimator then estimates timing. Later
rounds use decisions from the timing-corrected output, but estimate phase and
apply compensation to the original received samples again. Filters are not
cascaded across iterations.

The iterative estimator receives neither transmit symbols nor LO phase.
The public wrapper can use `tx` once to select the global QAM quadrant, exactly
as existing blind CPR does. Pass `[]` for `tx` to omit this simulation alignment;
the output then retains a global quadrant ambiguity. `phi` and `rxUp` are unused
by the new mode. `modelPower` is empty, as for the other blind modes.

The new mode rejects filter settings with a nonpositive hop or a guard shorter
than the one-sided tap count, and records too short for a complete block.
`fit.diagnostics.valid_range` identifies the samples written by the filter;
it does not assert that estimator edge transients have settled.
`fit.diagnostics.recommended_discard` gives a conservative feedback-edge margin.
Filter-edge samples remain zero; edge decisions are retained to reproduce the
study exactly. Exclude the edge region when evaluating performance.

## What the comparison means

The bandwidth panel includes legacy data-aided and blind xcorr and the new
iterative blind receiver at symbol rate divided by block length. These curves
are explicitly labeled as heuristic bandwidth placements, not equivalent
brick-wall cutoffs. A separate panel plots observation block length in symbols.
The block oracle averages the true slope
over the same observation windows and interpolates at their centers.

`timing_bandwidth_theory` uses the exact discrete window with CD memory plus one
samples. Its increment kernel determines the raw slope PSD per Hz, including
the nonzero DC bin, without endpoint amplitude calibration. It exposes both
continuous-frequency ensemble theory and an FFT-grid spectral approximation.
The latter includes removal of the record's DC component at zero cutoff;
it is not an exact finite-record covariance calculation.

The comparison stores per-seed simulation powers and paired model powers in
`result.power` and `result.model_power`. Reference-gap intervals use paired
seed ratios. SNR curves pool powers before conversion to dB; approximate 95%
Student-t intervals are computed across independent seed means, not across
overlapping moving windows. The simulation metric remains the existing moving
error variance, which is not exactly the same observable as model mean-square
distortion. A residual paired gap is therefore possible.

All methods in a sweep use the same interior. For large observation blocks,
the runner increases the discard to cover feedback propagation at the edges.
Consequently its full-sweep numbers can differ slightly from the study's fixed
discard. The dedicated study verification below uses the original discard.

For a smaller run, call `run_timing_bandwidth_comparison(cfg, options)` with,
for example, `options.seeds = [101 102]`, `options.blocks = [450 1000]`,
`options.cutoffs = cfg.symbol_rate/cfg.CD_memory*[0.01 0.5 5]`, and
`options.loop_bandwidths = [5e-4 9e-4]`. Set `options.make_plots = false`
for numerical-only evaluation. Results and figures are not saved automatically.
Saved results can be redrawn with `plot_timing_bandwidth_comparison(result)`.

For the same comparison with channel AWGN, run
`experiments/compare_timing_recovery_awgn_legacy.m`. It uses the Terrestrial
preset's 13.3 dB symbol-rate AWGN SNR, three seeds and one million symbols per
seed. The existing generator adds complex noise before LO phase noise, CD
compensation and matched filtering. Its unit-energy receive filter preserves
the intended symbol-rate noise variance. An AWGN-only control measured
13.2995 dB and BER 0.014429 versus theoretical BER 0.014496.

The focused plot spans the CPR-to-TR transition with reference lines measured
on the same noisy realizations. Xcorr uses 450 to 100000-symbol blocks, and
the brick-wall cutoff ranges from 100 kHz to 100 MHz. Receiver parameters are
not retuned for noise. The focused plot shows pooled means; per-seed powers
and confidence intervals remain in `result_awgn`. Use
`plot_timing_bandwidth_comparison(result_awgn)` for the full diagnostic view,
including the sampled PLL settings, or `plot_timing_awgn_bandwidth(result_awgn)`
to redraw the focused comparison.
The three-seed run gives 12.752 dB for CPR and 13.079 dB for the fine TR
oracle. Iterative blind TR reaches 12.763 dB at the longest observation block
and 13.076 dB at 450 symbols. Thus it approaches both reference plateaus in
this AWGN setting, with about 0.32 dB gain across the sampled transition.

For the extension toward the CPR limit, run
`experiments/compare_timing_recovery_low_bandwidth.m`. It uses three seeds,
one million symbols per seed, observation blocks up to 100000 symbols,
brick-wall cutoffs down to 1 kHz and normalized PLL bandwidths down to 1e-6.
The longest observation block is plotted at a heuristic 1.3 MHz. The common
edge discard is 303000 symbols; no results from shorter records are stitched
into this sweep. Both experiments use `configs/timing_bandwidth_config.m`.

Reducing an FFT cutoff below the first nonzero frequency bin retains only DC,
so several low-cutoff points can be identical. This still corrects a constant
timing component. Turning timing correction off is a different operation:
`result.zero_timing_max_error` checks the waveform difference between a zero
timing-slope filter and CPR on the same valid interval. The remaining error
there is numerical. A heuristic xcorr bandwidth and a PLL bandwidth do not
impose the same spectral mask, and their low-bandwidth behavior also depends
on phase-estimation errors and acquisition.

In the three-seed extension, CPR gives 21.998 dB and iterative TR at the
100000-symbol block gives 22.099 dB. Its mean paired gain is 0.101 dB with an
approximate 95% Student-t half-width of 0.131 dB. The FFT DC-only plateau is
21.993 dB. Setting the timing slope to zero instead reproduces the CPR
waveform with a maximum sample difference of 2.54e-10. Legacy blind xcorr
remains below CPR, and the narrow-band PLL results are nonmonotonic with high
seed variability. If a power confidence interval includes zero, its upper SNR
bound is infinite; plotting reports this explicitly rather than substituting
an artificial large finite value.

## Verification

Run `runtests('experiments/TestIterativeTimingRecovery.m')` for thirteen public API
and theory checks. They cover discrete endpoints, the projection-variance
identity, nonzero DC and its finite-grid effect, blind input isolation, global
quadrant equivariance, filter geometry, short records, output boundaries, and
preservation of physical channel settings by the receiver preset, and the
zero-timing-correction limit against CPR.

To repeat the comparison against the external study archive:

```matlab
addpath('experiments');
report = verify_iterative_timing_recovery(studyFolder);
```

Here `studyFolder` is the absolute path of the original `timing_gap_study`
folder containing `results/iterative_blind.mat`. This function reads the saved
configuration and seed list and regenerates the signals through the current
codebase. It does not call the study's estimator implementation or overwrite
its results. It checks both moving error power and direct MSE.

Integration validation reproduced all ten stored seeds (101–105, 201–205)
with exactly zero difference in both metrics. The five first seeds give
25.6107 dB for the integrated receiver versus 22.0126 dB for original blind
xcorr and 25.6284 dB for the fine oracle. The additional five give 25.6086 dB,
22.1801 dB, and 25.6242 dB respectively. These gains include both the estimator
changes and the finer compensation filter.

A separate samplewise check against a snapshot taken immediately before
integration found zero output, phase, and slope differences for phase-based,
data-aided xcorr, blind xcorr, Zero-Crossing, and Mueller-Muller modes on seed
101. The external archive contains that audit and the ten-seed reproduction
table; the codebase does not depend on that archive during normal operation.

The complete integrated comparison also ran successfully: five seeds and 84
method/parameter points per seed. With its common 33000-symbol edge discard,
the 450-symbol iterative receiver gives 25.4525 dB versus 21.9350 dB for legacy
blind xcorr and 25.4722 dB for the fine oracle. This full sweep is distinct
from the exact study reproduction.
