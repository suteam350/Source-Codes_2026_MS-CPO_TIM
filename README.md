# MS-CPO: core MATLAB implementation and measured datasets

This repository accompanies the paper:

> J. Lin, X. Huo, B. Lv, Y. Li, Z. Lin, and S. Su, "MS-CPO: A Physics-Guided
> Multi-Strategy Crested Porcupine Optimizer for Multi-Target Magnetic
> Localization," *IEEE Transactions on Instrumentation and Measurement*, 2026,
> DOI: [10.1109/TIM.2026.3764625](https://doi.org/10.1109/TIM.2026.3764625).

It is the **minimal code-and-data release** for the proposed MS-CPO method.
It contains the optimizer, the utilities needed to run it on the measured
problem, all 40 measured configurations used in the paper, and a demo that
runs the optimizer on the measured configurations.

## Scope of this release

Included:

- the proposed `MSCPO3.m` optimizer;
- data loading for the 25-sensor, 75-channel measurements and reference poses;
- the three-dipole forward model, objective, assignment, and error scoring;
- 40 measured field snapshots, their reference poses, and sensor coordinates;
- a demo that runs MS-CPO on all 40 configurations with the paper's full
  optimization budget, checks a known reference result, and prints a summary.

Not included:

- baseline optimizer implementations, ablation variants, convergence, LM,
  noise-sweep, timing, and other benchmark scripts;
- paper tables or figures, archived per-run results, and plotting code;
- the unused 53 measurements, simulation generator, or simulated datasets.

Consequently, these files provide the core algorithm and measured data; they
are not a one-click reproduction of every table and figure in the paper.

## Requirements and quick start

Tested with MATLAB R2024b. The demo uses only MATLAB base functionality and
does not require any toolbox.

From a terminal in this directory:

```text
matlab -batch "run_demo"
```

By default the demo loads and runs all 40 configurations once each, scores
every estimate, checks the first run of configuration 1 against the reference
result, and prints a summary:

```text
MS-CPO on configuration 1/40 (label 100114), repetition 1:
  success = 1, fMin = 2.102390480e-05, Ep = 2.155132 mm, Eo = 1.417767 deg, time = ...
Reference checks passed.
...
=== Summary: 40 configurations, 1 run(s) each ===
  configurations loaded: 40/40
  successful runs: ...
  mean Ep (successful runs): ... mm, mean Eo: ... deg
  total time: ... s (median per run: ... s)
```

To repeat all 40 configurations `k` times, use `run_demo('all', k)`. For a
timing run on configuration 1 only, call `run_demo(k)` (or
`run_demo('first', k)`), which runs configuration 1 `k` times and reports the
median elapsed time:

```matlab
run_demo('all', 2)   % all 40 configurations, 2 repetitions each
run_demo(50)         % configuration 1 only, 50 repetitions (timing)
```

The demo applies the paper's random-state rule before each algorithm call:
`rng(rep); rng(rep*1000 + 1, 'twister')`. The assertions on repetition 1 use
tolerances so that accidental changes to the protocol, data loading, or
objective are caught while allowing minor floating-point differences across
releases and hardware.

Elapsed time depends on the machine and on its current load and is reported
for information only. The first call in a fresh MATLAB session also includes
MATLAB's one-time parsing/compilation cost. The stage-1 time reported in the
paper for MS-CPO (about 0.18 s) is a median over 50 warmed repetitions on each
of the 40 configurations, measured in a separate timing run with `tic`/`toc`
around the algorithm call after discarding one warm-up repetition; it is not
the time of a single cold call such as the one printed by `run_demo`. In the
archived accuracy run (40 configurations x 250 repetitions), the first call on
configuration 1 took 0.52 s and the median over all runs was 0.25 s on the
machine used for the paper (Intel i5-11320H, 16 GB RAM, Windows 11,
MATLAB R2024b, 4 compute threads).

The optimization is stochastic. Use the same random-state rule for each
repetition if you compare a run against the paper's protocol.

## Algorithm and scoring summary

- **Problem:** three magnetic dipoles observed by 25 three-axis sensors.
  The 19-D parameter vector is
  `[x1 y1 z1 mx1 my1 mz1, x2 y2 z2 mx2 my2 mz2, x3 y3 z3 mx3 my3 mz3, B_T]`,
  with positions in metres, magnetic moment vectors in their original reference
  scale, and a shared `B_T` in tesla.
- **Objective:** L2 norm of all 75 field residuals in tesla. The forward model
  normalizes each magnetic moment vector to unit length.
- **Assignment:** exhaustive `3!` matching between the three estimates and the
  three reference targets, followed by the two-pass scoring rule in
  `score_solution.m`.
- **Success criterion:** every target must satisfy `|dx| < 15 mm`,
  `|dy| < 15 mm`, and `|dz| < 10 mm`. A run succeeds only if all three targets
  pass.
- **Error summary:** `Ep` is the mean Euclidean position error over the three
  targets in millimetres; `Eo` is the mean angle between estimated and
  reference magnetic directions in degrees.
- **MS-CPO design:** a CPO-adapted global search is combined with Cauchy
  directed differential evolution (CDDE), centroid refraction and polarity
  escape (CRPE), and adaptive manifold block search (AMBS) with population-
  diversity-aware adaptive steps. `MSCPO3.m` is self-contained; its required
  helpers are local functions in the same file.

## Repository layout

```text
.
├── run_demo.m
├── src/
│   ├── mscpo/
│   │   └── MSCPO3.m
│   └── core/
│       ├── mscpo_paths.m
│       ├── default_problem.m
│       ├── load_ground_truth.m
│       ├── load_measurement.m
│       ├── build_objective.m
│       ├── score_solution.m
│       └── orientation_error_deg.m
├── data/
│   ├── README.md
│   ├── ground_truth.csv
│   ├── sensor_positions.csv
│   └── measurements/
│       └── data_once_<label>.txt          # 40 measured configurations
├── CITATION.cff
├── THIRD_PARTY_NOTICES.md
├── LICENSE

```

`data/README.md` documents the measurement format, 50-row batch-averaging
protocol, reference poses, sensor coordinates, and the 40 configuration
labels.

## Data and results

The `data/` directory contains every measured configuration used in the
hardware experiments reported in the paper: 40 snapshots of 300 samples across
75 channels each, the 40 reference poses, and the 25 sensor coordinates.
`load_measurement.m` averages each channel in 50-row batches and converts
microtesla to tesla. The objective normalizes reference and estimated moment
vectors before comparing magnetic directions.

The numerical experiment outputs are not stored here. Each run of
`MSCPO3` returns `fMin`, `bestX`, the objective-value curve, and elapsed time;
`run_demo.m` shows how to evaluate and score an estimate.

## License, citation, and attribution

If you use this code, data, or algorithm, please cite the paper above; citation
metadata are provided in `CITATION.cff`.

- Original MS-CPO code and modifications by the paper authors are released
  under the MIT License (see `LICENSE`), subject to the third-party rights
  described in `THIRD_PARTY_NOTICES.md`.
- The measured datasets in `data/` are released under CC BY 4.0. When using
  them, cite the paper above.
- MS-CPO adapts the global-search and initialization structure of the
  Crested Porcupine Optimizer (CPO). The original CPO paper and attribution
  information are recorded in `THIRD_PARTY_NOTICES.md`.

No standalone CPO or other baseline source files are included in this
release.
