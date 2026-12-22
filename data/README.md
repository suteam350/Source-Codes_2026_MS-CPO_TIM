# Data description

This directory contains the measured magnetic-field snapshots and reference
poses of the 40 three-target configurations used in the hardware experiments
of the paper.

## Files

| File | Description |
|---|---|
| `measurements/data_once_<label>.txt` | Raw 75-channel snapshot of one configuration (40 files) |
| `ground_truth.csv` | Reference pose of the three magnets in each configuration |
| `sensor_positions.csv` | Calibrated 3-D position of the 25 sensors (metres) |

Labels of the 40 configurations, in the same order as the paper:

```
1001 1002 1003 1004 1005 1006 1007 1008
601 602 603 604 605 606 607 608
801 802 803 804 805 806 807 808
531 532 533 534 535 536 537 538
731 732 733 734 735 736 737 738
```

Each label is `<height><index>`: the height is the common target height `Z`
of that configuration in millimetres (53, 60, 73, 80 or 100), and the index
runs from 1 to 8 within each height group in the paper's configuration order.
The original acquisition labels and the new labels are related as follows:

| Original | New | Original | New | Original | New | Original | New |
|---|---|---|---|---|---|---|---|
| `100114` | `1001` | `10011` | `1002` | `10091` | `1003` | `1007` | `1004` |
| `1008` | `1005` | `10071` | `1006` | `1001015` | `1007` | `10072` | `1008` |
| `605` | `601` | `607` | `602` | `608` | `603` | `609` | `604` |
| `6106` | `605` | `611` | `606` | `612` | `607` | `613` | `608` |
| `80821` | `801` | `8072` | `802` | `8084` | `803` | `8018` | `804` |
| `8075` | `805` | `813` | `806` | `80831` | `807` | `815` | `808` |
| `536` | `531` | `5381` | `532` | `534` | `533` | `539` | `534` |
| `5310` | `535` | `5311` | `536` | `53132` | `537` | `531` | `538` |
| `74113` | `731` | `742` | `732` | `739` | `733` | `74124` | `734` |
| `740` | `735` | `7411` | `736` | `74116` | `737` | `74117` | `738` |

Only the labels and file names were changed; the measurement contents are
byte-identical to the original acquisitions.

## Measurement file format

Each `data_once_<label>.txt` is a comma-separated text file:

- column 1: timestamp `HH:MM:SS.mmm` (not used by the localization code);
- columns 2-76: 75 magnetic-field components in microtesla, interleaved per
  sensor: `[s1_Bx, s1_By, s1_Bz, s2_Bx, ..., s25_Bz]`;
- each channel is sampled 300 times.

The field values are measured with 25 LIS3MDL three-axis magnetometers on a
5 x 5 grid (about 51 mm pitch). During acquisition the static environmental
and geomagnetic background was measured and subtracted; the saved 75-channel
vectors are already background-subtracted. The vectors are converted from
microtesla to tesla and aligned to the global axes using the calibrated
sensor orientation (see the paper, Section IV).

Averaging protocol (`src/core/load_measurement.m`): rows are grouped into
batches of 50; if the number of rows is not a multiple of 50 the tail is
zero-padded, channels are averaged within each batch, and batch means are
averaged. This reproduces the processing used for the reported results.

## Ground truth format

`ground_truth.csv` has one row per configuration:

```
label, x1_m, y1_m, z1_m, mx1, my1, mz1, x2_m, y2_m, z2_m, mx2, my2, mz2, x3_m, y3_m, z3_m, mx3, my3, mz3
```

Positions are in metres. Moment vectors are reference directions: most are
axis-aligned unit vectors, and all are normalized before scoring. The 40
configurations satisfy:

- target positions `X, Y` in `[-60, 60]` mm, stratified heights
  `Z` in `{53, 60, 73, 80, 100}` mm;
- minimum distance between targets of at least 60 mm;
- axis-aligned (parallel, orthogonal or mixed) magnetic poses.

In the paper's hardware evaluation, each configuration was evaluated with 250
independent repetitions of the stochastic optimizer, giving 10,000 runs per
algorithm. The raw per-run benchmark outputs are not part of this minimal
code-and-data release.

## Sensor positions

`sensor_positions.csv` lists the 25 sensor coordinates in metres used in the
same order as the interleaved channels. These are the coordinate values used
by the objective function; no approximate grid spacing is imposed on them.

## License

The measured datasets in this directory are released under CC BY 4.0 (see the
License section of the repository `README.md`).
