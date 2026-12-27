# GPS patch array for a truck roof

A 1.6 mm thick, circularly polarized 2 × 2 patch array at 1575 MHz (GPS L1), re-optimized in Ansys HFSS against a day of
real GPS satellite motion. ECE 770 project, University of Waterloo.

![Gain, usable satellites and a one-day example for the original and optimized arrays](link_model/results/link_comparison.png)

| | Original | Optimized |
|---|---:|---:|
| Usable satellites, open sky (daily average) | 7.0 | 10.0 |
| Usable satellites, 10 dB blockage | 4.2 | 6.1 |
| RHCP gain at 30° elevation | −6.3 dB | −0.1 dB |
| RHCP gain overhead | 9.7 dB | 8.2 dB |
| Axial ratio overhead | 7.5 dB | 1.0 dB |
| Input power radiated | 75% | 96% |

A satellite is usable when its carrier-to-noise-density ratio, C/N0, is at least 33 dB-Hz.

Everything here is simulated. The antenna has not been built or measured.

## Run the link model

Needs Python 3 with NumPy and Matplotlib. HFSS is not needed, because the exported patterns are included.

    pip install -r requirements.txt
    cd link_model
    python checks.py       # orbits, geometry, energy balance, DOP
    python link_budget.py  # line-by-line budget for one satellite
    python run_study.py    # rebuilds results/

Change location, truck heading and tilt, blockage or receiver values in `Config` in `link_model.py`.

How it works: GPS almanac → satellite azimuth and elevation → HFSS gain in that direction → C/N0, using the minimum
received power in IS-GPS-200N Fig. 6-1 → usable satellites and dilution of precision.

### Link budget for one satellite

PRN 27 at 30° elevation, from `link_budget.py`. Entries are rounded.

| GPS L1 C/A | Original | Optimized |
|---|---:|---:|
| Received power, 0 dBic antenna (IS-GPS-200N minimum) | −156.7 dBW | −156.7 dBW |
| Antenna gain (RHCP, realized) | −6.2 dBic | −0.3 dBic |
| Implementation loss | −2.0 dB | −2.0 dB |
| Noise temperature (130 K antenna + 170 K receiver) | 300 K | 300 K |
| Noise density N0 | −203.8 dBW/Hz | −203.8 dBW/Hz |
| C/N0, open sky | 38.9 dB-Hz | 44.9 dB-Hz |
| C/N0, 10 dB blockage | 28.9 dB-Hz | 34.9 dB-Hz |

## Re-run the optimization

Needs Windows and a licensed Ansys HFSS 2026 R1. Each case takes about 3 to 6 minutes.

    cd optimization
    python optimize.py

It runs one solve at a time on logical CPUs 0-7, and stops a solve if free memory falls below 4 GB. Set `ANSYSEDT` if
HFSS is installed somewhere else. The published search ran on a 35 cm board, and only the original and final designs were
re-solved on the 25 cm board that this script now uses, so intermediate cases may differ slightly.

## Files

| Path | Contents |
|---|---|
| `link_model/` | Link model, checks, study script, input data and results |
| `optimization/` | HFSS driver, the search over patch size, corner cut, feed position and spacing, and the feed and bandwidth study |
| `hfss/array_original.aedt` | Original design, on a 35 cm board. The scripts set the board to 25 cm |
| `hfss/array_optimized.aedt` | Optimized design on a 25 cm board, unsolved |
| `hfss/array_with_probe.aedt` | Original layout with a second, unfed probe on each patch |

## Designs (mm)

Substrate: 1.6 mm Rogers RO3003 with 35 µm copper, modelled with relative permittivity 3.0 and loss tangent 0.0013.

| HFSS variable | Original | Optimized |
|---|---:|---:|
| `patch_l` | 54.2 | 53.7 |
| `cutout_l` | 7.4 | 6.6 |
| `x_feed` (= `y_feed`) | 13.5 | 18.4 |
| `element_spacing` (edge gap) | 41.05 | 8.0 |

Both designs have one coaxial feed per patch.

## Feed options and bandwidth

From `optimization/feed_study.py` (8 solves, about 30 min) and `feed_results.py`. Original layout, 1575 MHz:

| Feed option | Axial ratio | Worst active reflection | Input power radiated |
|---|---:|---:|---:|
| Single feed | 7.5 dB | −7.5 dB | 75% |
| Two active feeds, in phase | 20.0 dB | −4.5 dB | 64% |
| Two active feeds, 90° apart (better sign) | 19.1 dB | −4.9 dB | 65% |
| Feed + passive probe | 4.0 dB | −15.3 dB | 53% |

The passive probe's cable takes about 38% of the input power, so the optimized design does without it. This was found by
putting ports on the probes: matched ends reproduce the passive-probe model closely (4.4 dB, −15.1 dB, 53%).

The optimized array keeps its axial ratio below 3 dB from 1569 to 1585 MHz (17 MHz), and its active reflection below
−10 dB from 1554 MHz to beyond 1605 MHz, the highest frequency solved.

## Assumptions and limits

- Antenna temperature 130 K, noise figure 2 dB, implementation loss 2 dB, C/N0 threshold 33 dB-Hz and a 5° elevation
  mask are assumed values.
- Blockage is one equal loss on every satellite. Multipath is not modelled.
- "Steered" results use ideal digital beamforming per satellite and are an upper bound.
- The HFSS model includes the 35 × 35 × 5 cm box but not the truck roof.
- Mesh convergence (max delta S): 0.01 for the optimized array, and 0.02 for the original on a 35 cm board, which its
  25 cm pattern matches.

## Data sources

`gps_almanac_yuma.txt` is from the US Coast Guard Navigation Center and `gps_tle.txt` from CelesTrak, both downloaded on
26 December 2026.
