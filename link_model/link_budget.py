"""Print the GPS L1 C/A link budget for one satellite, line by line, for both arrays.

Run: python link_budget.py [elevation_deg]
Picks the satellite pass closest to that elevation whose gains are most typical (nearest the azimuth average).
"""
import sys
import numpy as np
import link_model as lm

want = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
cfg = lm.CFG
ants = [lm.PortPattern(n) for n in ("baseline", "optimized")]
runs = [lm.simulate(cfg, a.fixed) for a in ants]
el = runs[0]["el"]
ph = np.radians(np.arange(-180, 180, 2.0))
mean = [10 * np.log10((10 ** (a.fixed(np.full(ph.shape, np.radians(90 - want)), ph) / 10)).mean()) for a in ants]
off = sum(np.abs(r["gain"] - m) for r, m in zip(runs, mean))
i, j = np.unravel_index(np.where(np.abs(el - want) < 0.25, off, np.inf).argmin(), el.shape)

T_rx = 290 * (10 ** (cfg.nf_dB / 10) - 1)
P, N0 = np.interp(el[i, j], lm._EL, lm._P), lm.noise_density(cfg)
t = runs[0]["t"][i]
print(f"PRN {runs[0]['prn'][j]}, almanac time {int(t // 3600):02d}:{int(t % 3600 // 60):02d}, elevation {el[i, j]:.1f} deg, "
      f"azimuth {runs[0]['az'][i, j]:.0f} deg, range {runs[0]['range'][i, j] / 1e3:.0f} km, truck facing north")
print(f"azimuth-average gain at {want:.0f} deg: {mean[0]:.1f} / {mean[1]:.1f} dBic\n")
G = [r["gain"][i, j] for r in runs]
C = [P + g - cfg.impl_loss_dB - N0 for g in G]
for r, c in zip(runs, C):
    assert abs(r["cn0"][i, j] - c) < 1e-9      # the table must reproduce the simulation
line = lambda name, a, b, unit: print(f"{name:<44}{a:>9.1f}{b:>9.1f}  {unit}")
print(f"{'':<44}{'original':>9}{'optimized':>10}")
line("Received power, 0 dBic antenna (IS-GPS-200N)", P, P, "dBW")
line("Antenna gain (RHCP, realized)", *G, "dBic")
line("Implementation loss", -cfg.impl_loss_dB, -cfg.impl_loss_dB, "dB")
line("Antenna temperature", cfg.t_ant_K, cfg.t_ant_K, "K")
line(f"Receiver noise temperature (NF {cfg.nf_dB:g} dB)", T_rx, T_rx, "K")
line("Noise density N0 = 10 log10(k T)", N0, N0, "dBW/Hz")
line("C/N0, open sky", *C, "dB-Hz")
line("C/N0, 10 dB blockage", *(c - 10 for c in C), "dB-Hz")
line("Margin to threshold, open sky", *(c - cfg.acquire_dBHz for c in C), "dB")
line("Margin to threshold, 10 dB blockage", *(c - 10 - cfg.acquire_dBHz for c in C), "dB")
