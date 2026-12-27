"""Compare antenna designs over one day of GPS motion. Writes results/summary.csv and two figures.

Run: python run_study.py        (about 15 s)
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import link_model as lm

OUT = lm.HERE / "results"; OUT.mkdir(exist_ok=True)
HEADINGS = range(0, 360, 45)
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
plt.rcParams.update({"font.size": 9, "font.family": "sans-serif", "text.color": INK, "axes.edgecolor": GRID, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .7,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "axes.titleweight": "bold"})

ants = {n: lm.PortPattern(n) for n in ("baseline", "retuned", "optimized") if (lm.HERE / f"data/{n}.npz").exists()}
LABEL = {"baseline": "Original design", "retuned": "Original spacing, retuned", "optimized": "Optimized"}
cases = {(n, "fixed"): (LABEL[n] + ", fixed beam", a.fixed) for n, a in ants.items()}
cases.update({(n, "steered"): (LABEL[n] + ", steered", a.steered) for n, a in ants.items() if n != "retuned"})


def day(gain, loss, step=300):
    """All headings stacked: list of simulate() outputs."""
    return [lm.simulate(lm.replace(lm.CFG, heading_deg=float(h), extra_loss_dB=float(loss)), gain, step_s=step) for h in HEADINGS]


rows = []
for (n, mode), (label, g) in cases.items():
    for loss in (0, 10, 15, 20):
        d = day(g, loss); cat = lambda k: np.concatenate([s[k].ravel() for s in d])
        c = cat("cn0"); c = c[~np.isnan(c)]
        rows.append({"design": label, "blockage_dB": loss, "mean_usable_sats": round(cat("n_acquire").mean(), 2),
                     "min_usable_sats": int(cat("n_acquire").min()), "pct_time_4plus_sats": round(100 * (cat("n_acquire") >= 4).mean(), 1),
                     "median_PDOP": round(float(np.median(cat("pdop_acquire"))), 2), "pct_time_PDOP_below_6": round(100 * (cat("pdop_acquire") < 6).mean(), 1),
                     "CN0_p10": round(np.percentile(c, 10), 1), "CN0_median": round(np.median(c), 1)})
with open(OUT / "summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, rows[0]); w.writeheader(); w.writerows(rows)
for r in rows: print(*r.values(), sep=" | ")

# ---- figure 1: gain vs elevation, satellites vs blockage, one day
main = [(("baseline", "fixed"), "#257de0"), (("optimized", "fixed"), "#f47230"), (("optimized", "steered"), "#00b894")]
fig, ax = plt.subplots(1, 3, figsize=(14, 4.3), layout="constrained")
el = np.arange(5, 91); T, P = np.meshgrid(np.radians(90 - el), np.radians(np.arange(-180, 180, 4.0)), indexing="ij")
losses = np.arange(0, 26, 2.5)
for key, col in main:
    label, g = cases[key]
    ax[0].plot(el, 10 * np.log10((10 ** (g(T, P) / 10)).mean(1)), color=col, lw=2, label=label)
    d0 = day(g, 0)
    ax[1].plot(losses, [np.mean([(np.nan_to_num(s["cn0"], nan=-99) - L >= lm.CFG.acquire_dBHz).sum(1).mean() for s in d0]) for L in losses], color=col, lw=2)
    s = lm.simulate(lm.replace(lm.CFG, extra_loss_dB=10.0), g, step_s=300)
    ax[2].step(s["t"] / 3600, s["n_acquire"], color=col, lw=2 if key[0] == "baseline" else 1.6, where="post")
ax[0].set(title="Gain toward the satellite", xlabel="Elevation (deg)", ylabel="RHCP realized gain, azimuth mean (dBic)", xlim=(5, 90), ylim=(-20, 12))
ax[1].set(title="Usable satellites vs. signal blockage", xlabel="Extra loss on every satellite (dB)", ylabel="Mean usable satellites", xlim=(0, 25), ylim=(0, 11))
ax[2].set(title="One day with 10 dB blockage, truck facing north", xlabel="GPS time, 27 Dec 2026 (h)", ylabel="Usable satellites", xlim=(0, 24), ylim=(0, 15), xticks=range(0, 25, 4))
for a in ax[1:]:
    a.axhline(4, color=INK2, lw=1, ls=(0, (4, 3)))
ax[1].text(.4, 3.55, "4 needed for a position fix", color=INK2, fontsize=8)
fig.legend(loc="outside lower center", ncols=3, frameon=False)
fig.savefig(OUT / "link_comparison.png", dpi=160)

# ---- figure 2: C/N0 on the sky
from matplotlib.colors import LinearSegmentedColormap
seq = LinearSegmentedColormap.from_list("b", ["#dcebfb", "#257de0", "#0b2f5c"])
fig, ax = plt.subplots(1, 3, figsize=(13, 4.9), subplot_kw=dict(projection="polar"), layout="constrained")
for a, (key, _) in zip(ax, main):
    label, g = cases[key]; s = lm.simulate(gain=g, step_s=240); v = s["vis"]
    m = a.scatter(np.radians(s["az"][v]), 90 - s["el"][v], c=s["cn0"][v], s=7, cmap=seq, vmin=20, vmax=52, lw=0)
    a.set_theta_zero_location("N"); a.set_theta_direction(-1); a.set_rlim(0, 90)
    a.set_rgrids([30, 60, 90], ["60°", "30°", ""], color=INK2, fontsize=8); a.set_thetagrids([0, 90, 180, 270], ["N", "E", "S", "W"])
    a.set_title(label, loc="center", pad=14)
fig.colorbar(m, ax=ax, shrink=.75, label="C/N0, open sky (dB-Hz)", extend="min")
fig.savefig(OUT / "sky_cn0.png", dpi=150)
