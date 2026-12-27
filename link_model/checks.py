"""Independent checks of the model. Run: python checks.py"""
import datetime as dt
import numpy as np
import link_model as lm

cfg = lm.CFG

# 1. orbits: almanac propagation vs. a separate source (NORAD TLEs, Kepler + J2 secular rates)
WEEK0 = dt.datetime(2026, 12, 27)                 # GPS week 2451 (403 mod 1024)
assert (WEEK0 - dt.datetime(1980, 1, 6)).days == 7 * (403 + 2048)
alm = lm.read_yuma(); L = (lm.HERE / "data/gps_tle.txt").read_text().splitlines()
utc = WEEK0 + dt.timedelta(hours=12)
r_alm = lm.sat_ecef(alm, 12 * 3600 + 18.0)[0]     # GPST = UTC + 18 s
errs = []
for n, l1, l2 in zip(L[::3], L[1::3], L[2::3]):
    prn = int(n.split("PRN")[1].strip(" )"))
    if prn not in alm["prn"]: continue
    ep = dt.datetime(2000 + int(l1[18:20]), 1, 1) + dt.timedelta(days=float(l1[20:32]) - 1)
    i, om, w, M = np.radians([float(l2[a:b]) for a, b in ((8, 16), (17, 25), (34, 42), (43, 51))])
    e, n0 = float("." + l2[26:33]), float(l2[52:63]) * 2 * np.pi / 86400
    a = (3.986004418e14 / n0**2) ** (1 / 3); s = (utc - ep).total_seconds()
    k = 1.5 * 1.08262668e-3 * (6378137 / (a * (1 - e * e))) ** 2 * n0
    om -= k * np.cos(i) * s; w += k * (2 - 2.5 * np.sin(i) ** 2) * s; M += n0 * s
    E = M
    for _ in range(9): E = M + e * np.sin(E)
    P, Q = a * (np.cos(E) - e), a * np.sqrt(1 - e * e) * np.sin(E)
    jd = (utc - dt.datetime(2000, 1, 1, 12)).total_seconds() / 86400
    om -= np.radians((280.46061837 + 360.98564736629 * jd) % 360)
    x, y = P * np.cos(w) - Q * np.sin(w), P * np.sin(w) + Q * np.cos(w)
    r = [x * np.cos(om) - y * np.cos(i) * np.sin(om), x * np.sin(om) + y * np.cos(i) * np.cos(om), y * np.sin(i)]
    errs.append(np.linalg.norm(r - r_alm[list(alm["prn"]).index(prn)]) / 1e3)
print(f"orbits: {len(errs)} sats, almanac vs TLE median {np.median(errs):.0f} km, max {max(errs):.0f} km")
assert max(errs) < 100                            # 100 km is < 0.3 deg on the sky

# 2. patterns: energy conservation, and steering can never do worse than the fixed beam
for name in ("baseline", "optimized"):
    p = lm.PortPattern(name)
    T, P = np.meshgrid(np.radians(np.arange(0, 90, 7.0)), np.radians(np.arange(-180, 180, 11.0)), indexing="ij")
    assert 0.5 < p.radiated() <= 1.0 and (p.steered(T, P) >= p.fixed(T, P) - 0.05).all()
    print(f"{name}: radiated {p.radiated():.2f}, zenith RHCP {p.fixed(np.zeros(1), np.zeros(1))[0]:.1f} dB, "
          f"axial ratio {p.axial_ratio_dB()[0, 0]:.1f} dB")

# 3. geometry / attitude
up = np.array([0, 0, 1.0]); north = np.array([0, 1.0, 0]); east = np.array([1.0, 0, 0])
f = lambda c, v: np.degrees(lm.to_array_frame(c, v))
assert np.allclose(f(cfg, up)[0], 0) and np.allclose(f(cfg, north), [90, 0]) and np.allclose(f(cfg, east), [90, -90])
assert np.allclose(f(lm.replace(cfg, pitch_deg=10), north)[0], 100)   # nose up tips the roof normal backward
assert np.allclose(f(lm.replace(cfg, roll_deg=10), east)[0], 80)     # right side down tips it right
s = lm.simulate()
print(f"sky: max |Doppler| {np.abs(s['doppler'][s['vis']]).max():.0f} Hz, range {s['range'][s['vis']].min()/1e6:.1f}-{s['range'][s['vis']].max()/1e6:.1f} Mm, "
      f"visible {s['vis'].sum(1).min()}-{s['vis'].sum(1).max()}, N0 {lm.noise_density(cfg):.1f} dBW/Hz")
assert np.abs(s["doppler"][s["vis"]]).max() < 5000
# DOP against a direct least-squares covariance at one epoch
u = s["vis"][100]; G = np.c_[-s["enu"][100][u], np.ones(u.sum())]
assert np.isclose(np.sqrt(np.trace(np.linalg.pinv(G)[:3] @ np.linalg.pinv(G)[:3].T)), lm.dops(s["enu"][100:101], u[None])[1][0])
print("all checks passed")
