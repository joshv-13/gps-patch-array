"""GPS L1 C/A link model for the truck-roof 2x2 patch array.

almanac -> satellite az/el -> array gain in that direction -> C/N0 -> usable satellites, DOP.
Azimuth is clockwise from north. Array phi=0 (+x) points to the truck's nose, +y to its left.
Edit CFG to change the scenario. See README.md for sources and assumptions.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import numpy as np

HERE = Path(__file__).parent
C, F_L1 = 299792458.0, 1575.42e6
LAM = C / F_L1
MU, OMEGA_E = 3.986005e14, 7.2921151467e-5
A_WGS, E2_WGS = 6378137.0, 6.69437999014e-3


@dataclass(frozen=True)
class Config:
    lat_deg: float = 43.47          # Waterloo, ON
    lon_deg: float = -80.54
    alt_m: float = 330.0
    heading_deg: float = 0.0        # truck nose, clockwise from north
    pitch_deg: float = 0.0          # nose up
    roll_deg: float = 0.0           # right side down
    mask_deg: float = 5.0           # ignore satellites below this elevation
    t_ant_K: float = 130.0          # ASSUMED antenna temperature (sky + warm ground/roof)
    nf_dB: float = 2.0              # ASSUMED receiver noise figure
    impl_loss_dB: float = 2.0       # ASSUMED implementation loss
    extra_loss_dB: float = 0.0      # foliage, radome, etc.; applied to every satellite
    acquire_dBHz: float = 33.0      # ASSUMED receiver thresholds
    track_dBHz: float = 28.0


CFG = Config()

# ---------------------------------------------------------------- orbits


def read_yuma(path=HERE / "data/gps_almanac_yuma.txt"):
    keys = {"ID": "prn", "Health": "health", "Eccentricity": "e", "Time of Applicability": "toa",
            "Orbital Inclination": "i", "Rate of Right Ascen": "omdot", "SQRT(A)": "sqrta",
            "Right Ascen at Week": "om0", "Argument of Perigee": "w", "Mean Anom": "m0"}
    sats = []
    for line in Path(path).read_text().splitlines():
        if line.startswith("****"):
            sats.append({})
        elif ":" in line:
            k, v = line.split(":", 1)
            for name, short in keys.items():
                if k.startswith(name):
                    sats[-1][short] = float(v)
    sats = [s for s in sats if s["health"] == 0]
    return {k: np.array([s[k] for s in sats]) for k in keys.values()}


def sat_ecef(alm, t):
    """IS-GPS-200 almanac propagation. t = GPS seconds of the almanac week -> (T, S, 3) metres."""
    t = np.atleast_1d(t)[:, None]
    a = alm["sqrta"] ** 2
    tk = t - alm["toa"]
    M = alm["m0"] + np.sqrt(MU / a**3) * tk
    E = M
    for _ in range(8):
        E = M + alm["e"] * np.sin(E)
    nu = np.arctan2(np.sqrt(1 - alm["e"] ** 2) * np.sin(E), np.cos(E) - alm["e"])
    u, r = nu + alm["w"], a * (1 - alm["e"] * np.cos(E))
    om = alm["om0"] + (alm["omdot"] - OMEGA_E) * tk - OMEGA_E * alm["toa"]
    x, y = r * np.cos(u), r * np.sin(u)
    ci, si = np.cos(alm["i"]), np.sin(alm["i"])
    return np.stack([x * np.cos(om) - y * ci * np.sin(om),
                     x * np.sin(om) + y * ci * np.cos(om), y * si], -1)


def site_ecef(cfg):
    la, lo = np.radians([cfg.lat_deg, cfg.lon_deg])
    N = A_WGS / np.sqrt(1 - E2_WGS * np.sin(la) ** 2)
    return np.array([(N + cfg.alt_m) * np.cos(la) * np.cos(lo), (N + cfg.alt_m) * np.cos(la) * np.sin(lo),
                     (N * (1 - E2_WGS) + cfg.alt_m) * np.sin(la)])


def look(cfg, r_sat):
    """Unit line-of-sight vectors in local east-north-up, and range."""
    la, lo = np.radians([cfg.lat_deg, cfg.lon_deg])
    R = np.array([[-np.sin(lo), np.cos(lo), 0],
                  [-np.sin(la) * np.cos(lo), -np.sin(la) * np.sin(lo), np.cos(la)],
                  [np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)]])
    d = r_sat - site_ecef(cfg)
    rng = np.linalg.norm(d, axis=-1)
    return (d / rng[..., None]) @ R.T, rng


def to_array_frame(cfg, enu):
    """ENU unit vectors -> array (theta, phi) in radians, including truck heading and tilt."""
    h, p, r = np.radians([cfg.heading_deg, cfg.pitch_deg, cfg.roll_deg])
    fwd = np.array([np.sin(h) * np.cos(p), np.cos(h) * np.cos(p), np.sin(p)])
    left0 = np.array([-np.cos(h), np.sin(h), 0.0])
    up0 = np.cross(fwd, left0)
    left = np.cos(r) * left0 + np.sin(r) * up0
    up = np.cross(fwd, left)
    x, y, z = enu @ fwd, enu @ left, enu @ up
    return np.arccos(np.clip(z, -1, 1)), np.arctan2(y, x)


# ---------------------------------------------------------------- antenna


class PortPattern:
    """HFSS embedded complex RHCP patterns of the four ports: data/<name>.npz.

    R[port, theta, phi] is scaled so |R|^2 is realized gain with 1 W into that port, so match, coupling
    and loss are included. theta = 0:2:180 deg, phi = -180:2:180 deg.
    """

    def __init__(self, name):
        d = np.load(HERE / f"data/{name}.npz")
        self.R, self.L, self.var = d["R"], d["L"], dict(zip(d["var_names"].tolist(), d["var_mm"].tolist()))

    @staticmethod
    def _at(F, th, ph):
        """Bilinear interpolation of a real or complex (theta, phi) grid."""
        a = np.clip(np.degrees(th) / 2, 0, 89.999)
        b = ((np.degrees(ph) + 180) % 360) / 2
        i, j = a.astype(int), b.astype(int)
        u, v = a - i, b - j
        return ((1 - u) * (1 - v) * F[i, j] + u * (1 - v) * F[i + 1, j]
                + (1 - u) * v * F[i, j + 1] + u * v * F[i + 1, j + 1])

    @staticmethod
    def _dB(g):
        return 10 * np.log10(np.maximum(g, 1e-6))

    def fixed(self, th, ph, w=(1, 1, 1, 1)):
        """One fixed beam; default is all four ports in phase."""
        w = np.asarray(w, complex) / np.linalg.norm(w)
        return self._dB(self._at(np.abs(np.tensordot(w, self.R, 1)) ** 2, th, ph))

    def steered(self, th, ph):
        """Best port weights for every satellite separately: needs one digital beam per satellite.
        Ideal weights with no calibration error, so an upper bound."""
        return self._dB(self._at((np.abs(self.R) ** 2).sum(0), th, ph))

    def radiated(self):
        """Fraction of input power radiated with all ports in phase."""
        G = (np.abs(self.R.sum(0)) ** 2 + np.abs(self.L.sum(0)) ** 2) / 4
        return (G[:, :-1] * np.sin(np.radians(np.arange(0, 181, 2)))[:, None]).sum() * np.radians(2) ** 2 / (4 * np.pi)

    def axial_ratio_dB(self):
        G = lambda F: np.abs(F.sum(0))
        a, b = G(self.L), G(self.R)
        r = np.minimum(a, b) / np.maximum(np.maximum(a, b), 1e-12)
        r = np.minimum(r, 1 - 1e-9)
        return 20 * np.log10((1 + r) / (1 - r))


# ---------------------------------------------------------------- link

# IS-GPS-200N Fig. 6-1, L1 C/A minimum received power, read off the plot (about +/-0.1 dB). It is quoted for a
# 3 dBi linear antenna, which for a circular wave is the same power a 0 dBic RHCP antenna gets.
_EL = [5, 10, 20, 30, 40, 50, 60, 70, 80, 90]
_P = [-158.4, -158.1, -157.4, -156.7, -156.45, -156.75, -157.3, -157.75, -158.2, -158.5]


def noise_density(cfg):
    """N0 in dBW/Hz."""
    T = cfg.t_ant_K + 290 * (10 ** (cfg.nf_dB / 10) - 1)
    return -228.6 + 10 * np.log10(T)


def cn0(cfg, el_deg, gain_dB):
    return np.interp(el_deg, _EL, _P) + gain_dB - cfg.extra_loss_dB - cfg.impl_loss_dB - noise_density(cfg)


def dops(enu, use):
    """(HDOP, PDOP); inf when fewer than four satellites are usable."""
    G = np.concatenate([-enu, np.ones(enu.shape[:-1] + (1,))], -1) * use[..., None]
    N = np.swapaxes(G, -1, -2) @ G
    ok = (use.sum(-1) >= 4) & (np.linalg.cond(N) < 1e8)
    Q = np.full(N.shape, np.inf)
    Q[ok] = np.linalg.inv(N[ok])
    q = np.diagonal(Q, axis1=-2, axis2=-1)
    return np.sqrt(q[..., 0] + q[..., 1]), np.sqrt(q[..., :3].sum(-1))


def simulate(cfg=CFG, gain=None, step_s=60, hours=24):
    """Run one scenario. gain(theta, phi) -> dB; default is the array as designed."""
    gain = gain or PortPattern("baseline").fixed
    t = np.arange(0, hours * 3600, step_s, float)
    alm = read_yuma()
    r = sat_ecef(alm, t)
    enu, rng = look(cfg, r)
    el = np.degrees(np.arcsin(enu[..., 2]))
    az = np.degrees(np.arctan2(enu[..., 0], enu[..., 1])) % 360
    th, ph = to_array_frame(cfg, enu)
    g = gain(th, ph)
    vis = el >= cfg.mask_deg
    c = np.where(vis, cn0(cfg, el, g), np.nan)
    _, r1 = look(cfg, sat_ecef(alm, t + 0.5))
    _, r0 = look(cfg, sat_ecef(alm, t - 0.5))
    out = dict(t=t, prn=alm["prn"].astype(int), el=el, az=az, range=rng, gain=g, cn0=c, vis=vis,
               doppler=-(r1 - r0) / LAM, enu=enu)
    for name, thr in (("acquire", cfg.acquire_dBHz), ("track", cfg.track_dBHz)):
        use = vis & (np.nan_to_num(c, nan=-99) >= thr)
        out["n_" + name] = use.sum(1)
        out["hdop_" + name], out["pdop_" + name] = dops(enu, use)
    return out
