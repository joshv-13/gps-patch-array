"""Host-side driver: runs one HFSS case at a time under core/RAM/time limits, and scores patterns."""
import sys, os, re, json, time, shutil, subprocess, ctypes
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
RUNS = Path(os.environ.get("HFSS_RUNS", HERE / "runs"))          # one folder per solved case
MODEL = HERE.parent / "hfss/array_original.aedt"          # one feed per patch, no second probe
PROBE_MODEL = HERE.parent / "hfss/array_with_probe.aedt"    # second, unfed probe on each patch
sys.path.insert(0, str(HERE.parent / "link_model"))
import link_model as lm
EXE = os.environ.get("ANSYSEDT", "C:/Program Files/ANSYS Inc/v261/AnsysEM/ansysedt.exe")
BASE = dict(patch_l=54.2, cutout_l=7.4, x_feed=13.5, element_spacing=41.05, board_w=250.0)   # original array, mm
k32 = ctypes.windll.kernel32

def free_mb():
    class M(ctypes.Structure):
        _fields_ = [("l", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [(n, ctypes.c_ulonglong) for n in "abcdefg"]
    m = M(); m.l = ctypes.sizeof(M); k32.GlobalMemoryStatusEx(ctypes.byref(m)); return m.b / 2**20

def run(name, var, limit=900, passes=17, ds=0.02, freq=1.575, src=MODEL, dry=False, probe="as drawn", setup_only=False):
    D = RUNS / name
    if (D / "log.txt").exists() and "DONE" in (D / "log.txt").read_text():
        return load(name)
    if D.exists(): shutil.rmtree(D)            # my own incomplete case folder
    D.mkdir(parents=True)
    t = Path(src).read_bytes().decode("latin-1")
    for a, b in (("MaximumPasses=6", f"MaximumPasses={passes}"), ("MinimumConvergedPasses=1", "MinimumConvergedPasses=2"),
                 ("RangeStart='1.3GHz'", "RangeStart='1.55GHz'"), ("RangeEnd='1.7GHz'", "RangeEnd='1.6GHz'"),
                 ("RangeCount=201", "RangeCount=5"), ("Type='Interpolating'", "Type='Discrete'"),
                 ("SaveRadFields=false", "SaveRadFields=true")):
        assert t.count(a) == 1, (a, t.count(a)); t = t.replace(a, b)
    i = t.index("$begin 'Setup1'"); e = t.index("$end 'Setup1'"); b = t[i:e]      # solve frequency and convergence target
    for a, c in (("Frequency='1.575GHz'", f"Frequency='{freq}GHz'"), ("MaxDeltaS=0.02", f"MaxDeltaS={ds}")):
        assert b.count(a) == 1, a; b = b.replace(a, c)
    t = t[:i] + b + t[e:]
    i = t.index("$begin 'Sweep'"); j = t.index("IsEnabled=true", i)          # sweep solves frequencies in parallel: too much RAM
    assert j < t.index("$end 'Sweep'", i); t = t[:j] + "IsEnabled=false" + t[j + 14:]
    (D / "Array_Box.aedt").write_bytes(t.encode("latin-1"))
    json.dump(dict(vars={**BASE, **var}, probe=probe, setup_only=setup_only, freq=freq), open(D / "job.json", "w"))
    (D / "case.py").write_text((HERE / "hfss_case.py").read_text().replace("@DIR@", D.as_posix()).replace("1.575GHz", f"{freq}GHz"))
    if dry: print(name, "prepared OK", (D / "job.json").read_text()); return None
    while free_mb() < 6000: print("waiting for RAM", flush=True); time.sleep(20)
    t0, low = time.time(), 1e9
    p = subprocess.Popen([EXE, "-ng", "-features=beta", "-RunScriptAndExit", str(D / "case.py"), "-logfile", str(D / "edt.log")],
                         stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                         creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS)
    k32.SetProcessAffinityMask(ctypes.c_void_p(int(p._handle)), ctypes.c_size_t(0xFF))   # children inherit
    while p.poll() is None:
        time.sleep(2); f = free_mb(); low = min(low, f)
        if f < 4000 or time.time() - t0 > limit:
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True)
            raise RuntimeError(f"{name}: guard stop, free {f:.0f} MB, {time.time()-t0:.0f} s")
    print(f"[{name}] {time.time()-t0:.0f} s, min free {low:.0f} MB", flush=True)
    log = (D / "log.txt").read_text()
    if "DONE" not in log: raise RuntimeError(log[-900:] + (D / "edt.log").read_text()[-900:])
    if setup_only: print(log); return None
    r = load(name)
    shutil.rmtree(D / "Array_Box.aedtresults", ignore_errors=True)   # my own solver scratch; exports kept
    return r

def csv(f): return np.atleast_2d(np.genfromtxt(f, delimiter=",", skip_header=1))

def load(name):
    D = RUNS / name
    P = "12345678" if (D / "p5_Rr.csv").exists() else "1234"; N = len(P)
    g = lambda n: csv(D / f"{n}.csv")[:, 1:182]
    r = dict(name=name, var=json.load(open(D / "job.json"))["vars"], th=csv(D / "p1_Rr.csv")[:, 0], ph=np.arange(-180, 181, 2.0))
    r["R"] = np.array([g(f"p{p}_Rr") + 1j * g(f"p{p}_Ri") for p in P]) * np.sqrt(1 / 6e7)   # |.|^2 = realized gain, 1 W in
    r["L"] = np.array([g(f"p{p}_Lr") + 1j * g(f"p{p}_Li") for p in P]) * np.sqrt(1 / 6e7)
    if (D / "sparam.csv").exists(): s = csv(D / "sparam.csv"); r["f"] = s[:, 0]; r["Sf"] = (s[:, 1::2][:, :16] + 1j * s[:, 2::2][:, :16]).reshape(-1, 4, 4)
    s = csv(D / "sparam0.csv"); r["S"] = (s[:, 1::2][:, :N*N] + 1j * s[:, 2::2][:, :N*N]).reshape(-1, N, N)[0]
    z = [csv(D / f"z{p}.csv") for p in "1234"] if "f" in r else None
    if z: r["Rf"] = np.array([a[:, 1] + 1j * a[:, 2] for a in z]).T * np.sqrt(1 / 6e7)
    if z: r["Lf"] = np.array([a[:, 3] + 1j * a[:, 4] for a in z]).T * np.sqrt(1 / 6e7)
    r["conv"] = [l.split("] ", 1)[-1][:120] for l in open(D / "edt.log", errors="ignore") if "onverge" in l]
    return r

def port_w(w=None):
    w = np.ones(4, complex) if w is None else np.asarray(w, complex); return w / np.linalg.norm(w)

def zen(r, w=None):
    """zenith cross-pol ratio and active reflection for weights w, at 1.575 GHz and over the sweep"""
    w = port_w(w); rho = (w @ r["L"][:, 0, 0]) / (w @ r["R"][:, 0, 0]); gam = (r["S"] @ w) / w
    if "f" not in r: return rho, gam, None, None
    return rho, gam, (r["Lf"] @ w) / (r["Rf"] @ w), np.einsum("fij,j->fi", r["Sf"], w) / w

def gain(r, w=None):
    w = port_w(w); return np.abs(np.tensordot(w, r["R"], 1)) ** 2, np.abs(np.tensordot(w, r["L"], 1)) ** 2

def frac(r, G): return (G[:, :-1] * np.sin(np.radians(r["th"]))[:, None]).sum() * np.radians(2) ** 2 / 4 / np.pi

# ---- link score: a day of real satellite directions, averaged over truck heading
_s = lm.simulate(gain=lambda th, ph: 0 * th, step_s=300)
_E = _s["el"][_s["vis"]]; _A = _s["az"][_s["vis"]]; NT = len(_s["t"])
_H = np.arange(0, 360, 22.5)
_TH = np.repeat(90 - _E, _H.size); _PH = (( np.repeat(-_A, _H.size) + np.tile(_H, _E.size)) + 180) % 360 - 180
_iT = np.clip(np.rint(_TH / 2).astype(int), 0, 90); _iP = np.rint((_PH + 180) / 2).astype(int)
_C0 = lm.cn0(lm.CFG, 90 - _TH, 0.0)

def score(G):
    """dict of link metrics for a linear RHCP realized-gain grid (theta 0:2:180, phi -180:2:180)"""
    c = _C0 + 10 * np.log10(np.maximum(G[_iT, _iP], 1e-6)); m = c - lm.CFG.acquire_dBHz
    n = lambda L: (m >= L).sum() / NT / _H.size
    return dict(J=np.clip(m, 0, 20).mean() , n0=n(0), n10=n(10), n15=n(15), med=np.median(c), p10=np.percentile(c, 10))

def report(r, w=None, label=""):
    rho, gam, rf, gf = zen(r, w); GR, GL = gain(r, w); d = lambda x: 10 * np.log10(np.maximum(x, 1e-9))
    ar = 20 * np.log10((1 + abs(rho)) / abs(1 - abs(rho))); q = score(GR)
    cut = [d(GR[t // 2, :-1].mean()) for t in (30, 45, 60, 70, 80)]
    print(f"{r['name']:>10}{label} {[round(v,2) for v in r['var'].values()]} G0={d(GR[0,0]):.1f} AR0={ar:.1f} |Ga|={np.abs(gam).round(2)} rad={frac(r,GR+GL):.2f} "
          f"G30..80={np.round(cut,1)} J={q['J']:.2f} n0/10/15={q['n0']:.1f}/{q['n10']:.1f}/{q['n15']:.1f} p10={q['p10']:.1f} med={q['med']:.1f}", flush=True)
    return q
