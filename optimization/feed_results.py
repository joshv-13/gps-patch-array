"""Tables from the solved feed_study.py cases: second-probe options and bandwidth.

A case with ports on the second probes gives an 8x8 S matrix and 8 port patterns. Ending each second probe
in a load with reflection gamma is then exact circuit algebra, so no further solves are needed.
"""
import sys
from hfss_driver import *


def terminate(r, gamma):
    """Four-port array left when ports 5-8 end in reflection gamma (0 = matched, |gamma| = 1 = lossless)."""
    S, a, b = r["S"], slice(0, 4), slice(4, 8)
    T = gamma * np.linalg.solve(np.eye(4) - S[b, b] * gamma, S[b, a])      # waves sent back into ports 5-8
    out = dict(r); out["S"] = S[a, a] + S[a, b] @ T
    for k in "RL": out[k] = r[k][:4] + np.einsum("qp,qij->pij", T, r[k][4:])
    return out


def numbers(r, w=None):
    """zenith gain, axial ratio, worst active reflection, power split and link score for drive weights w"""
    n = len(r["S"]); w = np.ones(n, complex) if w is None else np.asarray(w, complex); w = w / np.linalg.norm(w)
    GR, GL = (np.abs(np.tensordot(w, r[k], 1)) ** 2 for k in "RL")
    b = r["S"] @ w; rho = np.sqrt(GL[0, 0] / GR[0, 0]); s = score(GR)
    return dict(G0=10 * np.log10(GR[0, 0]), AR=20 * np.log10((1 + rho) / abs(1 - rho)), refl=20 * np.log10(np.abs(b / w).max()),
                reflected=(np.abs(b) ** 2).sum(), radiated=frac(r, GR + GL), G30=10 * np.log10(GR[30, :-1].mean()), n0=s["n0"], n10=s["n10"])


def show(label, d): print(f"{label:<34}" + "  ".join(f"{k}={v:6.2f}" for k, v in d.items()), flush=True)


def feeds(name):
    r = load(name)
    show("two feeds, in phase", numbers(r))
    for q in (90, -90): show(f"two feeds, {q:+d} deg", numbers(r, np.r_[np.ones(4), np.full(4, np.exp(1j * np.radians(q)))]))
    show("passive, matched end", numbers(terminate(r, 0)))
    best = min(range(0, 360, 5), key=lambda p: numbers(terminate(r, np.exp(1j * np.radians(p))))["AR"])
    show(f"passive, lossless, {best} deg", numbers(terminate(r, np.exp(1j * np.radians(best)))))
    return r


if __name__ == "__main__":
    for name in ("orig_driven", "opt_driven"):
        print(name); feeds(name)
    print("optimized array over frequency (1575 MHz: see optimize.py, final_fine_mesh)")
    for f in (1545, 1555, 1565, 1585, 1595, 1605): show(f"{f} MHz", numbers(load(f"opt_{f}")))
