"""For each patch gap: Newton/Broyden tuning of patch_l, cutout_l, x_feed to null zenith cross-pol and active reflection."""
from hfss_driver import *
KEYS = ["patch_l", "cutout_l", "x_feed"]
LO, HI = np.array([48., 3., 6.]), np.array([58., 14., 22.])
STEP = np.array([1.5, 2.5, 4.0])                      # largest move per iteration, mm
def res(r):
    rho, gam, *_ = zen(r); g = gam.mean(); return np.array([rho.real, rho.imag, g.real, g.imag])
def case(gap, x, tag):
    r = run(tag, dict(zip(KEYS, map(float, np.round(x, 3))), element_spacing=float(gap))); report(r)
    y = res(r); c = [l for l in r['conv']][-1:]; print("     ", c, flush=True) if c else None; print("     residual rho %.3f  gamma %.3f" % (np.hypot(*y[:2]), np.hypot(*y[2:])), flush=True); return r, y
def newton(x, y, J):
    dx = -np.linalg.lstsq(J, y, rcond=None)[0]; dx *= min(1, (STEP / np.maximum(abs(dx), 1e-9)).min())
    return np.clip(x + dx, LO, HI)
def tune(gap, x, J=None, iters=4, stop=0.13):
    t = f"g{gap:g}_"; r, y = case(gap, x, t + "0"); hist = [(np.linalg.norm(y), r["name"], x)]
    if J is None:
        J = np.zeros((4, 3))
        for k, h in ((0, -0.5), (1, 1.0), (2, 1.5)):
            e = x.copy(); e[k] += h; rk, yk = case(gap, e, t + "d%d" % k); J[:, k] = (yk - y) / h
            hist.append((np.linalg.norm(yk), rk["name"], e))
    else: J = J.copy()
    for n in range(1, iters + 1):
        if np.linalg.norm(y) < stop: break
        xn = newton(x, y, J); r2, y2 = case(gap, xn, t + str(n)); s = xn - x
        J += np.outer(y2 - y - J @ s, s) / (s @ s)
        hist.append((np.linalg.norm(y2), r2["name"], xn))
        if np.linalg.norm(y2) < np.linalg.norm(y): x, y = xn, y2
        else: STEP[:] *= 0.5
    b = min(hist, key=lambda h: h[0]); print(f"== gap {gap}: best {b[1]} residual {b[0]:.3f} at {np.round(b[2],2)}", flush=True)
    return b[2], J
FINAL = dict(patch_l=53.7, cutout_l=6.6, x_feed=18.4, element_spacing=8.0)

if __name__ == "__main__":
    # tune the 8 mm gap first, then reuse its Jacobian for the other gaps, then verify the rounded winner
    x, J = tune(8.0, np.array([54.2, 7.4, 13.5]))
    for gap in (41.05, 3.0, 20.0):
        STEP[:] = [1.5, 2.5, 4.0]
        tune(gap, x, J, iters=3)
    for tag, kw in (("final_fine_mesh", dict(ds=0.01, passes=19, limit=1200)), ("final_minus10MHz", dict(freq=1.565)), ("final_plus10MHz", dict(freq=1.585))):
        report(run(tag, FINAL, **kw))
