"""Feed comparison and bandwidth of the array, on the 25 cm board.

Run: python feed_study.py          (8 HFSS solves, about 30 min; finished cases are reused)
"""
import sys
from hfss_driver import *

ORIG = {}
OPT = dict(patch_l=53.7, cutout_l=6.6, x_feed=18.4, element_spacing=8.0)
# With ports on the second probes, one solve covers two active feeds and every passive termination.
CASES = [("orig_driven", ORIG, dict(probe="driven", src=PROBE_MODEL)), ("opt_driven", OPT, dict(probe="driven", src=PROBE_MODEL))]
CASES += [(f"opt_{f}", OPT, dict(freq=f / 1000)) for f in (1565, 1585, 1555, 1595, 1545, 1605)]

if __name__ == "__main__":
    for name, var, kw in CASES:
        try:
            run(name, var, **kw); print(name, "done", flush=True)
        except RuntimeError as e:
            print("FAILED", name, str(e)[-600:], flush=True)
