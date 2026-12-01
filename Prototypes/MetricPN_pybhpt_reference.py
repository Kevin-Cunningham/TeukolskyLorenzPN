# [Claude-generated] Numerical reference for MetricPN: pybhpt-Lorenz metric modes (no kappa) of a circular
# equatorial orbit, sector by sector, outside the orbit ("s0k": the s = 0 sector with kappa).  Usage:
#   python3 MetricPN_pybhpt_reference.py out.json a l m r0 [r0 ...]
# Evaluates the ten tetrad projections at r = 3 r0/2 and theta in {1.0, pi/2}.
import json, sys
import numpy as np
sys.path.insert(0, "/Users/koc1e25/pybhpt-Lorenz")
from pybhpt.geo import KerrGeodesic
from pybhpt.lorenz_metric import LorenzMetricMode

out, a, l, m = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
res = []
for r0 in map(float, sys.argv[5:]):
    geo = KerrGeodesic(a, r0, 0.0, 1.0, nsamples=2**6)
    h = LorenzMetricMode(l, m, 0, 0, geo, kappa=False, auto_solve=True)
    hk = LorenzMetricMode(l, m, 0, 0, geo, kappa=True, auto_solve=True)
    r = 1.5 * r0
    for th in (1.0, np.pi / 2):
        entry = {"a": a, "l": l, "m": m, "r0": r0, "r": r, "theta": th}
        for sec in ("s2", "s1", "s0"):
            c = h.tetrad_components(r, th, sector=sec)
            entry[sec] = [[float(np.real(x)), float(np.imag(x))] for x in c]
        c = hk.tetrad_components(r, th, sector="s0")       # s = 0 sector including kappa
        entry["s0k"] = [[float(np.real(x)), float(np.imag(x))] for x in c]
        entry["kappa_modes"] = [int(j) for j in hk.kappa.modes]
        res.append(entry)
    print("r0 =", r0, "done", flush=True)
json.dump(res, open(out, "w"))
