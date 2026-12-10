import sys
import h5py
import numpy as np

with h5py.File(sys.argv[1], "r") as f:
    print(dict(f["Header"].attrs))
    for k in f:
        if k.startswith("PartType"):
            print(k, {n: f[k][n].shape for n in f[k]})
    g = f["PartType0"]
    for n in ["SmoothingLength", "Temperature", "Density"]:
        if n in g:
            a = g[n][:]
            print(n, np.percentile(a, [1, 50, 99]))
