""" """

# TODO:
# - 1D simu and analyses (I need to wait for Stéphane to fix the stability of the solver)
# - 2D       //          (I need Andreas' patch that fixes BC on GPU)

import numpy as np
import xarray as xr
import matplotlib.pyplot as plt
from scipy import ndimage as ndi

import json
import os.path
import sys
from joblib import Parallel, delayed
import traceback
import warnings

dirname = os.path.dirname(__file__)
filename = os.path.join(dirname, "../libpy/")
sys.path.append(filename)

from breaking import (
    get_bins,
    btrack,
    detect_ridges,
    simple_mapping_parallel,
    simple_mapping,
    breaker_characteristics,
    breaking_celerity_distribution,
    reducer,
    length_b,
)
from data_reader import read_bas_data
from diags import grad_velocities, vorticity, dissipation


# path = "/home/jacqhugo/basilisk/wiki/sandbox/hugoj/object_breaker/forced.cuda_local/" # <- my gpu N256 nl 64
# path = "/home/jacqhugo/basilisk/wiki/sandbox/hugoj/object_breaker/forced_kx_cpu/"  # <- HPC cpu N256 nl 64
# path = "/home/jacqhugo/basilisk/wiki/sandbox/hugoj/object_breaker/breaking.cuda/"
# path = "/home/jacqhugo/basilisk/wiki/sandbox/hugoj/object_breaker/breaking/"


# dpath = {
#     "local256cuda_0.5kx": "/home/jacqhugo/basilisk/wiki/sandbox/hugoj/object_breaker/forced.cuda_local/",
#     "hpc256cpu_kx": "/home/jacqhugo/basilisk/wiki/sandbox/hugoj/object_breaker/forced_kx_cpu/",
#     "hpc256cpu_0.5kx": "/home/jacqhugo/basilisk/wiki/sandbox/hugoj/object_breaker/forced_0.5kx_cpu/",
# }
dpath = {
    # "breaking": "/home/jacqhugo/basilisk/wiki/sandbox/hugoj/object_breaker/breaking.cuda/",
    "breaking1D": "/home/jacqhugo/basilisk/wiki/sandbox/hugoj/object_breaker/breaking/",
}

CASE = "local256cuda_0.5kx"  # hpc256cpu_kx
CASE = "hpc256cpu_kx"
CASE = "hpc256cpu_0.5kx"
CASE = "breaking1D"

path = dpath[CASE]


myfile = "out.nc"
L0 = 1.0
kp = 2 * np.pi / L0
g = 9.81
omegap = np.sqrt(g * kp)
cp = omegap / kp
Tp = 2.0 * np.pi / np.sqrt(9.81 * kp)
lvl_surf = -1
threshold = -2 * kp
verbose = True

# =========================================
print("Step 0: get the data")
# chunking along 'time' but no 'x' or 'y' as we compute XY diags and we want to // on time
ds = xr.open_dataset(path + myfile, chunks={"time": 1, "x": -1, "y": -1})
dssfx = ds.isel(level=-1)
delta = (ds.x[1] - ds.x[0]).values
nt = len(ds.time)


# =========================================
print("Plot energy evolution")

for casep in dpath.keys():
    data = np.loadtxt(dpath[casep] + "out", skiprows=1)
    time = data[:, 0]
    ke = data[:, 1]
    gpe = data[:, 2]
    E = ke + gpe
    E0 = E[0]
    fig, ax = plt.subplots(figsize=(8, 6), constrained_layout=True, dpi=200)
    ax.plot(time, E / E0, c="k", label="E")
    ax.plot(time, gpe / E0, c="g", label="gpe")
    ax.plot(time, ke / E0, c="b", label="ke")
    ax.legend()
    ax.set_xlabel("T/T0")
    ax.set_ylabel("E/E0")
    ax.set_ylim((0, 1.3))
    fig.savefig(f"energy_{casep}.png")


plt.show()

# =========================================
print("Compute vorticity")
ds, grid = read_bas_data(path + myfile, chunks="auto", dtype="float32")
ds, update = grad_velocities(
    ds, grid, uname=["u.x", "u.y", "u.z"], zvar="z", compute=False
)
print(update)
ds, update = vorticity(ds, grid)
print(update)
ds, update = dissipation(ds, grid)
if update:
    ds.to_netcdf("data_extended.nc")
raise Exception


# =========================================
print("Detect curvature")
eta = ds.eta.isel(time=-1)
PAD = 8
etapad = np.pad(np.asarray(eta), PAD, mode="wrap")
_, b_ = detect_ridges(etapad, sigma=1)
b_norm = b_ / delta**2
b_norm = b_norm[PAD:-PAD, PAD:-PAD]

fig, ax = plt.subplots(1, 1, figsize=(5, 3), constrained_layout=True, dpi=200)
s = ax.pcolormesh(ds.x, ds.y, b_norm, cmap="viridis")
plt.colorbar(s, ax=ax)

# =========================================
print("\nStep 1: detection of breaking fronts")
bins = np.asarray([0, 1, 2])
bins_center = bins[1:] - (bins[2] - bins[1]) / 2
dmask = simple_mapping_parallel(
    ds.eta,
    ds["u.x"],
    ds["u.y"],
    lvl_surf=lvl_surf,
    delta=delta,
    bins=bins,
    threshold=threshold,
)
plt.show()
