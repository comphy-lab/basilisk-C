"""
# Diagnostics for multilayer simulation
"""

import numpy as np
import gc
import xgcm
import xarray as xr
from scipy.interpolate import interp1d

from fftlib import get_wavenumber, get_spec_1D


def compute_Ek(ds, L0, skip=2):
    dst = ds.isel(time=slice(0, len(ds.time), skip))
    dx = (ds.x[1] - ds.x[0]).values
    return (
        0.5
        * ((dst["u.x"] ** 2 + dst["u.y"] ** 2 + dst["u.z"] ** 2) * dst.h * dx**2).sum(
            dim=["level", "x", "y"]
        )
        / (L0 * L0)
    )


def EOS(T, T0, betaT):
    drho = -betaT * (T - T0)
    return drho


def compute_Ep(rho, g, ds, L0, Ep0=0.0, skip=2):
    dx = (ds.x[1] - ds.x[0]).values
    Ept = (
        (rho * g * ds.z * ds.h * dx**2)
        .isel(time=slice(0, len(ds.time), skip))
        .sum(dim=["level", "x", "y"])
    ) / (L0**2)
    return Ept - Ep0


def compute_spectrum_trange(ds, N, L0, start, end):
    # find items in [start, end]
    subds = ds.sel(time=slice(start, end))
    _, _, _, k_sample = get_wavenumber(N, L0 / N)

    phi_k = np.zeros((len(subds.time), len(k_sample)))
    kr = np.zeros((len(subds.time), len(k_sample)))

    for it in range(0, len(subds.time)):
        this_eta = subds.eta.isel(time=it).values
        tmp = get_spec_1D(this_eta, this_eta, L0 / N, averaging="radial")
        phi_k[it] = tmp[1]
        kr[it] = tmp[0]

    kr *= 2 * np.pi

    phi_k = phi_k.mean(axis=0)
    kr = kr.mean(axis=0)
    return kr, phi_k


def h_divergence(ds, grid, ux="u.x", uy="u.y", zvar="z", compute=False):
    dx = ds.x[1] - ds.x[0]
    dy = ds.y[1] - ds.y[0]

    if len(ds[zvar].shape) > 1:
        dzdx = grid.interp(grid.diff(ds[zvar], "X"), "X") / dx
        dzdy = grid.interp(grid.diff(ds[zvar], "Y"), "Y") / dy
        dzdzl = grid.interp(grid.diff(ds[zvar], "Z"), "Z")
    else:
        dzdx, dzdy, dzdzl = 0.0, 0.0, 1.0

    dudzl = grid.interp(grid.diff(ds[ux], "Z"), "Z")
    dvdzl = grid.interp(grid.diff(ds[uy], "Z"), "Z")
    dudx = grid.interp(grid.diff(ds[ux], "X"), "X") / dx
    dvdy = grid.interp(grid.diff(ds[uy], "Y"), "Y") / dy
    ds["dudz"] = dudzl / dzdzl
    ds["dvdz"] = dvdzl / dzdzl
    ds["dudx"] = dudx - ds["dudz"] * dzdx
    ds["dvdy"] = dvdy - ds["dvdz"] * dzdy

    return -(ds["dudx"] + ds["dvdy"])


def grad_dir(
    var: xr.DataArray,
    ds: xr.Dataset,
    grid: xgcm.Grid,
    dir="X",
    zvar="z",
) -> xr.DataArray:
    """
    This function computes the gradient of 'var'. Direction can be chosen to be 'X','Y' or 'Z'.
    This function takes into account the slope term in the multilayer framework.
    If used with a cartesian grid (i.e. zvar is of dimension 1), then this function is
    the regular gradient (still using the xgcm grid)

    INPUTS:
        - var: the variable to differenciate
        - ds: dataset with x,y and 'zvar' variables
        - grid: the xgcm grid associated with 'var'
        - zvar: what variable to use for vertical coordinate
    OUTPUS:
        - the differentiated array
    """

    delta = ds.x[1] - ds.x[0]
    dzdh = 1
    if len(ds[zvar].shape) > 1:
        dzdzl = grid.interp(grid.diff(ds.z, "Z"), "Z")
        dzdx = grid.interp(grid.diff(ds.z, "X"), "X") / delta
        dzdy = grid.interp(grid.diff(ds.z, "X"), "X") / delta
    else:
        dzdx, dzdy, dzdzl = 0.0, 0.0, 1.0

    dvdzl = grid.interp(grid.diff(var, "Z"), "Z")
    dvdz = dvdzl / dzdzl

    if dir in ["X", "Y"]:
        if dir == "X":
            dzdh = dzdx
        elif dir == "Y":
            dzdh = dzdy
        dvdh = grid.interp(grid.diff(var, dir), dir) / delta
        dvdh = dvdh - dvdz * dzdh
        return dvdh
    elif dir == "Z":
        return dvdz

    else:
        raise Exception(f"The direction {dir} is not recognized")


def grad_velocities(ds, grid, uname=["u.x", "u.y", "u.z"], zvar="z", compute=False):
    """
    Computes the gradient of velocities from a velocity field named u.x u.y u.z.
    Works for 2D simulations (no y axis): y- and v-gradients are zero-filled,
    so vorticity() and dissipation() run unchanged.
    """
    has_y = "Y" in grid.axes and uname[1] in ds.keys() and "y" in ds[uname[0]].dims

    update = False
    for var in ["dudz", "dudy", "dudx", "dvdz", "dvdy", "dvdx", "dwdz", "dwdy", "dwdx"]:
        if var not in ds.keys():
            update = True

    if update:
        delta = ds.x[1] - ds.x[0]
        dudx = grid.interp(grid.diff(ds[uname[0]], "X"), "X") / delta
        dudzl = grid.interp(grid.diff(ds[uname[0]], "Z"), "Z")
        dwdx = grid.interp(grid.diff(ds[uname[2]], "X"), "X") / delta
        dwdzl = grid.interp(grid.diff(ds[uname[2]], "Z"), "Z")

        if has_y:
            dudy = grid.interp(grid.diff(ds[uname[0]], "Y"), "Y") / delta
            dvdx = grid.interp(grid.diff(ds[uname[1]], "X"), "X") / delta
            dvdy = grid.interp(grid.diff(ds[uname[1]], "Y"), "Y") / delta
            dwdy = grid.interp(grid.diff(ds[uname[2]], "Y"), "Y") / delta
            dvdzl = grid.interp(grid.diff(ds[uname[1]], "Z"), "Z")
        else:
            # 2D (x, z): no y direction, v == 0 identically -> all these are 0
            zero = xr.zeros_like(ds[uname[0]])
            dudy, dvdx, dvdy, dwdy, dvdzl = zero, zero, zero, zero, zero

        if len(ds[zvar].shape) > 1:
            dzdx = grid.interp(grid.diff(ds[zvar], "X"), "X") / delta
            dzdzl = grid.interp(grid.diff(ds[zvar], "Z"), "Z")
            dzdy = grid.interp(grid.diff(ds[zvar], "Y"), "Y") / delta if has_y else 0.0
        else:
            dzdx, dzdy, dzdzl = 0.0, 0.0, 1.0

        ds["dudz"] = dudzl / dzdzl
        ds["dudy"] = dudy - ds["dudz"] * dzdy
        ds["dudx"] = dudx - ds["dudz"] * dzdx
        ds["dvdz"] = dvdzl / dzdzl
        ds["dvdy"] = dvdy - ds["dvdz"] * dzdy
        ds["dvdx"] = dvdx - ds["dvdz"] * dzdx
        ds["dwdz"] = dwdzl / dzdzl
        ds["dwdy"] = dwdy - ds["dwdz"] * dzdy
        ds["dwdx"] = dwdx - ds["dwdz"] * dzdx

        if compute:
            ds.compute()
            print("Fields gradient computed!")

        del (dudx, dudy, dudzl, dvdx, dvdy, dvdzl, dwdx, dwdy, dwdzl, dzdx, dzdy, dzdzl)
        gc.collect()

    return ds, update


# def grad_velocities(ds, grid, uname=["u.x", "u.y", "u.z"], zvar="z", compute=False):
#     """
#     Computes the gradient of velocities from a velocity field named u.x u.y u.z
#
#     INPUTS:
#         ds: xr.Dataset
#         grid: xgcm grid
#     OUTPUTS:
#         ds: xr.Dataset, the updated dataset
#         update: bool, whether the dataset has been modified or not
#     """
#     update = False
#     for var in ["dudz", "dudy", "dudx", "dvdz", "dvdy", "dvdx", "dwdz", "dwdy", "dwdx"]:
#         if var not in ds.keys():
#             update = True
#
#     if update:
#         delta = ds.x[1] - ds.x[0]
#         dudx = grid.interp(grid.diff(ds[uname[0]], "X"), "X") / delta
#         dudy = grid.interp(grid.diff(ds[uname[0]], "Y"), "Y") / delta
#         dudzl = grid.interp(grid.diff(ds[uname[0]], "Z"), "Z")
#         dvdx = grid.interp(grid.diff(ds[uname[1]], "X"), "X") / delta
#         dvdy = grid.interp(grid.diff(ds[uname[1]], "Y"), "Y") / delta
#         dvdzl = grid.interp(grid.diff(ds[uname[1]], "Z"), "Z")
#         dwdx = grid.interp(grid.diff(ds[uname[2]], "X"), "X") / delta
#         dwdy = grid.interp(grid.diff(ds[uname[2]], "Y"), "Y") / delta
#         dwdzl = grid.interp(grid.diff(ds[uname[2]], "Z"), "Z")
#
#         if len(ds[zvar].shape) > 1:
#             dzdx = grid.interp(grid.diff(ds.z, "X"), "X") / delta
#             dzdy = grid.interp(grid.diff(ds.z, "Y"), "Y") / delta
#             dzdzl = grid.interp(grid.diff(ds.z, "Z"), "Z")
#         else:
#             dzdx, dzdy, dzdzl = 0.0, 0.0, 1.0
#         # print('Fields interpolated!')
#
#         ds["dudz"] = dudzl / dzdzl
#         ds["dudy"] = dudy - ds["dudz"] * dzdy
#         ds["dudx"] = dudx - ds["dudz"] * dzdx
#         ds["dvdz"] = dvdzl / dzdzl
#         ds["dvdy"] = dvdy - ds["dvdz"] * dzdy
#         ds["dvdx"] = dvdx - ds["dvdz"] * dzdx
#         ds["dwdz"] = dwdzl / dzdzl
#         ds["dwdy"] = dwdy - ds["dwdz"] * dzdy
#         ds["dwdx"] = dwdx - ds["dwdz"] * dzdx
#
#         if compute:
#             ds.compute()
#             print("Fields gradient computed!")
#
#         del (dudx, dudy, dudzl, dvdx, dvdy, dvdzl, dwdx, dwdy, dwdzl, dzdx, dzdy, dzdzl)
#         gc.collect()
#
#     return ds, update


def vorticity(ds, grid):
    """
    Computes vorticity (squared) from a velocity field named u.x u.y u.z and a xgcm grid

    INPUTS:
        ds: xr.Dataset
        grid: xgcm grid
    OUTPUTS:
        ds: xr.Dataset, the updated dataset
        update: bool, whether the dataset has been modified or not
    """
    if "dudx" not in ds.keys():
        raise Exception("Compute gradient first !")

    if "omegaxp" not in ds.keys():
        update = True
    else:
        update = False

    if update:
        ds["omegaxp"] = ds.dwdy - ds.dvdz
        ds["omegayp"] = ds.dudz - ds.dwdx
        ds["omegazp"] = ds.dvdx - ds.dudy
        ds["enstrophy"] = 1 / 2 * (ds.omegaxp**2 + ds.omegayp**2 + ds.omegazp**2)
    return ds, update


def dissipation(ds, grid):
    """
    Computes dissipation from a velocity field named u.x u.y u.z and a xgcm grid

    INPUTS:
        ds: xr.Dataset
        grid: xgcm grid
    OUTPUTS:
        ds: xr.Dataset, the updated dataset
        update: bool, whether the dataset has been modified or not
    """
    if "dudx" not in ds.keys():
        raise Exception("Compute gradient first !")
    if "epsilon" not in ds.keys():
        update = True
    else:
        update = False

    if update:
        ds["epsilon"] = 2 * (
            ds.dudx**2
            + 2 * ((ds.dudy + ds.dvdx) / 2.0) ** 2
            + 2 * ((ds.dudz + ds.dwdx) / 2.0) ** 2
            + ds.dvdy**2
            + 2 * ((ds.dvdz + ds.dwdy) / 2.0) ** 2
            + ds.dwdz**2
        )
    return ds, update


# ufunc for z interpolation
# (from Jiarong)
# class interp1d_class():
#     def __init__(self, znew, fill_value):
#         self.znew = znew
#         self.fill_value = fill_value
#     def __call__(self, x, y):
#         f = interp1d(x, y, kind='linear', fill_value=self.fill_value, bounds_error=False)
#         return f(self.znew)
#
#
# ''' fill_value: array-like or (array-like, array_like) or 'extrapolate' '''
# interpz = lambda znew, z, ds, fill_value: xr.apply_ufunc (
#     interp1d_class(znew, fill_value),
#     #lambda x, y: interpolate_1d(x, y, znew),  # The function to apply if interpolate_1d is not defined as a class
#     z,  # Original vertical coordinates
#     ds,  # Data (Dataarray or Dataset) to interpolate
#     input_core_dims=[['zl'], ['zl']],  # Core dimensions for each input
#     output_core_dims=[['zl']],  # Core dimensions for the output
#     exclude_dims=set(('zl',)),
#     dask_gufunc_kwargs={'output_sizes':{'zl':len(znew)}},
#     output_dtypes=['float32'],
#     vectorize=True,  # Enable vectorization
#     dask="parallelized",  # Parallelize using Dask if the data is large
# )
#


def interp_profile(z_prof, data_prof, znew, fill_value):
    """
        Interpolate a single profile. z_prof and data_prof are 1D numpy arrays.
    INPUTS:
        z_prof:
        data_prof:
        znew:
        fill_value:
    OUTPUTS:
        numpy array
    """
    return np.interp(znew, z_prof, data_prof, left=fill_value, right=fill_value)


def interpz(z, data, znew, fill_value):
    """
        Wrapper of 'interp_profile' for a // use with xarray/dask.
        Interpolate data, located at points z on points znew.
        The fill_value is used when znew is out the range of z.

        z and data are typically 4D with dimensions such as [t,level,y,x].

    INPUTS:
        z: xr.DataArray, N-dimensions array of the position of data
        data: xr.DataArray, N-dimensions array of the data to interpolate
        znew: numpy array, 1D array position to interpolate data on
    OUTPUTS:
        xr.DataArray: the data variable interpolated at znew.

    NOTE:
        This function doesnt trigger compilation.
    """
    return xr.apply_ufunc(
        interp_profile,
        z,
        data,  # both (time, y, x, zl)
        kwargs={"znew": znew, "fill_value": fill_value},
        input_core_dims=[["level"], ["level"]],  # operate along zl
        output_core_dims=[["znew"]],  # output has new dim
        exclude_dims=set(("level",)),  # zl disappears
        dask="parallelized",
        vectorize=True,  # loop over time,y,x
        output_dtypes=[float],
        dask_gufunc_kwargs={"output_sizes": {"znew": len(znew)}},
    )


def compute_us_Kenyon1969(phi_k, k, z):
    """
    IN:
        phi_k: azimuth integrated spectrum (see 'get_spec_1D' from libpy/fftlib)
        k: wavenumber array
        z: 1D depth array

    OUT:
        float, Stokes drift at z

    REFERENCES
        -> wavenumber spectrum expression
        Wu, J., Popinet, S., & Deike, L. (2023). Breaking wave field statistics
        with a multi-layer model. Journal of Fluid Mechanics, 968, A12.
        https://doi.org/10.1017/jfm.2023.522

        -> Frequency spectrum expression
        Kenyon, K. E. (1969). Stokes drift for random gravity waves. Journal of
        Geophysical Research, 74(28), 6991–6994.
        https://doi.org/10.1029/JC074i028p06991
    """
    g = 9.81
    us = np.zeros(len(z))
    dk = np.roll(k, -1) - k
    for i in range(len(z)):
        us[i] = (
            2 * g ** (1 / 2) * np.sum(k ** (3 / 2) * phi_k * np.exp(2 * k * z[i]) * dk)
        )
    return us
