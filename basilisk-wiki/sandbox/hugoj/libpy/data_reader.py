import xarray as xr
import numpy as np
from xgcm import Grid
from tools import build_z_ds


# read netcdf, set up for xgcm
def read_bas_data(filename, chunks="auto", dtype="float32"):
    """
    This function reads the output of Basilisk (using bderembl/libs/netcdf_pas.h)
        and return a dataset with xgcm coordinates to allow for easy differentiation

    INPUT:
        filename: a string where the .nc is
    OUPUT:
        dataset: a xr.Dataset
    """
    ds = xr.open_dataset(filename, chunks=chunks)

    # building z and left side of z
    ds = build_z_ds(ds, dtype)

    # check is 2D or 3D
    has_y = y_is_present(ds)

    # adding left side coordinates
    #   and z and z_l
    dx = (ds.x[1] - ds.x[0]).values
    coords = {
        "x_l": (["x_l"], ds.x.data - dx / 2),
        "level_l": (["level_l"], ds.level.data - 0.5),
    }
    if has_y:
        dy = (ds.y[1] - ds.y[0]).values
        coords["y_l"] = (["y_l"], ds.y.data - dy / 2)

    ds = ds.assign_coords(coords)
    ds = ds.rename({"w": "u.z"})

    # xgcm grid
    grid = build_grid(ds)

    # fix: sometimes Basilisk simulation has 2 times the initial timestamp.
    #       This removes the first one so that .sel() works properly
    if ds.time[0] == ds.time[1]:
        ds = ds.isel(time=slice(1, len(ds.time)))

    return ds, grid


def read_data(filename, chunks="auto", dtype="float32"):
    return read_bas_data(filename, chunks, dtype)


def y_is_present(ds):
    has_y = True
    if "y" in ds["eta"].dims:
        if len(ds.y) <= 1:
            has_y = False
    else:
        has_y = False
    return has_y


def build_grid(ds, zvar="level"):
    # xgcm grid
    has_y = y_is_present(ds)
    coords = {
        "X": {"center": "x", "left": "x_l"},
        "Z": {"center": zvar, "left": zvar + "_l"},
    }
    padding = {"X": "periodic", "Z": "fill"}
    if has_y:
        coords["Y"] = {"center": "y", "left": "y_l"}
        padding["Y"] = "periodic"

    grid = Grid(
        ds,
        coords=coords,
        autoparse_metadata=False,
        padding=padding,
        fill_value={"Z": 0},
    )
    return grid
