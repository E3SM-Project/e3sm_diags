"""Build the HadISST1.1 time series used as E3SM Diags reference data.

This replaces the two-step cdms2 workflow used for ``HadISST/sst_187001_201712.nc``
(``fix_HadISST_timebounds_sic_mask.py`` followed by the time-series part of
``create_HadISST_climo.sh``) and extends the record to the latest month the
Met Office has published. The processing is the same:

1. Mask SST wherever there is sea ice (``sic > 0``) and where the Met Office
   sea-ice flag (-1000) is set. Land is already missing in the source.
2. Replace the overlapping time bounds of the source with calendar-month
   bounds, and place each time stamp at the middle of its month.
3. Flip latitude so it is ascending.
4. Write one file per variable for the whole record, with ``time`` as the
   record (unlimited) dimension, which NCO tools such as ``ncrcat`` need.

The sea-ice concentration is written as well (unmasked, as a fraction).

Source data (Met Office Hadley Centre HadISST 1.1, updated monthly):
    https://www.metoffice.gov.uk/hadobs/hadisst/data/download.html
    HadISST_sst.nc.gz and HadISST_ice.nc.gz, gunzipped into ``original_data/``.

Usage:
    python create_HadISST1.1_timeseries.py \
        --original-data <path>/HadISST1.1/original_data \
        --output-dir <path>/HadISST1.1/time_series [--end 2026-09]

Outputs, in the layout of ``obs_for_e3sm_diags/time-series/<dataset>/``:
    sst_<YYYYMM>_<YYYYMM>.nc   SST in degC, ice and land missing
    sic_<YYYYMM>_<YYYYMM>.nc   sea-ice area fraction (1), land missing

Existing outputs are never overwritten.
"""

import argparse
import datetime
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr

TIME_UNITS = "days since 1870-01-01 00:00:00"
TIME_ORIGIN = pd.Timestamp("1870-01-01")
FILL_VALUE = np.float32(1.0e20)
# The Met Office marks sea-ice-covered SST cells with -1000.
ICE_FLAG_THRESHOLD = -999.0


def _month_bounds(time: xr.DataArray) -> tuple:
    """Return month-start/month-end bounds and mid-month times, in days."""
    months = pd.DatetimeIndex(time.values).to_period("M")
    start = months.to_timestamp(how="start")
    end = start + pd.offsets.MonthBegin(1)
    start_days = (start - TIME_ORIGIN).days
    end_days = (end - TIME_ORIGIN).days
    bounds = np.stack([start_days, end_days], axis=1).astype("float64")
    mid = bounds.mean(axis=1)

    return mid, bounds


def _open(path: str, end: str | None) -> xr.Dataset:
    ds = xr.open_dataset(path, mask_and_scale=True)
    ds = ds.drop_vars("time_bnds", errors="ignore")
    if end is not None:
        ds = ds.sel(time=slice(None, end))

    return ds


def _fix_coords(ds: xr.Dataset, history: str) -> xr.Dataset:
    """Monthly time bounds, ascending latitude and 1-degree lat/lon bounds."""
    mid, bounds = _month_bounds(ds["time"])
    ds = ds.assign_coords(time=("time", mid)).sortby("latitude")

    ds["time_bnds"] = (("time", "bnds"), bounds)
    lat = ds["latitude"].values.astype("float64")
    lon = ds["longitude"].values.astype("float64")
    ds["latitude_bnds"] = (("latitude", "bnds"), np.stack([lat - 0.5, lat + 0.5], 1))
    ds["longitude_bnds"] = (
        ("longitude", "bnds"),
        np.stack([lon - 0.5, lon + 0.5], 1),
    )

    ds["time"].attrs = {
        "standard_name": "time",
        "long_name": "Time",
        "bounds": "time_bnds",
        "units": TIME_UNITS,
        "calendar": "standard",
    }
    ds["latitude"].attrs.update(axis="Y", bounds="latitude_bnds")
    ds["longitude"].attrs.update(axis="X", bounds="longitude_bnds")
    ds.attrs["history"] = f"{history}\n{ds.attrs.get('history', '')}".strip()

    return ds


def _write(ds: xr.Dataset, var: str, output_dir: str) -> str:
    months = pd.to_datetime(ds["time"].values, unit="D", origin=TIME_ORIGIN)
    months = months.to_period("M")
    period = f"{months[0].strftime('%Y%m')}_{months[-1].strftime('%Y%m')}"
    out = os.path.join(output_dir, f"{var}_{period}.nc")
    if os.path.exists(out):
        sys.exit(f"Refusing to overwrite {out}")

    encoding = {name: {"_FillValue": None} for name in ds.variables}
    encoding[var] = {
        "_FillValue": FILL_VALUE,
        "dtype": "float32",
        "zlib": True,
        "complevel": 1,
    }
    ds[var].attrs["missing_value"] = FILL_VALUE

    tmp = out + ".tmp"
    ds.to_netcdf(
        tmp, format="NETCDF4_CLASSIC", encoding=encoding, unlimited_dims=["time"]
    )
    os.replace(tmp, out)
    print("wrote", out)

    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument(
        "--original-data",
        required=True,
        help="Directory holding HadISST_sst.nc and HadISST_ice.nc",
    )
    parser.add_argument("--output-dir", required=True)
    parser.add_argument(
        "--end",
        default=None,
        help="Last month to include, YYYY-MM (default: all months in the source)",
    )
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    history = (
        f"{datetime.date.today()}: created by "
        "e3sm_diags/analysis_data_preprocess/create_HadISST1.1_timeseries.py from "
        "Met Office HadISST_sst.nc and HadISST_ice.nc (SST masked where sic > 0)"
    )

    sst_ds = _open(os.path.join(args.original_data, "HadISST_sst.nc"), args.end)
    ice_ds = _open(os.path.join(args.original_data, "HadISST_ice.nc"), args.end)
    if not np.array_equal(sst_ds["time"].values, ice_ds["time"].values):
        sys.exit("HadISST_sst.nc and HadISST_ice.nc cover different months")

    sic = ice_ds["sic"]
    sst = sst_ds["sst"]
    sst = sst.where((sst > ICE_FLAG_THRESHOLD) & ~(sic > 0))
    sst.attrs = sst_ds["sst"].attrs
    sst.attrs.pop("_FillValue", None)
    sst.attrs.pop("missing_value", None)

    sic.attrs.pop("_FillValue", None)
    sic.attrs.pop("missing_value", None)

    sst_out = _fix_coords(sst_ds.drop_vars("sst").assign(sst=sst), history)
    sic_out = _fix_coords(ice_ds.drop_vars("sic").assign(sic=sic), history)

    _write(sst_out, "sst", args.output_dir)
    _write(sic_out, "sic", args.output_dir)


if __name__ == "__main__":
    main()
