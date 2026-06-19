"""Helper functions for the linear-regression exercise (Python port).

This is the Python counterpart of the R scripts in the "functions/" folder
(resample.R, asP.R, lagVec.R, setpar.R, aoi.R). They are collected in one module
here; import what you need with e.g.

    from functions import resampleDF, asP, lagVec, setpar
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# asP: convenient conversion of a string (or Timestamp) to a pandas Timestamp
# ---------------------------------------------------------------------------
def asP(timeVal, tz="GMT"):
    return pd.Timestamp(timeVal)


# ---------------------------------------------------------------------------
# lagVec: shift (lag) a vector, padding with NaN. Positive lag delays the
# series (x_{t-lag}); negative lag shifts it forward. Same as lagVec.R.
# ---------------------------------------------------------------------------
def lagVec(x, lag):
    x = np.asarray(x, dtype=float)
    n = len(x)
    out = np.full(n, np.nan)
    if lag > 0:
        out[lag:] = x[:n - lag]
    elif lag < 0:
        k = -lag
        out[:n - k] = x[k:]
    else:
        out = x.copy()
    return out


# ---------------------------------------------------------------------------
# resampleDF: resample a data frame to a fixed sample period Ts (in seconds),
# taking the mean of each period. Port of resample.R.
#   - Time points represent the past period; startTime is the left limit of
#     the first sample period (observations with startTime < t <= endTime).
#   - meanNaRm=False (default) means a period with any NaN becomes NaN, exactly
#     like mean(..., na.rm=FALSE) in R.
#   - The returned time points are the right end of each interval.
# ---------------------------------------------------------------------------
def resampleDF(X, Ts, startTime, endTime=None, timeName="t",
               includeNA=True, quantizeTime=True, meanNaRm=False):
    X = X.copy()
    t = pd.to_datetime(X[timeName])
    startTime = pd.Timestamp(startTime)
    if endTime is None:
        endTime = t.iloc[-1]
    endTime = pd.Timestamp(endTime)

    # Cut out the time period and drop rows with a missing time stamp
    mask = (t > startTime) & (t <= endTime) & t.notna()
    X = X.loc[mask].copy()
    t = t.loc[mask]

    # Assign each observation to an interval: iSplit = ceil(elapsed / Ts)
    elapsed = (t - startTime).dt.total_seconds().to_numpy()
    X["_iSplit"] = np.ceil(elapsed / Ts).astype(int)

    valcols = [c for c in X.columns if c not in (timeName, "_iSplit")]
    if meanNaRm:
        res = X.groupby("_iSplit")[valcols].mean()
    else:
        # na.rm=FALSE: a period with any NaN becomes NaN
        res = X.groupby("_iSplit")[valcols].agg(lambda s: s.mean(skipna=False))

    if includeNA:
        # Include empty intervals (as NaN rows)
        nfull = int(np.ceil((endTime - startTime).total_seconds() / Ts))
        res = res.reindex(range(1, nfull + 1))

    res = res.reset_index()
    if quantizeTime:
        # Set the time points to the right end of each interval
        res[timeName] = startTime + pd.to_timedelta(res["_iSplit"] * Ts, unit="s")
    res = res.drop(columns="_iSplit")

    # Put the time column first
    cols = [timeName] + [c for c in res.columns if c != timeName]
    return res[cols].reset_index(drop=True)


# ---------------------------------------------------------------------------
# setpar: create a stacked column of time-series axes (sharing the x-axis),
# the matplotlib analog of setpar("ts", mfrow=c(n,1)) in setpar.R. Returns the
# figure and an array of axes to plot into.
# ---------------------------------------------------------------------------
def setpar(nrow, figsize=(8, 6)):
    fig, axes = plt.subplots(nrow, 1, sharex=True, figsize=figsize)
    fig.subplots_adjust(hspace=0)
    return fig, np.atleast_1d(axes)


# ---------------------------------------------------------------------------
# Solar geometry (port of the relevant chain in aoi.R), used in the Example to
# project the global radiation to a vertical surface. Angles in degrees in,
# elevation returned in radians (as in the R aoiSunElevationDeg).
# ---------------------------------------------------------------------------
def _to_rad(angle):
    return angle / 180 * np.pi


def _equation_of_time(time):
    # time: pandas datetime Series. R uses POSIXlt$yday (0-based day of year)
    day = time.dt.dayofyear - 1
    b = _to_rad((360 / 365) * (day - 81))
    return 9.87 * np.sin(2 * b) - 7.53 * np.cos(b) - 1.5 * np.sin(b)


def _local_solar_time(time, longitude_deg):
    # 4 minutes per degree of longitude, plus the equation of time (minutes)
    shift_min = 4 * longitude_deg + _equation_of_time(time)
    return time + pd.to_timedelta(shift_min * 60, unit="s")


def _sun_hour_angle(time, longitude_deg):
    lst = _local_solar_time(time, longitude_deg)
    tod = lst.dt.hour + lst.dt.minute / 60 + lst.dt.second / 3600
    return _to_rad(15 * (tod - 12))


def _sun_declination(time):
    day = time.dt.dayofyear  # R uses yday+1
    return np.arcsin(np.sin(_to_rad(23.45)) * np.sin(_to_rad((360 / 365) * (day - 81))))


def aoiSunElevationDeg(time, latitude, longitude):
    lat = _to_rad(latitude)
    decl = _sun_declination(time)
    ha = _sun_hour_angle(time, longitude)
    return np.arcsin(np.cos(ha) * np.cos(decl) * np.cos(lat) + np.sin(decl) * np.sin(lat))
