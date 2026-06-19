"""Helper functions for the AR(MA)X test-box exercise (Python port).

Python counterpart of the R "functions/" folder (readdatabox.R, lagMat.R,
lagVec.R, resample.R, setpar.R, acfccfPlot.R, tsPlots.R, stepResponseARX.R,
HLC.Ph.ARX.R) and estimateARMAX.R (here mapped to statsmodels SARIMAX).

NOTE on naming: R uses lagged column names like "Ph.l1". The dot is not allowed
in Python/patsy formula variable names, so the Python port uses underscores,
"Ph_l1", "Te_l0", etc. Both the .R and the .py scripts read the same data file,
databox.csv (originally exported from databox.rda).
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from statsmodels.graphics.tsaplots import plot_acf


# ---------------------------------------------------------------------------
# lagVec / lagMat: shift a vector / build lagged columns (lagVec.R, lagMat.R)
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


def lagMat(x, lags):
    return np.column_stack([lagVec(x, k) for k in lags])


# ---------------------------------------------------------------------------
# resampleDF: resample to a fixed period Ts (seconds), mean of each period.
# Port of resample.R (see the linear-regression exercise for full comments).
# ---------------------------------------------------------------------------
def resampleDF(X, Ts, startTime, endTime=None, timeName="t",
               includeNA=True, quantizeTime=True, meanNaRm=False):
    X = X.copy()
    t = pd.to_datetime(X[timeName])
    startTime = pd.Timestamp(startTime)
    if endTime is None:
        endTime = t.iloc[-1]
    endTime = pd.Timestamp(endTime)
    mask = (t > startTime) & (t <= endTime) & t.notna()
    X = X.loc[mask].copy()
    t = t.loc[mask]
    elapsed = (t - startTime).dt.total_seconds().to_numpy()
    X["_iSplit"] = np.ceil(elapsed / Ts).astype(int)
    valcols = [c for c in X.columns if c not in (timeName, "_iSplit")]
    if meanNaRm:
        res = X.groupby("_iSplit")[valcols].mean()
    else:
        res = X.groupby("_iSplit")[valcols].agg(lambda s: s.mean(skipna=False))
    if includeNA:
        nfull = int(np.ceil((endTime - startTime).total_seconds() / Ts))
        res = res.reindex(range(1, nfull + 1))
    res = res.reset_index()
    if quantizeTime:
        res[timeName] = startTime + pd.to_timedelta(res["_iSplit"] * Ts, unit="s")
    res = res.drop(columns="_iSplit")
    cols = [timeName] + [c for c in res.columns if c != timeName]
    return res[cols].reset_index(drop=True)


# ---------------------------------------------------------------------------
# setpar: stacked column of time-series axes (analog of setpar("ts",...))
# ---------------------------------------------------------------------------
def setpar(nrow, figsize=(8, 7)):
    fig, axes = plt.subplots(nrow, 1, sharex=True, figsize=figsize)
    fig.subplots_adjust(hspace=0)
    return fig, np.atleast_1d(axes)


# ---------------------------------------------------------------------------
# readdatabox: read and pre-process the test-box data (port of readdatabox.R).
# Reads databox.csv, resamples to sp-minute averages and builds lagged columns
# Ph_l0..Ph_lnlags, Ti_l*, Te_l*, Gv_l*, Ws_l*, Wd_l*, WsTe_l*.
# ---------------------------------------------------------------------------
def readdatabox(sp=60, nlags=6, path="databox.csv"):
    X = pd.read_csv(path)
    X["t"] = pd.to_datetime(X["t"])
    # Resample, note time points are in the end of the averaging periods
    start = X["t"].iloc[0].floor("h")
    X = resampleDF(X, sp * 60, start)
    X["tod"] = (X["t"] - X["t"].dt.normalize()).dt.total_seconds() / 3600
    # Change name of the heat input
    X = X.rename(columns={"Qi": "Ph"})
    # Internal air temperature as the average of the two measured temperatures
    X["Ti"] = (X["Ti.down"] + X["Ti.up"]) / 2
    # Lagged versions of the output and the inputs
    for base in ["Ph", "Ti", "Te", "Gv"]:
        for k in range(nlags + 1):
            X[f"{base}_l{k}"] = lagVec(X[base].to_numpy(), k)
    # Wind speed (WV) and wind direction (WD), and wind speed times external temperature
    for k in range(nlags + 1):
        X[f"Ws_l{k}"] = lagVec(X["WV"].to_numpy(), k)
        X[f"Wd_l{k}"] = lagVec(X["WD"].to_numpy(), k)
        X[f"WsTe_l{k}"] = lagVec((X["WV"] * X["Te_l0"]).to_numpy(), k)
    # Remove the first nlags rows (they are NaN from the lagging)
    X = X.iloc[nlags:].reset_index(drop=True)
    return X


# ---------------------------------------------------------------------------
# Cross-correlation (R-style ccf for non-negative lags) and the ACF/CCF plot
# ---------------------------------------------------------------------------
def _residuals(fit, X):
    """Residuals aligned to the rows of X (NaN where a row was not used)."""
    return pd.Series(fit.resid, index=getattr(fit.resid, "index", X.index)) \
        .reindex(X.index).to_numpy()


def ccf(x, y, lag_max=50):
    """Sample cross-correlation r_xy(k)=corr(x[t+k], y[t]) for k=0..lag_max,
    same convention as the positive lags of R's ccf()."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    m = ~(np.isnan(x) | np.isnan(y))
    x, y = x[m], y[m]
    n = len(x)
    xm = x - x.mean()
    ym = y - y.mean()
    sx = np.sqrt(np.mean(xm ** 2))
    sy = np.sqrt(np.mean(ym ** 2))
    lags = np.arange(0, lag_max + 1)
    r = np.array([np.sum(xm[k:] * ym[:n - k]) for k in lags]) / (n * sx * sy)
    return lags, r


def _ccf_plot(ax, x, y, lag_max=50, title=""):
    lags, r = ccf(x, y, lag_max)
    n = np.sum(~(np.isnan(x) | np.isnan(y)))
    ax.vlines(lags, 0, r)
    ax.axhline(0, color="black", lw=0.8)
    ci = 1.96 / np.sqrt(n)
    ax.axhline(ci, color="tab:blue", ls="--")
    ax.axhline(-ci, color="tab:blue", ls="--")
    ax.set_ylim(-0.5, 0.5)
    ax.set_ylabel("CCF")
    ax.set_title(title)


def acfccfPlot(fit, X):
    """ACF of the residuals and CCF of residuals with Te and Gv (acfccfPlot.R)."""
    eps = _residuals(fit, X)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4))
    plot_acf(eps[~np.isnan(eps)], lags=50, ax=axes[0], title="ACF(eps)")
    _ccf_plot(axes[1], eps, X["Te_l0"].to_numpy(), 50, "CCF(eps,Te)")
    _ccf_plot(axes[2], eps, X["Gv_l0"].to_numpy(), 50, "CCF(eps,Gv)")
    fig.tight_layout()
    return fig


def tsPlots(fit, X):
    """Time-series plots of the residuals and the series (tsPlots.R)."""
    eps = _residuals(fit, X)
    fig, axes = setpar(5)
    axes[0].plot(X["t"], eps); axes[0].set_ylim(-30, 30); axes[0].set_ylabel("eps")
    axes[1].plot(X["t"], X["Ti_l0"], color="green"); axes[1].set_ylabel("Ti"); axes[1].set_ylim(24.3, 28.3)
    axes[2].plot(X["t"], X["Te_l0"], color="blue"); axes[2].set_ylabel("Ta")
    axes[3].plot(X["t"], X["Gv"]); axes[3].set_ylabel("Gv")
    axes[4].plot(X["t"], X["Ph_l0"]); axes[4].set_ylim(0, 110); axes[4].set_ylabel("Ph")
    axes[4].plot(X["t"], X["Ph_l0"] - eps, color="red")
    return fig


# ---------------------------------------------------------------------------
# stepResponseARX: step response of the estimated transfer function for one
# input, and the time constants (stepResponseARX.R)
# ---------------------------------------------------------------------------
def stepResponseARX(fit, X, inputName="Te", outputName="Ph", plot=True):
    names = list(fit.params.index)
    sp = (X["t"].iloc[1] - X["t"].iloc[0]).total_seconds() / 3600.0
    # Roots of the characteristic polynomial of the AR (output) part
    coefOut = fit.params[[n for n in names if n.startswith(outputName)]].to_numpy()
    roots = np.roots(np.concatenate([[1.0], -coefOut]))
    timeconstants = sp * -1.0 / np.log(np.abs(roots))
    print(f"Sample period in hours: {sp}")
    print("Stable system if abs(roots) < 1:", np.round(np.abs(roots), 3))
    print("Time constants in hours:", np.round(timeconstants, 3))
    # Coefficients of the input polynomial
    coefIn = fit.params[[n for n in names if n.startswith(inputName)]].to_numpy()
    # Simulate the step response
    inp = np.concatenate([np.zeros(10), np.ones(50)])
    out = np.zeros(len(inp))
    p, q = len(coefOut), len(coefIn)
    for i in range(10, len(inp)):
        out[i] = (sum(coefOut[j] * out[i - 1 - j] for j in range(p))
                  + sum(coefIn[j] * inp[i - j] for j in range(q)))
    if plot:
        tHours = (np.arange(len(inp)) - 10) * sp
        plt.figure()
        plt.step(tHours, inp, where="post", color="black", label=inputName)
        plt.step(tHours, out, where="post", color="red", label="Ph")
        plt.title(f"Step response for {inputName}")
        plt.xlabel("hours")
        plt.ylabel("Input and output")
        plt.legend(loc="upper right")
    return timeconstants, out


# ---------------------------------------------------------------------------
# HLC.Ph.ARX: HLC- and gA-value (with uncertainty) from an ARX fit with heat as
# output, using the minimum-variance weighting of the Ti- and Te-based estimates
# (HLC.Ph.ARX.R)
# ---------------------------------------------------------------------------
def HLC_Ph_ARX(fit):
    params = fit.params
    names = list(params.index)
    V = np.asarray(fit.cov_params())
    npar = len(names)
    coef = params.to_numpy()

    def idx(prefix):
        return [i for i, n in enumerate(names) if n.startswith(prefix)]

    iTi, iTe, iPh, iGv = idx("Ti_"), idx("Te_"), idx("Ph_"), idx("Gv")

    ThetaQ1 = 1.0 - coef[iPh].sum()      # sum(c(1, -coef_Ph))
    ThetaTi1 = coef[iTi].sum()
    ThetaTe1 = coef[iTe].sum()
    ThetaGv1 = coef[iGv].sum()

    U1 = ThetaTi1 / ThetaQ1
    U2 = -ThetaTe1 / ThetaQ1

    jac = np.zeros((2, npar))
    for i in iPh:
        jac[0, i] = ThetaTi1 / ThetaQ1 ** 2
        jac[1, i] = -ThetaTe1 / ThetaQ1 ** 2
    for i in iTi:
        jac[0, i] = 1.0 / ThetaQ1
    for i in iTe:
        jac[1, i] = -1.0 / ThetaQ1

    VUs = jac @ V @ jac.T
    lam = (VUs[1, 1] - VUs[0, 1]) / (VUs[0, 0] + VUs[1, 1] - 2 * VUs[0, 1])
    Uc = lam * U1 + (1 - lam) * U2
    sd_U = np.sqrt((VUs[0, 0] * VUs[1, 1] - VUs[0, 1] ** 2)
                   / (VUs[0, 0] + VUs[1, 1] - 2 * VUs[0, 1]))

    # gA value: g = B3/B2 with B2 = sum(c(-1, coef_Ph)) = -ThetaQ1, B3 = sum(coef_Gv)
    B2 = -ThetaQ1
    B3 = ThetaGv1
    g = B3 / B2
    jacg = np.zeros(npar)
    for i in iGv:
        jacg[i] = B2
    for i in iPh:
        jacg[i] = -B3
    jacg = jacg / B2 ** 2
    sd_g = np.sqrt(jacg @ V @ jacg)

    return {"HLC1": U1, "HLC2": U2, "HLC": Uc, "sd_HLC": sd_U, "gA": g, "sd_gA": sd_g}


# ---------------------------------------------------------------------------
# estimateARMAX: ARMAX(pAR, pMA) with exogenous inputs, the Python analog of the
# marima-based estimateARMAX.R. Mapped to statsmodels SARIMAX. The fit object is
# wrapped so HLC_Ph_ARX / stepResponseARX can be applied (ARX-style coefficient
# names Ph_l1.., <input>_l0). The estimator differs from marima, so the numbers
# are the SARIMAX equivalent, not a line-by-line reproduction.
# ---------------------------------------------------------------------------
class _ARXWrap:
    def __init__(self, params, cov, resid, sarimax):
        self.params = params
        self._cov = cov
        self.resid = resid
        self.sarimax = sarimax  # the underlying SARIMAX results (summary, etc.)

    def cov_params(self):
        return pd.DataFrame(self._cov, index=self.params.index, columns=self.params.index)

    def summary(self):
        return self.sarimax.summary()


def estimateARMAX(X, outName="Ph", inNames=("Ti", "Te", "Gv"), pAR=1, pMA=1):
    from statsmodels.tsa.statespace.sarimax import SARIMAX
    inNames = list(inNames)
    # A true ARMAX is y_t = sum phi_k y_{t-k} + sum omega x_t + e_t + sum theta_j e_{t-j}.
    # We get exactly this by putting the lagged output Ph_l1.. and the inputs as
    # explicit regressors (exog) and letting SARIMAX model only the MA part,
    # order=(0,0,pMA). The exog coefficients are then the AR (Ph_l*) and input
    # coefficients in ARX naming, so HLC_Ph_ARX / stepResponseARX apply directly.
    # (Using SARIMAX order=(pAR,0,pMA) with exog instead would fit a different
    #  model, regression with ARMA errors, where the AR acts on the residuals.)
    exog_cols = [f"{outName}_l{k}" for k in range(1, pAR + 1)] + [f"{nm}_l0" for nm in inNames]
    endog = X[f"{outName}_l0"].astype(float).reset_index(drop=True)
    exog = X[exog_cols].astype(float).reset_index(drop=True)
    res = SARIMAX(endog, exog=exog, order=(0, 0, pMA), trend="n",
                  enforce_invertibility=False).fit(disp=False)
    pser = res.params[exog_cols]
    cov = res.cov_params().loc[exog_cols, exog_cols].to_numpy()
    resid = pd.Series(np.asarray(res.resid), index=X.index)
    return _ARXWrap(pser, cov, resid, res)
