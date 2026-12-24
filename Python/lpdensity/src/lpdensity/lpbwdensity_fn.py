#!/usr/bin/env python3
# -*- coding: utf-8 -*-

# ignore future warnings from pandas
import warnings

warnings.simplefilter(action="ignore", category=FutureWarning)

from functools import lru_cache
import numpy as np
from scipy.stats import norm
import sympy
from sympy.abc import x, y
import math
import scipy.integrate as integrate
from numpy.linalg import inv
import scipy.optimize as optimize
import statistics as stat
import pandas as pd


# Match R's integrate() and optimize() defaults. The DPI pilot fits depend on
# these moments, including the triangular kernel values tabulated in Stata.
_REFERENCE_TOL = np.finfo(float).eps ** 0.25


def _minimize_bandwidth(objective, data):
    return optimize.minimize_scalar(
        objective,
        bounds=(np.finfo(float).eps, np.ptp(data)),
        method="bounded",
        options={"xatol": _REFERENCE_TOL},
    ).x


def _fallback_bandwidth(data, grid, n_local_min, p):
    k = min(len(data), max(n_local_min, 20 + p + 1)) - 1
    return max(np.partition(np.abs(data - point), k)[k] for point in grid)


def _as_scalar_bandwidth(value):
    return float(np.asarray(value, dtype=float).reshape(-1)[0])


def _poly_frame(values, powers):
    values = np.asarray(values, dtype=float).reshape(-1, 1)
    powers = np.asarray(list(powers), dtype=int).reshape(1, -1)
    return pd.DataFrame(np.power(values, powers), columns=np.repeat(0, powers.size))


def __kernel_fn(a, h, kernel):
    if kernel == "triangular":
        kh = (1 - abs(a)) / h
    elif kernel == "uniform":
        kh = np.repeat(0.5 / h, len(a))
    else:
        kh = 0.75 * (1 - (a) ** 2) / h
    return kh


def __lpdensityUnique(x):
    values = np.asarray(x, dtype=float).reshape(-1)
    n = len(values)

    if n == 0:
        return {
            "unique": np.array([], dtype=float),
            "freq": np.array([], dtype=int),
            "index": np.array([], dtype=int),
        }
    if n == 1:
        return {"unique": values.copy(), "freq": np.array([1]), "index": np.array([0])}

    unique_mask = np.r_[values[1:] != values[:-1], True]
    unique = values[unique_mask]
    index = np.flatnonzero(unique_mask)
    freq = np.diff(np.r_[-1, index])

    return {"unique": unique, "freq": freq, "index": index}


# Internal function
# Gaussian derivatives
# Output matches R
def __normal_dgps(x_val, v, mean, sd):
    if v == 0:
        return norm.cdf(x_val, loc=mean, scale=sd)
    else:
        temp = sympy.exp(-((x - mean) ** 2) / (2 * sd**2)) / sympy.sqrt(
            2 * math.pi * sd**2
        )
        while v > 1:
            temp = sympy.diff(temp, x)
            v = v - 1
        return temp.evalf(subs={x: x_val})


# Generate S matrix
# Output matches R
def __Sgenerate(p, low=-1, up=1, kernel="triangular"):
    return _Sgenerate_cached(p, float(low), float(up), kernel).copy()


@lru_cache(maxsize=None)
def _Sgenerate_cached(p, low, up, kernel):
    S = np.zeros((p + 1, p + 1))
    for i in range(1, p + 2):
        for j in range(1, p + 2):
            if kernel == "uniform":
                integrand = lambda l: 0.5 * np.power(l, i + j - 2)
            elif kernel == "epanechnikov":
                integrand = lambda l: 0.75 * np.power(l, i + j - 2) * (1 - l**2)
            else:
                integrand = lambda l: (1 - abs(l)) * np.power(l, i + j - 2)

            S[i - 1, j - 1] = integrate.quad(integrand, low, up)[0]

    return S


# Generate T matrix
# Output matches R
def __Tgenerate(p, low=-1, up=1, kernel="triangular"):
    return _Tgenerate_cached(p, float(low), float(up), kernel).copy()


@lru_cache(maxsize=None)
def _Tgenerate_cached(p, low, up, kernel):
    S = np.zeros((p + 1, p + 1))
    for i in range(1, p + 2):
        for j in range(1, p + 2):
            if kernel == "uniform":
                integrand = lambda l: np.power(0.5, 2) * np.power(l, i + j - 2)
            elif kernel == "epanechnikov":
                integrand = lambda l: np.power(0.75 * (1 - l**2), 2) * np.power(
                    l, i + j - 2
                )
            else:
                integrand = lambda l: np.power(1 - abs(l), 2) * np.power(l, i + j - 2)

            S[i - 1, j - 1] = integrate.quad(integrand, low, up)[0]

    return S


# Generate C matrix
# Output matches R
def __Cgenerate(k, p, low=-1, up=1, kernel="triangular"):
    return _Cgenerate_cached(k, p, float(low), float(up), kernel).copy()


@lru_cache(maxsize=None)
def _Cgenerate_cached(k, p, low, up, kernel):
    C = np.zeros((p + 1, 1))
    for i in range(1, p + 2):
        if kernel == "uniform":
            integrand = lambda l: 0.5 * np.power(l, i + k - 1)
        elif kernel == "epanechnikov":
            integrand = lambda l: 0.75 * np.power(l, i + k - 1) * (1 - l**2)
        else:
            integrand = lambda l: (1 - abs(l)) * np.power(l, i + k - 1)

        C[i - 1, 0] = integrate.quad(integrand, low, up)[0]

    return C


# Generate G matrix
def __Ggenerate(p, low=-1, up=1, kernel="triangular"):
    return _Ggenerate_cached(p, float(low), float(up), kernel).copy()


@lru_cache(maxsize=None)
def _Ggenerate_cached(p, low, up, kernel):
    tol = {"epsabs": _REFERENCE_TOL, "epsrel": _REFERENCE_TOL}

    def kernel_product(x, y):
        if kernel == "uniform":
            return 0.25
        if kernel == "epanechnikov":
            return 0.75**2 * (1 - x**2) * (1 - y**2)
        return (1 - abs(x)) * (1 - abs(y))

    G = np.zeros((p + 1, p + 1))
    for i in range(1, p + 2):
        for j in range(1, p + 2):

            def integrand_1(x, y):
                return x**i * y**(j - 1) * kernel_product(x, y)

            def integrand_2(x, y):
                return x**(i - 1) * y**j * kernel_product(x, y)

            def x_integral_1(y):
                return integrate.quad(integrand_1, low, y, args=(y,), **tol)[0]

            def x_integral_2(y):
                return integrate.quad(integrand_2, y, up, args=(y,), **tol)[0]

            G[i - 1, j - 1] = (
                integrate.quad(x_integral_1, low, up, **tol)[0]
                + integrate.quad(x_integral_2, low, up, **tol)[0]
            )

    return G


# MSE-ROT Bandwidth function
# matches R output
def __bw_ROT(
    data,
    grid,
    p,
    v,
    kernel,
    Cweights,
    Pweights,
    massPoints,
    stdVar,
    regularize,
    nLocalMin,
    nUniqueMin,
):
    n = len(data)
    ng = len(grid)

    dataUnique = np.unique(data)
    nUnique = len(dataUnique)

    if stdVar == True:
        center_temp = stat.mean(data)
        scale_temp = stat.stdev(data)
        data = (data - center_temp) / scale_temp
        dataUnique = (dataUnique - center_temp) / scale_temp
        grid = (grid - center_temp) / scale_temp

    # estimate normal reference model
    mean_hat = sum(Cweights * Pweights * data) / sum(Cweights * Pweights)
    sd_hat = np.sqrt(
        sum(Cweights * Pweights * (data - mean_hat) ** 2) / sum(Cweights * Pweights)
    )

    # normal quantities
    temp_1 = sympy.exp(-((x - mean_hat) ** 2) / (2 * sd_hat**2)) / sympy.sqrt(
        2 * math.pi * sd_hat**2
    )
    temp_2 = sympy.diff(temp_1, x)
    temp_3 = sympy.exp(-((x - mean_hat) ** 2) / (2 * sd_hat**2)) / sympy.sqrt(
        2 * math.pi * sd_hat**2
    )
    temp_4 = sympy.exp(-((x - mean_hat) ** 2) / (2 * sd_hat**2)) / sympy.sqrt(
        2 * math.pi * sd_hat**2
    )

    j = p + 1
    while j > 1:
        temp_3 = sympy.diff(temp_3, x)
        j = j - 1

    j = p + 2
    while j > 1:
        temp_4 = sympy.diff(temp_4, x)
        j = j - 1

    # bias estimate, no rate added, DGP constant
    bias_dgp = np.zeros((ng, 2))
    for j in range(ng):
        bias_dgp[j, 0] = (
            temp_3.evalf(subs={x: grid[j]}) / math.factorial(p + 1) * math.factorial(v)
        )
        bias_dgp[j, 1] = temp_4.evalf(subs={x: grid[j]}) / math.factorial(
            p + 2
        ) * math.factorial(v) + bias_dgp[j, 0] * temp_2.evalf(
            subs={x: grid[j]}
        ) / temp_1.evalf(subs={x: grid[j]})

    # bias estimate, no rate added, kernel constant
    S = __Sgenerate(p=p, low=-1, up=1, kernel=kernel)
    C1 = __Cgenerate(k=p + 1, p=p, low=-1, up=1, kernel=kernel)
    C2 = __Cgenerate(k=p + 2, p=p, low=-1, up=1, kernel=kernel)
    variance_matrix = (
        __Ggenerate(p, kernel=kernel) if v > 0 else __Tgenerate(p, kernel=kernel)
    )
    S_inv = inv(S)
    bias_dgp[:, 0] *= (S_inv @ C1)[v, 0]
    bias_dgp[:, 1] *= (S_inv @ C2)[v, 0]

    # variance estimate, sample size added
    sd_dgp = np.zeros((ng, 1))
    if v > 0:
        for j in range(ng):
            temp_1eval = np.array(temp_1.evalf(subs={x: grid[j]}), dtype=np.float64)
            sd_dgp[j, 0] = math.factorial(v) * np.sqrt(temp_1eval / n)
    else:
        for j in range(ng):
            # this comes from a higher-order variance expansion. See Lemma 4 in the Appendix of Cattaneo, Jansson and Ma (2019a)
            sd_dgp[j, 0] = np.sqrt(
                norm.cdf(grid[j], loc=mean_hat, scale=sd_hat)
                * (1 - norm.cdf(grid[j], loc=mean_hat, scale=sd_hat))
                / norm.pdf(grid[j], loc=mean_hat, scale=sd_hat)
                / (0.5 * (n**2))
            )

    sd_dgp *= np.sqrt(abs((S_inv @ variance_matrix @ S_inv)[v, v]))

    # bandwidth
    h = np.zeros((ng, 1))
    for j in range(ng):
        if v > 0:
            opt_f = lambda a: np.power(a, 2 * p + 2 - 2 * v) * (
                bias_dgp[j, 0] + a * bias_dgp[j, 1]
            ) ** 2 + sd_dgp[j, 0] ** 2 / np.power(a, 2 * v - 1)
        else:
            opt_f = (
                lambda a: np.power(a, 2 * p + 2 - 2 * v)
                * (bias_dgp[j, 0] + a * bias_dgp[j, 1]) ** 2
                + sd_dgp[j, 0] ** 2 / a
            )
        h[j] = _minimize_bandwidth(opt_f, data)

    for j in range(ng):
        if np.isnan(h[j]):
            h[j] = _fallback_bandwidth(data, [grid[j]], nLocalMin, p)

        if regularize == True:
            if nLocalMin > 0:
                h[j] = max(h[j], np.sort(abs(data - grid[j]))[min(n, nLocalMin) - 1])
            if nUniqueMin > 0:
                h[j] = max(
                    h[j],
                    np.sort(abs(dataUnique - grid[j]))[min(nUnique, nUniqueMin) - 1],
                )

            h[j] = min(h[j], max(abs(dataUnique - grid[j])))

    if stdVar == True:
        h = h * scale_temp

    return h


# MSE-IROT Bandwidth function
# matches R output
def __bw_IROT(
    data,
    grid,
    p,
    v,
    kernel,
    Cweights,
    Pweights,
    massPoints,
    stdVar,
    regularize,
    nLocalMin,
    nUniqueMin,
):
    n = len(data)
    ng = len(grid)

    dataUnique = np.unique(data)
    nUnique = len(dataUnique)

    if stdVar == True:
        center_temp = stat.mean(data)
        scale_temp = stat.stdev(data)
        data = (data - center_temp) / scale_temp
        dataUnique = (dataUnique - center_temp) / scale_temp
        grid = (grid - center_temp) / scale_temp

    # estimate normal reference model
    mean_hat = sum(Cweights * Pweights * data) / sum(Cweights * Pweights)
    sd_hat = np.sqrt(
        sum(Cweights * Pweights * (data - mean_hat) ** 2) / sum(Cweights * Pweights)
    )

    # normal quantities
    temp_1 = sympy.exp(-((x - mean_hat) ** 2) / (2 * sd_hat**2)) / sympy.sqrt(
        2 * math.pi * sd_hat**2
    )
    temp_2 = sympy.diff(temp_1, x)
    temp_3 = sympy.exp(-((x - mean_hat) ** 2) / (2 * sd_hat**2)) / sympy.sqrt(
        2 * math.pi * sd_hat**2
    )
    temp_4 = sympy.exp(-((x - mean_hat) ** 2) / (2 * sd_hat**2)) / sympy.sqrt(
        2 * math.pi * sd_hat**2
    )

    j = p + 1
    while j > 1:
        temp_3 = sympy.diff(temp_3, x)
        j = j - 1

    j = p + 2
    while j > 1:
        temp_4 = sympy.diff(temp_4, x)
        j = j - 1

    # bias estimate, no rate added, DGP constant
    bias_dgp = np.zeros((ng, 2))
    for j in range(ng):
        bias_dgp[j, 0] = (
            temp_3.evalf(subs={x: grid[j]}) / math.factorial(p + 1) * math.factorial(v)
        )
        bias_dgp[j, 1] = temp_4.evalf(subs={x: grid[j]}) / math.factorial(
            p + 2
        ) * math.factorial(v) + bias_dgp[j, 0] * temp_2.evalf(
            subs={x: grid[j]}
        ) / temp_1.evalf(subs={x: grid[j]})

    # bias estimate, no rate added, kernel constant
    S = __Sgenerate(p=p, low=-1, up=1, kernel=kernel)
    C1 = __Cgenerate(k=p + 1, p=p, low=-1, up=1, kernel=kernel)
    C2 = __Cgenerate(k=p + 2, p=p, low=-1, up=1, kernel=kernel)
    variance_matrix = (
        __Ggenerate(p, kernel=kernel) if v > 0 else __Tgenerate(p, kernel=kernel)
    )
    S_inv = inv(S)
    bias_dgp[:, 0] *= (S_inv @ C1)[v, 0]
    bias_dgp[:, 1] *= (S_inv @ C2)[v, 0]

    # variance estimate, sample size added
    sd_dgp = np.zeros((ng, 1))
    if v > 0:
        for j in range(ng):
            temp_1eval = np.array(temp_1.evalf(subs={x: grid[j]}), dtype=np.float64)
            sd_dgp[j, 0] = math.factorial(v) * np.sqrt(temp_1eval / n)
    else:
        for j in range(ng):
            # this comes from a higher-order variance expansion. See Lemma 4 in the Appendix of Cattaneo, Jansson and Ma (2019a)
            sd_dgp[j, 0] = np.sqrt(
                norm.cdf(grid[j], loc=mean_hat, scale=sd_hat)
                * (1 - norm.cdf(grid[j], loc=mean_hat, scale=sd_hat))
                / norm.pdf(grid[j], loc=mean_hat, scale=sd_hat)
                / (0.5 * (n**2))
            )

    sd_dgp *= np.sqrt(abs((S_inv @ variance_matrix @ S_inv)[v, v]))

    # bandwidth
    if v > 0:
        opt_f = lambda a: np.power(a, 2 * p + 2 - 2 * v) * sum(
            (bias_dgp[:, 0] + a * bias_dgp[:, 1]) ** 2
        ) + sum(sd_dgp[:, 0] ** 2) / np.power(a, 2 * v - 1)
    else:
        opt_f = (
            lambda a: np.power(a, 2 * p + 2 - 2 * v)
            * sum((bias_dgp[:, 0] + a * bias_dgp[:, 1]) ** 2)
            + sum(sd_dgp[:, 0] ** 2) / a
        )

    h = _minimize_bandwidth(opt_f, data)

    if np.isnan(h):
        h = _fallback_bandwidth(data, grid, nLocalMin, p)

    if regularize == True:
        for j in range(ng):
            if nLocalMin > 0:
                h = max(h, np.sort(abs(data - grid[j]))[min(n, nLocalMin) - 1])
            if nUniqueMin > 0:
                h = max(
                    h, np.sort(abs(dataUnique - grid[j]))[min(nUnique, nUniqueMin) - 1]
                )

    h = min(h, max(abs(max(dataUnique) - min(grid)), abs(min(dataUnique) - max(grid))))

    if stdVar == True:
        h = h * scale_temp

    return h


def _influence_matrix(weighted_design, cdf, weights_normal, frequencies):
    """Center reverse cumulative design moments and return one row per observation."""
    n = len(weights_normal)
    center = cdf @ weighted_design / n
    tail = np.cumsum(weighted_design[::-1], axis=0)[::-1] / n
    if frequencies is not None and len(frequencies) < n:
        tail = np.repeat(tail, frequencies, axis=0)
    return (tail - center) * weights_normal[:, None]


def _dpi_g_matrix(design, kh, mask, pweights, cdf, weights_normal, v, frequencies):
    """Use the same pilot variance for pointwise and integrated DPI bandwidths."""
    n = len(cdf)
    if v == 0:
        return design.T @ (design * (pweights[mask] * kh**2)[:, None]) / n

    # Only in-window rows contribute to the sums, but every observation
    # contributes to the variance of the empirical distribution function.
    weighted = np.zeros((n, design.shape[1]))
    weighted[mask] = design * (kh * pweights[mask])[:, None]
    if frequencies is not None and len(frequencies) < n:
        ends = np.cumsum(frequencies)
        weighted = np.add.reduceat(weighted, ends - frequencies, axis=0)
        cdf = cdf[ends - 1]
    influence = _influence_matrix(weighted, cdf, weights_normal, frequencies)
    return influence.T @ influence / n


# MSE-optimal bandwidth


def __bw_MSE(
    data,
    grid,
    p,
    v,
    kernel,
    Cweights,
    Pweights,
    massPoints,
    stdVar,
    regularize,
    nLocalMin,
    nUniqueMin,
):
    ii = np.argsort(data, kind="stable")
    data = data[ii]
    Cweights = Cweights[ii]
    Pweights = Pweights[ii]
    n = len(data)
    ng = len(grid)

    dataUnique = __lpdensityUnique(data)
    freqUnique = dataUnique["freq"]
    indexUnique = dataUnique["index"]
    dataUnique = np.asarray(dataUnique["unique"], dtype=float).reshape(-1)
    nUnique = len(dataUnique)

    if stdVar == True:
        center_temp = stat.mean(data)
        scale_temp = stat.stdev(data)
        data = (data - center_temp) / scale_temp
        dataUnique = (dataUnique - center_temp) / scale_temp
        grid = (grid - center_temp) / scale_temp

    # whether considering mass points when constructing the empirical distribution function
    if massPoints == True:
        Fn = np.repeat(
            (np.cumsum(Cweights * Pweights) / sum(Cweights * Pweights))[indexUnique],
            repeats=freqUnique,
        )
    else:
        Fn = np.cumsum(Cweights * Pweights) / sum(Cweights * Pweights)

    weights_normal = Cweights * Pweights / sum(Cweights * Pweights) * n
    Cweights = Cweights / sum(Cweights) * n
    Pweights = Pweights / sum(Pweights) * n

    # Preliminary Bandwidth estimate
    # bandwidth for preasymptotic matrics
    h1 = __bw_IROT(
        data=data,
        grid=grid,
        p=2,
        v=1,
        kernel=kernel,
        Cweights=Cweights,
        Pweights=Pweights,
        massPoints=True,
        stdVar=True,
        regularize=True,
        nLocalMin=20 + 2 + 1,
        nUniqueMin=20 + 2 + 1,
    )
    h1 = _as_scalar_bandwidth(h1)
    # bandwidth for F_p+1
    hp1 = __bw_IROT(
        data=data,
        grid=grid,
        p=p + 2,
        v=p + 1,
        kernel=kernel,
        Cweights=Cweights,
        Pweights=Pweights,
        massPoints=True,
        stdVar=True,
        regularize=True,
        nLocalMin=20 + p + 2 + 1,
        nUniqueMin=20 + p + 2 + 1,
    )
    hp1 = _as_scalar_bandwidth(hp1)

    # bandwidth fro F_p+2
    hp2 = __bw_IROT(
        data=data,
        grid=grid,
        p=p + 3,
        v=p + 2,
        kernel=kernel,
        Cweights=Cweights,
        Pweights=Pweights,
        massPoints=True,
        stdVar=True,
        regularize=True,
        nLocalMin=20 + p + 3 + 1,
        nUniqueMin=20 + p + 3 + 1,
    )
    hp2 = _as_scalar_bandwidth(hp2)

    # density estimates with normalization constants
    dgp_hat = np.zeros((ng, 2))
    const_hat = np.zeros((ng, 3))
    h = np.repeat(np.nan, ng)

    for j in range(ng):
        # estimate F_p+2
        index_temp = abs(data - grid[j]) <= hp2
        Xh_temp = pd.DataFrame(data[index_temp] - grid[j]) / hp2
        Xh_p_temp = _poly_frame(Xh_temp, range(p + 3 + 1))

        # kernel function calculations
        Kh_temp = pd.DataFrame(__kernel_fn(Xh_temp, hp2, kernel))
        Kh_temp = Kh_temp.mul(Pweights[index_temp], axis=0)
        Y_temp = pd.DataFrame(Fn[index_temp])

        # try solving matrix inverse
        try:
            temp = (
                np.matmul(
                    np.matmul(
                        inv(
                            np.matmul(
                                Xh_p_temp.transpose(), Xh_p_temp.mul(Kh_temp, axis=0)
                            )
                        ),
                        Xh_p_temp.transpose(),
                    ),
                    Y_temp.mul(Kh_temp, axis=0),
                )
            ).loc[p + 2, 0] / np.power(hp2, p + 2)
        except np.linalg.LinAlgError:
            continue
        dgp_hat[j, 1] = temp

        # estimate F_p+1
        index_temp = abs(data - grid[j]) <= hp1
        Xh_temp = pd.DataFrame(data[index_temp] - grid[j]) / hp1
        Xh_p_temp = _poly_frame(Xh_temp, range(p + 2 + 1))

        # kernel function calculations
        Kh_temp = pd.DataFrame(__kernel_fn(Xh_temp, hp1, kernel))
        Kh_temp = Kh_temp.mul(Pweights[index_temp], axis=0)
        Y_temp = pd.DataFrame(Fn[index_temp])

        # try solving matrix inverse
        try:
            temp = (
                np.matmul(
                    np.matmul(
                        inv(
                            np.matmul(
                                Xh_p_temp.transpose(), Xh_p_temp.mul(Kh_temp, axis=0)
                            )
                        ),
                        Xh_p_temp.transpose(),
                    ),
                    Y_temp.mul(Kh_temp, axis=0),
                )
            ).loc[p + 1, 0] / (hp1 ** (p + 1))
        except np.linalg.LinAlgError:
            continue

        dgp_hat[j, 0] = temp

        # estimating matrices
        index_temp = abs(data - grid[j]) <= h1
        Xh_temp = pd.DataFrame(data[index_temp] - grid[j]) / h1
        Kh_temp = pd.DataFrame(__kernel_fn(Xh_temp, h1, kernel))

        # Cp matrix
        if p > 0:
            C_p_hat = pd.DataFrame(
                _poly_frame(Xh_temp, range(p + 1, 2 * p + 1 + 1))
                .mul(Kh_temp.mul(Pweights[index_temp], axis=0), axis=0)
                .sum(axis=0)
                / n
            )
        else:
            C_p_hat = pd.DataFrame(
                _poly_frame(Xh_temp, [1])
                .mul(Kh_temp.mul(Pweights[index_temp], axis=0), axis=0)
                .sum(axis=0)
                / n
            )

        # Cp+1 matrix
        if p > 0:
            C_p1_hat = pd.DataFrame(
                _poly_frame(Xh_temp, range(p + 2, 2 * p + 2 + 1))
                .mul(Kh_temp.mul(Pweights[index_temp], axis=0), axis=0)
                .sum(axis=0)
                / n
            )
        else:
            C_p1_hat = pd.DataFrame(
                _poly_frame(Xh_temp, [2])
                .mul(Kh_temp.mul(Pweights[index_temp], axis=0), axis=0)
                .sum(axis=0)
                / n
            )

        # S matrix
        Xh_p_temp = _poly_frame(Xh_temp, range(p + 1))

        S_hat = (
            np.matmul(
                Xh_p_temp.transpose(),
                Xh_p_temp.mul(Kh_temp.mul(Pweights[index_temp], axis=0), axis=0),
            )
            / n
        )

        try:
            S_hat_inv = inv(S_hat)
        except np.linalg.LinAlgError:
            continue

        G_hat = _dpi_g_matrix(
            Xh_p_temp.to_numpy(), Kh_temp.to_numpy().ravel(), index_temp,
            Pweights, Fn, weights_normal, v, freqUnique if massPoints else None,
        )

        # Constants
        const_hat[j, 0] = math.factorial(v) * (np.matmul(S_hat_inv, C_p_hat)).loc[v, 0]
        const_hat[j, 1] = math.factorial(v) * (np.matmul(S_hat_inv, C_p1_hat)).loc[v, 0]

        if v > 0:
            const_hat[j, 2] = math.factorial(v) * np.sqrt(
                abs((S_hat_inv @ G_hat @ S_hat_inv)[v, v])
                / (n * h1)
            )
        else:
            temp_ii = min(max(np.mean(data <= grid[j]), 1 / n), 1 - 1 / n)
            const_hat[j, 2] = math.factorial(v) * np.sqrt(
                abs(
                    (S_hat_inv @ G_hat @ S_hat_inv)[v, v]
                    / (0.5 * n**2)
                    * h1
                    * temp_ii
                    * (1 - temp_ii)
                )
            )

        # optimal bandwidth
        if v > 0:
            opt_f = lambda a: np.power(a, 2 * p + 2 - 2 * v) * (
                dgp_hat[j, 0] * const_hat[j, 0] + a * dgp_hat[j, 1] * const_hat[j, 1]
            ) ** 2 + const_hat[j, 2] ** 2 / np.power(a, 2 * v - 1)
        else:
            opt_f = (
                lambda a: np.power(a, 2 * p + 2 - 2 * v)
                * (
                    dgp_hat[j, 0] * const_hat[j, 0]
                    + a * dgp_hat[j, 1] * const_hat[j, 1]
                )
                ** 2
                + const_hat[j, 2] ** 2 / a
            )

        h[j] = _minimize_bandwidth(opt_f, data)

    for j in range(ng):
        if np.isnan(h[j]):
            h[j] = _fallback_bandwidth(data, [grid[j]], nLocalMin, p)

        if regularize == True:
            if nLocalMin > 0:
                h[j] = max(
                    h[j], np.sort(abs(data - grid[j]))[min(n - 1, nLocalMin - 1)]
                )
            if nUniqueMin > 0:
                h[j] = max(
                    h[j],
                    sorted(abs(dataUnique - grid[j]))[min(nUnique - 1, nUniqueMin - 1)],
                )

            h[j] = min(h[j], max(abs(dataUnique - grid[j])))

    if stdVar == True:
        h = h * scale_temp

    return h


# IMSE optimal bandwidth


def __bw_IMSE(
    data,
    grid,
    p,
    v,
    kernel,
    Cweights,
    Pweights,
    massPoints,
    stdVar,
    regularize,
    nLocalMin,
    nUniqueMin,
):
    ii = np.argsort(data, kind="stable")
    data = data[ii]
    Cweights = Cweights[ii]
    Pweights = Pweights[ii]
    n = len(data)
    ng = len(grid)

    dataUnique = __lpdensityUnique(data)
    freqUnique = dataUnique["freq"]
    indexUnique = dataUnique["index"]
    dataUnique = np.asarray(dataUnique["unique"], dtype=float).reshape(-1)
    nUnique = len(dataUnique)

    if stdVar == True:
        center_temp = stat.mean(data)
        scale_temp = stat.stdev(data)
        data = (data - center_temp) / scale_temp
        dataUnique = (dataUnique - center_temp) / scale_temp
        grid = (grid - center_temp) / scale_temp

    # whether considering mass points when constructing the empirical distribution function
    if massPoints == True:
        Fn = np.repeat(
            (np.cumsum(Cweights * Pweights) / sum(Cweights * Pweights))[indexUnique],
            repeats=freqUnique,
        )
    else:
        Fn = np.cumsum(Cweights * Pweights) / sum(Cweights * Pweights)

    weights_normal = Cweights * Pweights / sum(Cweights * Pweights) * n
    Cweights = Cweights / sum(Cweights) * n
    Pweights = Pweights / sum(Pweights) * n

    # Preliminary Bandwidth estimate
    # bandwidth for preasymptotic matrics
    h1 = __bw_IROT(
        data=data,
        grid=grid,
        p=2,
        v=1,
        kernel=kernel,
        Cweights=Cweights,
        Pweights=Pweights,
        massPoints=True,
        stdVar=True,
        regularize=True,
        nLocalMin=20 + 2 + 1,
        nUniqueMin=20 + 2 + 1,
    )
    h1 = _as_scalar_bandwidth(h1)

    # bandwidth for F_p+1
    hp1 = __bw_IROT(
        data=data,
        grid=grid,
        p=p + 2,
        v=p + 1,
        kernel=kernel,
        Cweights=Cweights,
        Pweights=Pweights,
        massPoints=True,
        stdVar=True,
        regularize=True,
        nLocalMin=20 + p + 2 + 1,
        nUniqueMin=20 + p + 2 + 1,
    )
    hp1 = _as_scalar_bandwidth(hp1)

    # bandwidth fro F_p+2
    hp2 = __bw_IROT(
        data=data,
        grid=grid,
        p=p + 3,
        v=p + 2,
        kernel=kernel,
        Cweights=Cweights,
        Pweights=Pweights,
        massPoints=True,
        stdVar=True,
        regularize=True,
        nLocalMin=20 + p + 3 + 1,
        nUniqueMin=20 + p + 3 + 1,
    )
    hp2 = _as_scalar_bandwidth(hp2)

    # density estimates with normalization constants
    dgp_hat = np.zeros((ng, 2))
    const_hat = np.zeros((ng, 3))

    for j in range(ng):
        # estimate F_p+2
        index_temp = abs(data - grid[j]) <= hp2
        Xh_temp = pd.DataFrame(data[index_temp] - grid[j]) / hp2
        Xh_p_temp = _poly_frame(Xh_temp, range(p + 3 + 1))

        # kernel function calculations
        Kh_temp = pd.DataFrame(__kernel_fn(Xh_temp, hp2, kernel))
        Kh_temp = Kh_temp.mul(Pweights[index_temp], axis=0)
        Y_temp = pd.DataFrame(Fn[index_temp])

        # try solving matrix inverse
        try:
            temp = (
                np.matmul(
                    np.matmul(
                        inv(
                            np.matmul(
                                Xh_p_temp.transpose(), Xh_p_temp.mul(Kh_temp, axis=0)
                            )
                        ),
                        Xh_p_temp.transpose(),
                    ),
                    Y_temp.mul(Kh_temp, axis=0),
                )
            ).loc[p + 2, 0] / np.power(hp2, p + 2)
        except np.linalg.LinAlgError:
            continue
        dgp_hat[j, 1] = temp

        # estimate F_p+1
        index_temp = abs(data - grid[j]) <= hp1
        Xh_temp = pd.DataFrame(data[index_temp] - grid[j]) / hp1
        Xh_p_temp = _poly_frame(Xh_temp, range(p + 2 + 1))

        # kernel function calculations
        Kh_temp = pd.DataFrame(__kernel_fn(Xh_temp, hp1, kernel))
        Kh_temp = Kh_temp.mul(Pweights[index_temp], axis=0)
        Y_temp = pd.DataFrame(Fn[index_temp])

        # try solving matrix inverse
        try:
            temp = (
                np.matmul(
                    np.matmul(
                        inv(
                            np.matmul(
                                Xh_p_temp.transpose(), Xh_p_temp.mul(Kh_temp, axis=0)
                            )
                        ),
                        Xh_p_temp.transpose(),
                    ),
                    Y_temp.mul(Kh_temp, axis=0),
                )
            ).loc[p + 1, 0] / (hp1 ** (p + 1))
        except np.linalg.LinAlgError:
            continue

        dgp_hat[j, 0] = temp

        # estimating matrices
        index_temp = abs(data - grid[j]) <= h1
        Xh_temp = pd.DataFrame(data[index_temp] - grid[j]) / h1
        Kh_temp = pd.DataFrame(__kernel_fn(Xh_temp, h1, kernel))

        # Cp matrix
        if p > 0:
            C_p_hat = pd.DataFrame(
                _poly_frame(Xh_temp, range(p + 1, 2 * p + 1 + 1))
                .mul(Kh_temp.mul(Pweights[index_temp], axis=0), axis=0)
                .sum(axis=0)
                / n
            )
        else:
            C_p_hat = pd.DataFrame(
                _poly_frame(Xh_temp, [1])
                .mul(Kh_temp.mul(Pweights[index_temp], axis=0), axis=0)
                .sum(axis=0)
                / n
            )

        # Cp+1 matrix
        if p > 0:
            C_p1_hat = pd.DataFrame(
                _poly_frame(Xh_temp, range(p + 2, 2 * p + 2 + 1))
                .mul(Kh_temp.mul(Pweights[index_temp], axis=0), axis=0)
                .sum(axis=0)
                / n
            )
        else:
            C_p1_hat = pd.DataFrame(
                _poly_frame(Xh_temp, [2])
                .mul(Kh_temp.mul(Pweights[index_temp], axis=0), axis=0)
                .sum(axis=0)
                / n
            )

        # S matrix
        Xh_p_temp = _poly_frame(Xh_temp, range(p + 1))

        S_hat = (
            np.matmul(
                Xh_p_temp.transpose(),
                Xh_p_temp.mul(Kh_temp.mul(Pweights[index_temp], axis=0), axis=0),
            )
            / n
        )

        try:
            S_hat_inv = inv(S_hat)
        except np.linalg.LinAlgError:
            continue

        G_hat = _dpi_g_matrix(
            Xh_p_temp.to_numpy(), Kh_temp.to_numpy().ravel(), index_temp,
            Pweights, Fn, weights_normal, v, freqUnique if massPoints else None,
        )

        # Constants
        const_hat[j, 0] = math.factorial(v) * (np.matmul(S_hat_inv, C_p_hat)).loc[v, 0]
        const_hat[j, 1] = math.factorial(v) * (np.matmul(S_hat_inv, C_p1_hat)).loc[v, 0]

        if v > 0:
            const_hat[j, 2] = math.factorial(v) * np.sqrt(
                abs((S_hat_inv @ G_hat @ S_hat_inv)[v, v])
                / (n * h1)
            )
        else:
            temp_ii = min(max(np.mean(data <= grid[j]), 1 / n), 1 - 1 / n)
            const_hat[j, 2] = math.factorial(v) * np.sqrt(
                abs(
                    (S_hat_inv @ G_hat @ S_hat_inv)[v, v]
                    / (0.5 * n**2)
                    * h1
                    * temp_ii
                    * (1 - temp_ii)
                )
            )

    # optimal bandwidth
    if v > 0:
        opt_f = lambda a: np.power(a, 2 * p + 2 - 2 * v) * sum(
            (dgp_hat[:, 0] * const_hat[:, 0] + a * dgp_hat[:, 1] * const_hat[:, 1]) ** 2
        ) + sum(const_hat[:, 2] ** 2) / np.power(a, 2 * v - 1)
    else:
        opt_f = (
            lambda a: np.power(a, 2 * p + 2 - 2 * v)
            * sum(
                (dgp_hat[:, 0] * const_hat[:, 0] + a * dgp_hat[:, 1] * const_hat[:, 1])
                ** 2
            )
            + sum(const_hat[:, 2] ** 2) / a
        )

    h = _minimize_bandwidth(opt_f, data)

    if np.isnan(h):
        h = _fallback_bandwidth(data, grid, nLocalMin, p)

    if regularize == True:
        for j in range(ng):
            if nLocalMin > 0:
                h = max(h, np.sort(abs(data - grid[j]))[min(n - 1, nLocalMin - 1)])
            if nUniqueMin > 0:
                h = max(
                    h,
                    sorted(abs(dataUnique - grid[j]))[min(nUnique - 1, nUniqueMin - 1)],
                )

    h = min(h, max(abs(max(dataUnique) - min(grid)), abs(min(dataUnique) - max(grid))))

    if stdVar == True:
        h = h * scale_temp

    return h
