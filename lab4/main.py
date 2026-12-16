#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Modelowanie i symulacja systemów – Laboratorium 4
Interpolacja radialnymi funkcjami bazowymi (RBF, baza Gaussa) w 2D.

Uruchomienie:  python rbf_lab4.py
Wymagane:      numpy, scipy, matplotlib   (zalecane: psutil – odczyt RAM)
Wyniki:        results.md, rbf_surface.png, rbf_timing.png
"""

import gc
import os
import platform
import re
import subprocess
import sys
import time
import warnings
from statistics import median

import numpy as np
import scipy
import scipy.linalg
from scipy.linalg import LinAlgError
import matplotlib

matplotlib.use("Agg")  # tylko zapis do plików
import matplotlib.pyplot as plt

# =====================================================================
# KONFIGURACJA
# =====================================================================
SEED = 20261216  # ziarno generatora – podaj w sprawozdaniu
Q = 200  # liczba punktów w zbiorze strojącym i testowym

N_TUNE = [5, 9, 13, 17, 25]  # siatki, dla których dobieramy beta
BETA_H_START = [0.25, 0.5, 1.0, 2.0, 4.0]  # startowy przegląd beta*h
REFINE = True  # zagęszczenie wokół najlepszego beta*h
MAX_EXTEND = 3  # rozszerzenia zakresu, gdy optimum na brzegu
CENTRE_TOL = 1e-6  # próg: max|s(x_i)-F_i| / max|F| (utrata dokładności w centrach)
REJECT_ON_WARNING = (
    False  # True -> każde ostrzeżenie solvera dyskwalifikuje dopasowanie
)

N_PLOT = 13  # N dla wykresu 2D (musi być w N_TUNE)

TIME_BUDGET = 60.0  # praktyczny budżet czasu jednego dopasowania [s]
N_BENCH = [
    5,
    9,
    13,
    17,
    25,
    33,
    41,
    49,
    65,
    81,
    97,
    113,
    129,
    145,
    161,
    177,
    193,
    209,
    225,
]
MEM_FACTOR = 3.0  # szacunek: macierz K x K + bufory/kopie robocze
MEM_FRACTION = 0.8  # użyj co najwyżej 80% dostępnej pamięci
SKIP_FACTOR = 3.0  # pomiń N, jeśli prognoza t_fit > SKIP_FACTOR * budżet
ASSUMED_RAM_GB = 8.0  # tylko gdy nie da się odczytać RAM (zainstaluj psutil)


# =====================================================================
# FUNKCJA ANALITYCZNA  (ZASTĄP funkcją przydzieloną przez prowadzącego)
# =====================================================================
F_DESCRIPTION = "funkcja Franke'a (tymczasowo – zastąp funkcją przydzieloną)"


def f(x, y):
    return (
        0.75 * np.exp(-((9 * x - 2) ** 2 + (9 * y - 2) ** 2) / 4)
        + 0.75 * np.exp(-((9 * x + 1) ** 2) / 49 - (9 * y + 1) / 10)
        + 0.5 * np.exp(-((9 * x - 7) ** 2 + (9 * y - 3) ** 2) / 4)
        - 0.2 * np.exp(-((9 * x - 4) ** 2) - (9 * y - 7) ** 2)
    )


def f_pts(P):
    return f(P[:, 0], P[:, 1])


# =====================================================================
# 1. INTERPOLANT RBF
# =====================================================================
def make_grid(N):
    """Siatka N x N, współrzędne i/(N-1), j/(N-1); zwraca tablicę K x 2 (K = N^2)."""
    if N < 2:
        raise ValueError("N musi być >= 2")
    t = np.arange(N) / (N - 1)
    X, Y = np.meshgrid(t, t, indexing="ij")
    return np.column_stack([X.ravel(), Y.ravel()])


def gaussian(r, beta):
    """phi_beta(r) = exp(-(beta*r)^2)."""
    return np.exp(-((beta * r) ** 2))


def kernel_matrix(A, B, beta):
    """M[i, j] = phi_beta(||A_i - B_j||_2).

    Liczone w miejscu na r^2 (phi zależy tylko od r^2, więc sqrt jest zbędny),
    dzięki czemu szczytowe zużycie pamięci to ok. 2 macierze len(A) x len(B).
    Wynik jest identyczny z gaussian(||A_i - B_j||, beta)."""
    M = np.subtract.outer(A[:, 0], B[:, 0])
    np.square(M, out=M)
    T = np.subtract.outer(A[:, 1], B[:, 1])
    np.square(T, out=T)
    M += T
    del T
    M *= -beta * beta
    np.exp(M, out=M)
    return M


class RBFModel:
    """Dopasowany interpolant s_beta(x) = sum_i a_i phi_beta(||x - x_i||)."""

    def __init__(self, centres, weights, beta, solver_warnings):
        self.centres = centres
        self.weights = weights
        self.beta = beta
        self.solver_warnings = solver_warnings


def fit_rbf(centres, F, beta):
    """Składa gęstą macierz Phi i rozwiązuje Phi a = F solverem bezpośrednim (LU, LAPACK).

    scipy.linalg.solve (w odróżnieniu od numpy.linalg.solve) zgłasza LinAlgWarning
    ze wskaźnikiem rcond, gdy macierz jest źle uwarunkowana – to rejestrujemy.
    Phi jest dokładnie symetryczna, więc Phi.T (układ Fortran) to ta sama macierz;
    z overwrite_a=True LAPACK może rozkładać ją w miejscu, bez kopii K x K."""
    Phi = kernel_matrix(centres, centres, beta)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        a = scipy.linalg.solve(
            Phi.T, F, assume_a="gen", overwrite_a=True, check_finite=False
        )
    del Phi
    return RBFModel(centres, a, beta, [str(w.message) for w in caught])


def evaluate(model, X, max_elems=4_000_000):
    """s_beta w punktach X (M x 2); liczone blokami, by ograniczyć pamięć."""
    X = np.atleast_2d(X)
    K = model.centres.shape[0]
    step = max(1, max_elems // K)
    out = np.empty(X.shape[0])
    for s in range(0, X.shape[0], step):
        out[s : s + step] = (
            kernel_matrix(X[s : s + step], model.centres, model.beta) @ model.weights
        )
    return out


# =====================================================================
# 2. BŁĘDY, DIAGNOSTYKA, STROJENIE
# =====================================================================
def error_measures(model, func, Xq):
    """Procedura błędu: (E_max, E_RMS) na punktach Xq."""
    e = evaluate(model, Xq) - func(Xq[:, 0], Xq[:, 1])
    return float(np.max(np.abs(e))), float(np.sqrt(np.mean(e**2)))


def centre_error(model, F, idx=None):
    """Względny błąd odtworzenia danych w centrach: max|s(x_i) - F_i| / max|F|."""
    if idx is None:
        idx = np.arange(len(F))
    s = evaluate(model, model.centres[idx])
    return float(np.max(np.abs(s - F[idx])) / np.max(np.abs(F)))


def rcond_from(msgs):
    for m in msgs:
        r = re.search(r"rcond\s*=\s*([0-9.]+(?:[eE][+-]?\d+)?)", m)
        if r:
            return float(r.group(1))
    return None


def assess(model, emax, erms, cerr):
    """Zwraca (czy wiarygodne, status, opis ostrzeżeń)."""
    warn = ""
    if model.solver_warnings:
        rc = rcond_from(model.solver_warnings)
        warn = (
            f"LinAlgWarning, rcond≈{rc:.1e}"
            if rc is not None
            else model.solver_warnings[0][:60]
        )
    if not np.all(np.isfinite(model.weights)):
        return False, "wagi NaN/Inf", warn
    if not (np.isfinite(emax) and np.isfinite(erms)):
        return False, "błędy NaN/Inf", warn
    if not cerr <= CENTRE_TOL:
        return False, f"utrata dokładności w centrach ({cerr:.1e})", warn
    if warn and REJECT_ON_WARNING:
        return False, "odrzucone (ostrzeżenie solvera)", warn
    return True, "OK", warn


def fit_and_check(centres, F, beta, Xq, centre_idx=None):
    """Dopasowanie + błędy na Xq + diagnostyka numeryczna."""
    rec = dict(
        beta=beta,
        rms=np.nan,
        max=np.nan,
        centre_err=np.nan,
        warn="",
        reliable=False,
        status="",
    )
    try:
        model = fit_rbf(centres, F, beta)
    except (LinAlgError, ValueError) as exc:
        rec["status"] = f"błąd solvera ({type(exc).__name__})"
        return None, rec
    with np.errstate(all="ignore"):
        rec["max"], rec["rms"] = error_measures(model, f, Xq)
        rec["centre_err"] = centre_error(model, F, centre_idx)
