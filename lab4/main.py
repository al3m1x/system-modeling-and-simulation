#!/usr/bin/env python3
"""MiSS Lab 4 – interpolacja RBF (baza Gaussa) w 2D.
Uruchomienie: python main.py > results.md   (wykres: rbf_surface.png)"""

import os, platform, time, warnings
from statistics import median
import numpy as np
import scipy, scipy.linalg
from scipy.spatial.distance import cdist
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SEED = 20261216
N_TUNE = [5, 9, 13, 17, 25]
BH_START = [0.25, 0.5, 1, 2, 4]  # startowi kandydaci beta*h
N_PLOT = 13
BUDGET = 60.0  # budżet czasu jednego dopasowania [s]
N_BENCH = [5, 9, 13, 17, 25, *range(33, 1000, 16)]


def f(x, y):  # funkcja Franke'a – ZASTĄP funkcją od prowadzącego
    return (
        0.75 * np.exp(-((9 * x - 2) ** 2 + (9 * y - 2) ** 2) / 4)
        + 0.75 * np.exp(-((9 * x + 1) ** 2) / 49 - (9 * y + 1) / 10)
        + 0.5 * np.exp(-((9 * x - 7) ** 2 + (9 * y - 3) ** 2) / 4)
        - 0.2 * np.exp(-((9 * x - 4) ** 2) - (9 * y - 7) ** 2)
    )


# ---------- 1. Interpolant ----------
def grid(N):
    t = np.linspace(0, 1, N)  # i/(N-1)
    X, Y = np.meshgrid(t, t)
    return np.column_stack([X.ravel(), Y.ravel()])


def kernel(A, B, beta):  # M_ij = exp(-(beta*||A_i - B_j||)^2)
    M = cdist(A, B, "sqeuclidean")
    M *= -(beta**2)
    return np.exp(M, out=M)


def fit(C, F, beta):
    """Zwraca (model, czy solver zgłosił ostrzeżenie)."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        a = scipy.linalg.solve(kernel(C, C, beta), F)
    return (C, a, beta), len(w) > 0


def evaluate(model, X):
    C, a, beta = model
    return kernel(X, C, beta) @ a


# ---------- 2. Błędy, strojenie, test, wykres ----------
def errors(model, func, Q):
    e = evaluate(model, Q) - func(Q[:, 0], Q[:, 1])
    return np.abs(e).max(), np.sqrt(np.mean(e**2))


rng = np.random.default_rng(SEED)
Q_tune, Q_test = rng.random((200, 2)), rng.random((200, 2))


def try_fit(C, F, beta):
    """(model, tuning RMS, czy wiarygodne)."""
    model, warned = fit(C, F, beta)
    rms = errors(model, f, Q_tune)[1]
    centre_err = np.abs(evaluate(model, C) - F).max() / np.abs(F).max()
    return model, rms, (not warned and np.isfinite(rms) and centre_err < 1e-6)


print(
    f"# Lab 4 – RBF\n\nFunkcja: Franke, seed = {SEED}\n\n## Strojenie (βh: tuning RMS)\n"
)
chosen = {}
for N in N_TUNE:
    C, h = grid(N), 1 / (N - 1)
    F = f(C[:, 0], C[:, 1])
    res = {bh: try_fit(C, F, bh / h) for bh in BH_START}
    best = min((bh for bh in res if res[bh][2]), key=lambda bh: res[bh][1])
    for bh in best * 2.0 ** np.array([-0.5, -0.25, 0.25, 0.5]):  # zagęszczenie
        res[bh] = try_fit(C, F, bh / h)
    best = min((bh for bh in res if res[bh][2]), key=lambda bh: res[bh][1])
    chosen[N] = (best / h, res[best][0], res[best][1])
    print(
        f"- N={N}: "
        + ", ".join(
            f"{bh:.3g}: {r[1]:.2e}{'' if r[2] else ' (odrzucone)'}"
            for bh, r in sorted(res.items())
        )
    )

C = grid(5)
F = f(C[:, 0], C[:, 1])
print(
    f"\nSprawdzenie (N=5): max|s(x_i) - F_i| = {np.abs(evaluate(chosen[5][1], C) - F).max():.1e}\n"
)

print(
    "## Błędy\n\n| N | K | β | tuning RMS | test RMS | test max |\n|---|---|---|---|---|---|"
)
for N, (beta, model, tune_rms) in chosen.items():
    emax, rms = errors(model, f, Q_test)
    print(f"| {N} | {N * N} | {beta:.4g} | {tune_rms:.2e} | {rms:.2e} | {emax:.2e} |")

beta, model, _ = chosen[N_PLOT]
S = evaluate(model, grid(201)).reshape(201, 201)
plt.imshow(S, origin="lower", extent=[0, 1, 0, 1], cmap="viridis")
plt.colorbar(label="$s_\\beta(x, y)$")
plt.xlabel("x")
plt.ylabel("y")
plt.title(f"Interpolant RBF: N = {N_PLOT}, β = {beta:.4g}")
plt.savefig("rbf_surface.png", dpi=150)

# ---------- 3. Czas i praktyczny limit ----------
ram_total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
ram_free = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_AVPHYS_PAGES")
cpu = next(
    (
        l.split(":")[1].strip()
        for l in open("/proc/cpuinfo")
        if l.startswith("model name")
    ),
    platform.processor(),
)
print(
    f"\n## Czasy\n\nPython {platform.python_version()}, NumPy {np.__version__}, "
    f"SciPy {scipy.__version__}; CPU: {cpu}; RAM: {ram_total / 2**30:.1f} GiB; budżet: {BUDGET:.0f} s\n"
)
print(
    "| N | K | β | t_fit [s] | t_err [s] | powtórzenia | test RMS | Status |\n|---|---|---|---|---|---|---|---|"
)

bh_last = chosen[N_TUNE[-1]][0] / (N_TUNE[-1] - 1)  # beta*h dla N spoza strojenia
fit(grid(5), f(*grid(5).T), 1.0)  # rozgrzewka
errors(fit(grid(5), f(*grid(5).T), 1.0)[0], f, Q_test)
prev, stop = None, "koniec listy N"
for N in N_BENCH:
    K = N * N
    need = 2 * 8 * K**2  # Φ + kopia robocza w solverze
    if need > 0.8 * ram_free:
        stop = f"N={N}: potrzeba ~{need / 2**30:.1f} GiB, dostępne {ram_free / 2**30:.1f} GiB"
        break
    if prev and prev[1] * (K / prev[0]) ** 3 > BUDGET:
        stop = f"N={N}: prognoza t_fit ≈ {prev[1] * (K / prev[0]) ** 3:.0f} s > budżet {BUDGET:.0f} s"
        break
    C = grid(N)
    F = f(C[:, 0], C[:, 1])
    beta = chosen[N][0] if N in chosen else bh_last * (N - 1)
    reps = 5 if K < 5000 else 1
    t_fit, t_err = [], []
    for _ in range(reps):
        t0 = time.perf_counter()
        model, warned = fit(C, F, beta)
        t_fit.append(time.perf_counter() - t0)
        t0 = time.perf_counter()
        emax, rms = errors(model, f, Q_test)
        t_err.append(time.perf_counter() - t0)
    status = "ostrzeżenie solvera" if warned else "OK"
    print(
        f"| {N} | {K} | {beta:.4g} | {median(t_fit):.3g} | {median(t_err):.3g} | {reps} | {rms:.2e} | {status} |"
    )
    prev = (K, median(t_fit))
    if prev[1] > BUDGET:
        stop = f"N={N}: t_fit przekroczył budżet"
        break
    del model, C, F

print(f"\nPowód zatrzymania: {stop}")
