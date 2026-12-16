import sys
import time
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

OUT = Path(__file__).parent
N_LIST = (5, 9, 13, 17, 25)  # rozmiary siatki do strojenia
BETA_H = (
    0.1,
    0.15,
    0.2,
    0.25,
    0.3,
    0.35,
    0.4,
    0.5,
    0.7,
    1,
    2,
    4,
)  # kandydaci na iloczyn beta*h
Q = 200  # liczba punktów w zbiorze strojącym i testowym
SEED = 42
CENTRE_TOL = 1e-6  # największy dopuszczalny błąd w centrach (wiarygodność numeryczna)
N_PLOT = 25  # rozmiar siatki pokazany na wykresie
BENCH_N = (
    5,
    9,
    13,
    17,
    25,
    35,
    50,
    70,
    80,
    90,
    100,
    120,
    140,
    160,
)  # rozmiary do pomiaru czasu
REPEATS = 3  # liczba powtórzeń, raportowana jest mediana
RAM_BUDGET = 8.0  # pamięć, którą może zająć dopasowanie [GB]
X_MAX, Y_MAX = 2.4, 3.5  # dziedzina D = [0, 2.4] x [0, 3.5] (zestaw 4)


RESULTS = open(OUT / "wyniki.txt", "w", encoding="utf-8")


def log(text):
    # wypisuje na konsolę i dopisuje do pliku z wynikami
    print(text)
    print(text, file=RESULTS, flush=True)


def f(x, y):
    return (
        np.sin(5 * np.pi / 6 * x)
        * np.sin(6 * np.pi / 7 * y)
        * np.exp(-5 / 36 * (x - 0.72) ** 2)
    )


def spacing(n):
    # krok siatki h; w x i y kroki są różne, bierzemy większy (h_y = 3.5 / (N - 1))
    return max(X_MAX, Y_MAX) / (n - 1)


def make_grid(n):
    # siatka n x n na D zapisana jako lista K = n^2 punktów (x, y)
    X, Y = np.meshgrid(np.linspace(0, X_MAX, n), np.linspace(0, Y_MAX, n))
    return np.column_stack([X.ravel(), Y.ravel()])


def basis_matrix(points, centres, beta):
    # exp(-(beta*r)^2) dla każdej pary punkt-centrum, działania w miejscu oszczędzają pamięć
    r2 = np.subtract.outer(points[:, 0], centres[:, 0])
    r2 *= r2
    dy = np.subtract.outer(points[:, 1], centres[:, 1])
    dy *= dy
    r2 += dy
    r2 *= -(beta**2)
    return np.exp(r2, out=r2)


def fit(centres, values, beta):
    weights = np.linalg.solve(basis_matrix(centres, centres, beta), values)
    return centres, weights, beta


def evaluate(model, points):
    centres, weights, beta = model
    return basis_matrix(points, centres, beta) @ weights


def errors(model, func, points):
    e = evaluate(model, points) - func(points[:, 0], points[:, 1])
    return np.sqrt(np.mean(e**2)), np.abs(e).max()


# dwa niezależne zbiory punktów: do wyboru beta i do końcowej oceny
rng = np.random.default_rng(SEED)
tuning_points = rng.random((Q, 2)) * [X_MAX, Y_MAX]  # równomiernie na D
test_points = rng.random((Q, 2)) * [X_MAX, Y_MAX]

# 1-2. strojenie beta dla każdego rozmiaru siatki
best = {}
for n in N_LIST:
    centres = make_grid(n)
    values = f(centres[:, 0], centres[:, 1])
    log(
        f"\nN = {n}\n{'beta*h':>7} {'beta':>7} {'tuning RMS':>11} {'centre err':>11}  status"
    )
    for bh in BETA_H:
        beta = bh / spacing(n)
        try:
            model = fit(centres, values, beta)
        except np.linalg.LinAlgError as err:
            log(f"{bh:7.2f} {beta:7.2f} {'-':>11} {'-':>11}  solver failed: {err}")
            continue
        rms = errors(model, f, tuning_points)[0]
        # solve nie ostrzega o złym uwarunkowaniu, dlatego sprawdzamy odtworzenie danych w centrach
        centre_err = errors(model, f, centres)[1]
        ok = np.isfinite(rms) and centre_err < CENTRE_TOL
        log(
            f"{bh:7.2f} {beta:7.2f} {rms:11.2e} {centre_err:11.2e}  {'ok' if ok else 'unreliable'}"
        )
        if ok and (n not in best or rms < best[n][0]):
            best[n] = (rms, bh, model)

log(
    f"\nseed = {SEED}\n{'N':>4} {'K':>6} {'beta':>7} {'tuning RMS':>11} {'test RMS':>11} {'test max':>11}"
)
for n, (rms, bh, model) in best.items():
    test_rms, test_max = errors(model, f, test_points)
    log(
        f"{n:4d} {n**2:6d} {model[2]:7.2f} {rms:11.2e} {test_rms:11.2e} {test_max:11.2e}"
    )

# wykres interpolantu na gęstszej siatce
model = best[N_PLOT][2]
gx, gy = np.linspace(0, X_MAX, 200), np.linspace(0, Y_MAX, 200)
plt.figure()
plt.contourf(
    gx, gy, evaluate(model, make_grid(200)).reshape(200, 200), levels=30, cmap="viridis"
)
plt.colorbar(label="s(x, y)")
plt.xlabel("x")
plt.ylabel("y")
plt.gca().set_aspect("equal")
plt.title(f"RBF interpolant, N = {N_PLOT}, beta = {model[2]:.3g}")
plt.savefig(OUT / "fig_interpolant.png", dpi=200)

# 3. pomiar czasu
log(
    f"\nPython {sys.version.split()[0]}, numpy {np.__version__}, median of {REPEATS} runs"
)
log(
    f"{'N':>4} {'K':>6} {'beta':>7} {'t_fit [s]':>10} {'t_err [s]':>10} {'test RMS':>10}  status"
)

centres = make_grid(10)  # rozgrzewka
errors(fit(centres, f(centres[:, 0], centres[:, 1]), 0.5 / spacing(10)), f, test_points)

for n in BENCH_N:
    if n in best:
        bh = best[n][1]  # dla większych siatek zostaje ostatnie wybrane beta*h
    beta = bh / spacing(n)
    ram = 2 * 8 * n**4 / 1e9  # macierz K x K i jej kopia w solverze
    if ram > RAM_BUDGET:
        log(
            f"{n:4d} {n**2:6d} {beta:7.2f} {'-':>10} {'-':>10} {'-':>10}  skipped, needs about {ram:.1f} GB"
        )
        break

    centres = make_grid(n)
    values = f(centres[:, 0], centres[:, 1])
    t_fit, t_err = [], []
    for _ in range(REPEATS):
        start = time.perf_counter()
        model = fit(centres, values, beta)
        t_fit.append(time.perf_counter() - start)
        start = time.perf_counter()
        errors(model, f, test_points)
        t_err.append(time.perf_counter() - start)

    centre_err = errors(model, f, centres)[1]
    test_rms = errors(model, f, test_points)[
        0
    ]  # poza stoperem, tylko do oceny przydatności
    status = (
        "ok" if centre_err < CENTRE_TOL else f"unreliable, centre err {centre_err:.1e}"
    )
    log(
        f"{n:4d} {n**2:6d} {beta:7.2f} {np.median(t_fit):10.4f} {np.median(t_err):10.6f} {test_rms:10.2e}  {status}"
    )

RESULTS.close()
print(f"\nwyniki zapisane w {OUT / 'wyniki.txt'}")
plt.show()
