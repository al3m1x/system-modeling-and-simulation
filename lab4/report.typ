#set page(paper: "a4", margin: 2.2cm, numbering: "1")
#set text(lang: "pl", size: 10pt)
#set par(justify: true)
#set math.equation(numbering: "(1)", supplement: none)
#show heading.where(level: 1): set text(size: 13pt)
#show heading.where(level: 2): set text(size: 11pt)
#show heading: set block(above: 1.4em, below: 0.9em)
#show table: set text(size: 9pt)

#let u(body) = text(fill: luma(150), body)

#let tab(header, rows) = table(
  columns: header.len(),
  align: right,
  stroke: none,
  inset: (x: 0.6em, y: 0.38em),
  table.hline(stroke: 0.5pt),
  table.header(..header),
  table.hline(stroke: 0.3pt),
  ..rows.flatten(),
  table.hline(stroke: 0.5pt),
)

#align(center)[
  #text(size: 11pt)[Modelowanie i symulacja systemów]

  #v(0.2em)
  #text(size: 14pt, weight: "bold")[Laboratorium 4: Interpolacja RBF]

  #v(0.6em)
  #text(size: 11pt)[
    Sebastian Kwaśniak, 188807 \
    Juliusz Radziszewski, 193504
  ]
]
#v(0.8em)

= Zadanie

Interpolujemy funkcję z zestawu 4

$ f(x, y) = sin((5 pi)/6 x) sin((6 pi)/7 y) exp[-5/36 (x - 0.72)^2], quad (x, y) in [0, 2.4] times [0, 3.5] $

na regularnej siatce $N times N$ (węzły $x_i = i dot 2.4 \/ (N-1)$, $y_j = j dot 3.5 \/ (N-1)$), używając wszystkich $K = N^2$ węzłów jako centrów gaussowskich funkcji bazowych. Należy dobrać parametr kształtu $beta$, ocenić błąd, narysować interpolant oraz zmierzyć czas obliczeń i wyznaczyć praktyczny limit $N$.

= Metoda rozwiązania

Interpolant ma postać $s_beta (bold(x)) = sum_(i=1)^K a_i phi_beta (norm(bold(x) - bold(x)_i))$, gdzie $phi_beta (r) = exp[-(beta r)^2]$. Z warunku $s_beta (bold(x)_j) = F_j = f(bold(x)_j)$ dostajemy układ $Phi bold(a) = bold(F)$, $Phi_(i j) = phi_beta (norm(bold(x)_i - bold(x)_j))$, który rozwiązujemy funkcją `np.linalg.solve` (Python, NumPy). Błędy liczymy w $Q = 200$ punktach jako $E_"RMS" = sqrt(1/Q sum_j e_j^2)$ i $E_max = max_j |e_j|$, gdzie $e_j = s_beta (bold(q)_j) - f(bold(q)_j)$.

Punkty losujemy z seedem $656456$: pierwsze 200 do doboru $beta$, drugie 200 do testu. Sprawdzaliśmy $beta h in {0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.7, 1, 2, 4}$, gdzie $h = 3.5 \/ (N - 1)$. Wynik uznajemy za wiarygodny, jeśli błąd w centrach $max_i |s_beta (bold(x)_i) - F_i| < 10^(-6)$, i z takich bierzemy najmniejszy RMS.

$t_"fit"$ to złożenie $Phi$ + rozwiązanie układu, $t_"err"$ to liczenie błędu na 200 punktach (`time.perf_counter()`, mediana z 3 powtórzeń). Dla $N > 25$ zostawiliśmy $beta h = 0.15$. Sprzęt: AMD Ryzen 5 PRO 8540U, 16 GB RAM, Windows, Python 3.13.12, NumPy 2.3.4.

= Wyniki

== Dobór $beta$

#figure(
  align(center, text(size: 8pt, table(
    columns: 11,
    align: right,
    stroke: none,
    inset: (x: 0.4em, y: 0.36em),
    table.hline(stroke: 0.5pt),
    table.header(
      [], table.cell(colspan: 2, align: center)[$N = 5$], table.cell(colspan: 2, align: center)[$N = 9$],
      table.cell(colspan: 2, align: center)[$N = 13$], table.cell(colspan: 2, align: center)[$N = 17$],
      table.cell(colspan: 2, align: center)[$N = 25$],
      [$beta h$], [RMS], [centra], [RMS], [centra], [RMS], [centra], [RMS], [centra], [RMS], [centra],
    ),
    table.hline(stroke: 0.3pt),
    ..(
      ([0.10], [#u[6.33e-01]], [#u[8.45e-01]], [#u[8.99e-01]], [#u[2.80e+00]], [#u[1.05e-02]], [#u[2.62e-02]], [#u[8.31e-04]], [#u[3.26e-03]], [#u[1.96e-06]], [#u[8.86e-06]]),
      ([0.15], [#u[2.29e-01]], [#u[4.32e-04]], [#u[3.56e-02]], [#u[9.14e-02]], [#u[5.65e-04]], [#u[6.46e-04]], [#u[7.00e-07]], [#u[1.18e-06]], [*8.71e-08*], [*4.64e-07*]),
      ([0.20], [#u[2.12e-01]], [#u[2.97e-06]], [#u[4.87e-04]], [#u[8.42e-04]], [#u[2.18e-05]], [#u[1.36e-05]], [*5.22e-07*], [*2.68e-07*], [#u[9.02e-07]], [#u[1.21e-06]]),
      ([0.25], [1.92e-01], [7.97e-08], [#u[2.21e-05]], [#u[1.29e-06]], [*2.16e-05*], [*7.17e-08*], [3.64e-06], [4.61e-08], [1.52e-06], [2.85e-08]),
      ([0.30], [1.69e-01], [7.34e-09], [4.33e-04], [7.37e-09], [3.75e-05], [3.25e-09], [2.03e-05], [1.08e-08], [2.32e-05], [1.79e-07]),
      ([0.35], [1.45e-01], [6.44e-10], [6.77e-04], [8.22e-11], [9.81e-05], [2.76e-11], [1.66e-04], [1.66e-08], [1.10e-04], [1.32e-08]),
      ([0.40], [1.20e-01], [7.20e-11], [*3.10e-04*], [*2.63e-12*], [5.45e-04], [4.23e-11], [5.32e-04], [2.14e-10], [3.00e-04], [3.49e-10]),
      ([0.50], [7.13e-02], [1.82e-12], [2.86e-03], [1.09e-13], [2.49e-03], [3.64e-13], [1.94e-03], [6.12e-13], [9.68e-04], [5.36e-13]),
      ([0.70], [*2.59e-02*], [*2.63e-14*], [1.34e-02], [1.77e-15], [7.83e-03], [2.00e-15], [5.55e-03], [8.88e-16], [2.65e-03], [6.66e-16]),
      ([1.00], [1.00e-01], [1.28e-15], [2.19e-02], [3.33e-16], [1.21e-02], [4.44e-16], [8.28e-03], [4.44e-16], [4.10e-03], [6.66e-16]),
      ([2.00], [2.45e-01], [4.44e-16], [1.33e-01], [3.33e-16], [1.12e-01], [4.44e-16], [1.06e-01], [4.44e-16], [9.10e-02], [4.44e-16]),
      ([4.00], [3.85e-01], [1.11e-16], [3.77e-01], [2.22e-16], [3.74e-01], [2.22e-16], [3.75e-01], [3.33e-16], [3.64e-01], [3.33e-16]),
    ).flatten(),
    table.hline(stroke: 0.5pt),
  ))),
  kind: table,
  caption: [Tuning RMS i błąd w centrach $max_i |s_beta (bold(x)_i) - F_i|$ dla każdego kandydata. Szare - niewiarygodne, pogrubione - wybrane.],
)

Dla dużych $beta h$ ($1$-$4$) centra wychodzą idealnie, ale między węzłami RMS to $0.1$-$0.39$. Dla małych $beta h$ macierz jest źle uwarunkowana i rośnie błąd w centrach ($beta h = 0.1$ nie przeszło dla żadnego $N$). Solver nie zgłosił żadnego błędu ani NaN, dlatego sprawdzamy błąd w centrach. Najlepsze $beta h$ jest zwykle tuż przed granicą uwarunkowania. Dla $N = 25$ odpadło też $beta h = 0.2$ (błąd w centrach $1.21 dot 10^(-6)$, ledwo ponad próg).


== Wybrane $beta$ i błędy testowe

#figure(
  align(center, tab(
    ([$N$], [$K$], [$beta h$], [$beta$], [Tuning RMS], [Test RMS], [Test max]),
    (
      ([5], [25], [0.70], [0.80], [2.59e-02], [2.54e-02], [7.65e-02]),
      ([9], [81], [0.40], [0.91], [3.10e-04], [3.57e-04], [1.41e-03]),
      ([13], [169], [0.25], [0.86], [2.16e-05], [2.75e-05], [1.18e-04]),
      ([17], [289], [0.20], [0.91], [5.22e-07], [7.23e-07], [3.37e-06]),
      ([25], [625], [0.15], [1.03], [8.71e-08], [1.35e-07], [9.56e-07]),
    ),
  )),
  kind: table,
  caption: [Wybrane $beta$ i błędy.],
)

Błąd testowy spada z $2.5 dot 10^(-2)$ ($N = 5$) do $1.4 dot 10^(-7)$ ($N = 25$). Błędy testowe są podobne do strojących, więc $beta$ nie jest dopasowane tylko pod zbiór strojący. Samo $beta$ wychodzi prawie stałe ($0.8$-$1.03$), zmienia się głównie $beta h$.

#figure(image("fig_interpolant.png", width: 52%), kind: image, caption: [Interpolant $s_beta (x, y)$ dla $N = 25$, $beta = 1.03$, na siatce $200 times 200$.])

== Czas obliczeń

#figure(
  align(center, tab(
    ([$N$], [$K$], [$beta$], [$t_"fit"$ [s]], [$t_"err"$ [s]], [Test RMS], [Status]),
    (
      ([5], [25], [0.80], [0.0000], [0.000099], [2.54e-02], [ok]),
      ([9], [81], [0.91], [0.0002], [0.000201], [3.57e-04], [ok]),
      ([13], [169], [0.86], [0.0006], [0.000365], [2.75e-05], [ok]),
      ([17], [289], [0.91], [0.0019], [0.000593], [7.23e-07], [ok]),
      ([25], [625], [1.03], [0.0167], [0.002801], [1.35e-07], [ok]),
      ([35], [1225], [1.46], [0.0845], [0.003131], [6.67e-07], [niewiar. (2.3e-06)]),
      ([50], [2500], [2.10], [0.4757], [0.006901], [5.06e-08], [ok]),
      ([70], [4900], [2.96], [2.9643], [0.016054], [7.35e-07], [niewiar. (5.3e-06)]),
      ([80], [6400], [3.39], [6.9226], [0.022434], [3.22e-05], [niewiar. (4.3e-04)]),
      ([90], [8100], [3.81], [13.0793], [0.034768], [7.13e-06], [niewiar. (1.1e-04)]),
      ([100], [10000], [4.24], [6.0600], [0.028426], [7.21e-06], [niewiar. (7.0e-05)]),
      ([120], [14400], [5.10], [15.1330], [0.036805], [1.18e-03], [niewiar. (2.2e-02)]),
      ([140], [19600], [5.96], [37.9263], [0.081776], [6.36e-04], [niewiar. (7.6e-03)]),
      ([160], [25600], [6.81], [104.8892], [0.096910], [6.52e-03], [niewiar. (1.5e-01)]),
      ([170], [28900], [7.24], [208.2251], [0.134918], [1.54e-02], [niewiar. (3.0e-01)]),
      ([180], [32400], [7.67], [-], [-], [-], [przerwane]),
    ),
  )),
  kind: table,
  caption: [Czasy (mediana z 3 powtórzeń), $beta h = 0.15$ dla $N > 25$. W nawiasie błąd w centrach.],
)

Teoretycznie złożenie macierzy to $O(N^4)$, rozwiązanie układu $O(K^3) = O(N^6)$, a liczenie błędu $O(Q K) = O(N^2)$. Między $N = 120$ a $140$ $t_"fit"$ rośnie ok. jak $N^6$, czyli zgodnie z teorią. Dla $N >= 160$ rośnie dużo szybciej (ze $160$ do $170$ czas się podwoił), bo zaczyna brakować RAM-u. $N = 90$ wyszło dłużej niż $N = 100$, tak samo jak w poprzednim uruchomieniu, nie wiemy czemu. $t_"err"$ rośnie mniej więcej jak $N^2$ i jest dużo mniejszy od $t_"fit"$. Przy stałym $beta h = 0.15$ najlepszy wynik jest dla $N = 50$, dalej macierz jest źle uwarunkowana i błąd rośnie.


== Pamięć i limit

Macierz $Phi$ zajmuje $8 N^4$ B, a w pamięci są naraz dwie takie (np. $Phi$ i kopia w `np.linalg.solve`), czyli ok. $16 N^4$ B: $13.4 "GB"$ dla $N = 170$ i $16.8 "GB"$ dla $N = 180$. Komputer ma 16 GB RAM, więc od $N approx 160$ Windows zaczyna używać pliku stronicowania.

Przy $N = 180$ program zużywał ok. 33 GB pamięci i liczył się tak długo, że go przerwaliśmy. Teoretyczny limit to ok. 64 GB (16 GB RAM + plik stronicowania w Windowsie, max 3 razy RAM, czyli 48 GB), co dałoby mniej więcej $N approx 210$, ale liczyłoby się bardzo długo.

Praktyczny limit to więc $N = 50$ ($t_"fit" = 0.48 "s"$), bo dalej przy $beta h = 0.15$ wyniki są niewiarygodne. Najdalej policzyliśmy $N = 170$ ($208 "s"$).

Co można by zrobić, żeby przesunąć limit:
- większe $beta h$ dla dużych $N$ - lepsze uwarunkowanie kosztem dokładności,
- rozkład Cholesky'ego ($Phi$ jest symetryczna, dodatnio określona) - mniej obliczeń i bez kopii macierzy,
- funkcje o zwartym nośniku - macierz rzadka, mniej pamięci,
- `float32` - połowa pamięci, ale gorsza precyzja,
- podział dziedziny na mniejsze kawałki.

= Wnioski

+ RBF dobrze interpoluje: test RMS spada z $2.5 dot 10^(-2)$ ($N = 5$) do $1.4 dot 10^(-7)$ ($N = 25$).
+ Dobór $beta$ to kompromis między dokładnością a uwarunkowaniem macierzy, trzeba sprawdzać błąd w centrach, bo solver nic nie zgłasza.
+ $t_"fit"$ rośnie ok. jak $N^6$, a jak brakuje RAM-u, to jeszcze szybciej. $t_"err"$ jest pomijalny.
+ Praktyczny limit to $N = 50$. Przy $N = 180$ program zużył 33 GB z teoretycznych 64 GB (16 GB RAM + 48 GB pliku stronicowania) i go przerwaliśmy.
