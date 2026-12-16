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

Punkty losujemy z `default_rng(656456)` (seed $= 656456$) dwoma kolejnymi wywołaniami `rng.random((200, 2))`: pierwszy zbiór służy do doboru $beta$, drugi tylko do testu. Dla każdego $N$ sprawdzaliśmy $beta h in {0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.7, 1, 2, 4}$, gdzie $h = 3.5 \/ (N - 1)$ (większy z kroków siatki). Solver nie ostrzega o złym uwarunkowaniu, więc dopasowanie uznajemy za wiarygodne, gdy błąd w centrach $max_i |s_beta (bold(x)_i) - F_i| < 10^(-6)$. Spośród wiarygodnych wybieramy najmniejszy błąd RMS na zbiorze strojącym.

Czas $t_"fit"$ obejmuje złożenie $Phi$ i rozwiązanie układu, a $t_"err"$ - procedurę błędu na 200 punktach testowych. Mierzyliśmy `time.perf_counter()` po rozgrzewce na siatce $10 times 10$, podając medianę z 3 powtórzeń. Dla $N > 25$ użyto ostatniego wybranego $beta h = 0.15$. Planowane były siatki do $N = 200$, ale pomiar dla $N = 180$ przerwaliśmy ręcznie (patrz niżej). Sprzęt: AMD Ryzen 5 PRO 8540U, 16 GB RAM, Windows, Python 3.13.12, NumPy 2.3.4.

= Wyniki

== Dobór $beta$ - wszystkie kandydaty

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
  caption: [Tuning RMS i błąd w centrach $max_i |s_beta (bold(x)_i) - F_i|$ dla każdego kandydata. Szare - niewiarygodne (błąd w centrach $>= 10^(-6)$), pogrubione - wybrane. $beta = beta h \/ h$, $h = 3.5 \/ (N-1)$.],
)

Duże $beta h$ ($1$-$4$) dają wąskie Gaussy: centra są odtwarzane z dokładnością maszynową ($10^(-16)$), ale między węzłami funkcja „opada" i RMS sięga $0.1$-$0.39$ niezależnie od $N$. Zmniejszanie $beta h$ poprawia RMS, aż do momentu, w którym macierz staje się źle uwarunkowana i rośnie błąd w centrach. Granica wiarygodności przesuwa się z $N$ w stronę mniejszych $beta h$: dla $N = 5$ niewiarygodne są $beta h <= 0.2$, dla $N = 9$ $beta h <= 0.25$, dla $N = 13$ $beta h <= 0.2$, dla $N = 17$ $beta h <= 0.15$, a dla $N = 25$ tylko $0.1$ i (nieoczekiwanie) $0.2$ z błędem w centrach $1.21 dot 10^(-6)$, tuż nad progiem. $beta h = 0.1$ było niewiarygodne dla każdego $N$. Solver nie zgłosił żadnego błędu ani NaN - problem widać tylko po błędzie w centrach.

Kilka odrzuconych kandydatów miało mniejszy tuning RMS niż wybrany: dla $N = 9$ $beta h = 0.25$ daje $2.2 dot 10^(-5)$ zamiast $3.1 dot 10^(-4)$ (błąd w centrach $1.3 dot 10^(-6)$), a dla $N = 17$ $beta h = 0.15$ daje $7.0 dot 10^(-7)$ zamiast $5.2 dot 10^(-7)$ - tu akurat gorzej. Pokazuje to, że próg $10^(-6)$ jest dość ostry i optimum leży zwykle tuż przy granicy uwarunkowania. Dla $N = 5$ optimum ($beta h = 0.7$) jest wyraźne i daleko od tej granicy - przy 25 węzłach dokładność ogranicza samo rozdzielenie siatki.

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
  caption: [Wybrane $beta$ i błędy na zbiorze strojącym i testowym (seed $656456$).],
)

Błąd testowy maleje z $2.5 dot 10^(-2)$ dla $N = 5$ do $1.4 dot 10^(-7)$ dla $N = 25$, czyli o ponad 5 rzędów wielkości przy 25 razy większej liczbie centrów. Błędy strojące i testowe są zbliżone (testowe są o 0-55% większe, co jest naturalne, bo $beta$ dobieraliśmy na zbiorze strojącym), więc wybór $beta$ nie jest przeuczony. Błąd maksymalny jest ok. 3-7 razy większy od RMS - błędy rozkładają się dość równomiernie, bez pojedynczych dużych odstępstw. Najlepsze $beta h$ maleje z $N$ (od $0.7$ do $0.15$), natomiast samo $beta$ pozostaje prawie stałe ($0.8$-$1.03$): optymalna szerokość Gaussa wynika bardziej z kształtu funkcji niż z gęstości siatki.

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

Złożenie macierzy kosztuje $O(K^2) = O(N^4)$, rozwiązanie układu $O(K^3) = O(N^6)$, a liczenie błędu $O(Q K) = O(N^2)$ przy stałym $Q$. Dla małych $N$ ($<= 17$) czasy są rzędu milisekund i dominują stałe narzuty. Między $N = 120$ a $140$ $t_"fit"$ rośnie jak ok. $N^(6.0)$, zgodnie z teorią. Dalej wzrost przyspiesza: między $140$ a $160$ ok. $N^(7.6)$, a między $160$ a $170$ ok. $N^(11)$ (czas się podwoił przy wzroście $N$ o 6%). To już nie jest koszt obliczeń, tylko pamięci - system zaczyna przenosić dane do pliku stronicowania (patrz niżej). Pomiar dla $N = 90$ ($13.1 "s"$) odstaje - jest ponad 2 razy dłuższy niż dla $N = 100$ ($6.1 "s"$), co powtórzyło się w dwóch niezależnych uruchomieniach (poprzednio $12.4 "s"$ vs $6.1 "s"$), więc nie jest to przypadkowe zakłócenie. Prawdopodobnie wynika z tego, jak biblioteka LAPACK dzieli macierz na bloki dla konkretnego rozmiaru $K = 8100$.

$t_"err"$ rośnie mniej więcej jak $N^2$ (dla największych $N$ nieco szybciej, prawdopodobnie przez efekty pamięci podręcznej) i dla $N = 170$ wynosi tylko $0.13 "s"$ - ponad 1500 razy mniej niż $t_"fit"$. Przy stałym $beta h = 0.15$ większe siatki nie poprawiają dokładności - najlepszy test RMS ($5.1 dot 10^(-8)$) jest dla $N = 50$, potem błąd rośnie przez złe uwarunkowanie i dla $N = 170$ wynosi już $1.5 dot 10^(-2)$, a błąd w centrach $0.3$.

== Pamięć i praktyczny limit

Sama macierz $Phi$ zajmuje $8 K^2 = 8 N^4$ B (`float64`). W szczycie w pamięci są dwie takie macierze: przy składaniu $Phi$ (tablica $r^2$ i pomocnicza $Delta y^2$), a przy rozwiązywaniu $Phi$ i jej kopia, którą `np.linalg.solve` przekazuje do LAPACK-a. Daje to ok. $16 N^4$ B: $6.1 "GB"$ dla $N = 140$, $10.5 "GB"$ dla $N = 160$, $13.4 "GB"$ dla $N = 170$ i $16.8 "GB"$ dla $N = 180$. Komputer miał 16 GB RAM, z czego część zajmuje system, więc już od $N = 160$ system zaczął korzystać z pliku stronicowania, co tłumaczy gwałtowny wzrost czasu.

Przy $N = 180$ zużycie pamięci sięgnęło ok. *33 GB* - wyraźnie więcej niż fizyczne 16 GB RAM i więcej niż nasze oszacowanie (prawdopodobnie dochodzą do tego narzuty Pythona/NumPy, bufory LAPACK-a i pamięć reszty systemu). Obliczenia praktycznie stanęły, bo większość czasu zajmowało przenoszenie danych między RAM a dyskiem, więc pomiar przerwaliśmy ręcznie. Teoretyczny limit pamięci tego komputera to ok. *64 GB*: 16 GB RAM plus maksymalny rozmiar pliku stronicowania w Windowsie, który domyślnie może urosnąć do 3-krotności RAM, czyli 48 GB. Skalując obserwowane 33 GB jak $N^4$, pamięć skończyłaby się przy $N approx 180 dot (64 \/ 33)^(1\/4) approx 210$. Takie obliczenie trwałoby jednak bardzo długo: już bez stronicowania, ekstrapolując z $N = 140$ jak $N^6$, wyszłoby ok. $38 dot (210\/140)^6 approx 430 "s"$, a z pamięcią na dysku wielokrotnie dłużej.

Podsumowując, limity są trzy:
- *numeryczny*: największa siatka spełniająca wszystkie warunki to $N = 50$ ($t_"fit" = 0.48 "s"$, test RMS $5.1 dot 10^(-8)$); od $N = 70$ przy $beta h = 0.15$ macierz jest zbyt źle uwarunkowana,
- *czasowy/RAM*: $N = 140$ ($38 "s"$, $approx 6 "GB"$) to ostatnia siatka liczona w całości w RAM; $N = 160$-$170$ ($105$-$208 "s"$) już korzysta z pliku stronicowania,
- *pamięciowy*: $N = 180$ ($approx 33 "GB"$) było praktycznie niewykonalne, a twardą granicą 64 GB byłoby ok. $N = 210$.

Pomysły na przesunięcie limitu:
- większe $beta h$ dla dużych $N$ - lepsze uwarunkowanie kosztem dokładności,
- rozkład Cholesky'ego ($Phi$ jest symetryczna, dodatnio określona) z nadpisaniem macierzy w miejscu - ok. 2 razy mniej obliczeń i brak kopii, czyli o połowę mniej pamięci,
- funkcje o zwartym nośniku - macierz rzadka, dużo mniej pamięci i czasu, ale gorsza dokładność,
- `float32` - połowa pamięci, ale za mała precyzja przy źle uwarunkowanej macierzy,
- podział dziedziny na mniejsze fragmenty - kilka małych układów zamiast jednego dużego, ale bardziej złożona implementacja.

= Wnioski

+ Interpolacja RBF jest bardzo dokładna: test RMS spada z $2.5 dot 10^(-2)$ ($N = 5$) do $1.4 dot 10^(-7)$ ($N = 25$), a błędy testowe są zbliżone do strojących.
+ Dobór $beta$ to kompromis między dokładnością a uwarunkowaniem; optimum leży zwykle tuż przy granicy uwarunkowania, a jej przekroczenie widać dopiero po sprawdzeniu błędu w centrach - solver nie zgłasza błędu.
+ $t_"fit"$ rośnie jak $N^6$, dopóki macierz mieści się w RAM; po przekroczeniu RAM (od $N approx 160$) czas rośnie dużo szybciej. $t_"err"$ rośnie ok. jak $N^2$ i jest pomijalny.
+ Praktyczny limit to $N = 50$ (uwarunkowanie). Obliczeniowo udało się dojść do $N = 170$ ($208 "s"$); przy $N = 180$ zużycie pamięci sięgnęło 33 GB z teoretycznych 64 GB (16 GB RAM + 48 GB pliku stronicowania) i obliczenia przerwaliśmy.
