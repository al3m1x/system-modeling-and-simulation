#set page(paper: "a4", margin: 2.2cm, numbering: "1")
#set text(lang: "pl", size: 10pt)
#set par(justify: true)
#set math.equation(numbering: "(1)", supplement: none)
#show heading.where(level: 1): set text(size: 13pt)
#show heading.where(level: 2): set text(size: 11pt)
#show heading: set block(above: 1.4em, below: 0.9em)
#show table: set text(size: 9pt)

#let tab(header, rows, align: right) = table(
  columns: header.len(),
  align: align,
  stroke: none,
  inset: (x: 0.6em, y: 0.42em),
  table.hline(stroke: 0.5pt),
  table.header(..header),
  table.hline(stroke: 0.3pt),
  ..rows.flatten(),
  table.hline(stroke: 0.5pt),
)

// wpis tabeli strojenia: zwykły (ok), wybrany (pogrubiony) lub niewiarygodny (szary, z gwiazdką)
#let ok(v) = [#v]
#let sel(v) = [*#v*]
#let bad(v) = text(fill: luma(140))[#v\*]

#align(center)[
  #text(size: 11pt)[Modelowanie i symulacja systemów]

  #v(0.2em)
  #text(size: 14pt, weight: "bold")[Laboratorium 4: Interpolacja z użyciem radialnych funkcji bazowych (RBF)]

  #v(0.6em)
  #text(size: 11pt)[
    Sebastian Kwaśniak, 188807 \
    Juliusz Radziszewski, 193504
  ]
]
#v(0.8em)

= Zadanie

Implementujemy dwuwymiarową interpolację z użyciem gaussowskich radialnych funkcji bazowych dla funkcji z zestawu 4:

$ f(x, y) = sin((5 pi)/6 x) sin((6 pi)/7 y) exp[-5/36 (x - 0.72)^2], quad (x, y) in D = [0, 2.4] times [0, 3.5]. $

Zestaw podaje własną dziedzinę, dlatego zamiast kwadratu $[0, 1]^2$ z instrukcji siatka $N times N$ ma węzły $x_i = i dot 2.4 \/ (N - 1)$, $y_j = j dot 3.5 \/ (N - 1)$, $i, j = 0, ..., N - 1$. Wszystkie $K = N^2$ węzły są centrami RBF, a dane to $F_i = f(bold(x)_i)$. Zadanie obejmuje dobór parametru kształtu $beta$ dla $N = 5, 9, 13, 17, 25$, ocenę błędu na niezależnym zbiorze testowym, wykres interpolantu oraz pomiar czasu obliczeń i wyznaczenie praktycznego limitu rozmiaru siatki.

= Metoda rozwiązania

Interpolant jest sumą $K$ funkcji Gaussa umieszczonych w centrach:

$ s_beta (bold(x)) = sum_(i=1)^K a_i phi_beta (norm(bold(x) - bold(x)_i)_2), quad phi_beta (r) = exp[-(beta r)^2], quad beta > 0. $

Żądając, by interpolant przechodził przez dane ($s_beta (bold(x)_j) = F_j$ dla $j = 1, ..., K$), otrzymujemy układ $K$ równań liniowych

$ Phi bold(a) = bold(F), quad Phi_(i j) = phi_beta (norm(bold(x)_i - bold(x)_j)_2). $

Macierz $Phi$ jest symetryczna i ma jedynki na przekątnej ($phi_beta (0) = 1$). Program napisano w Pythonie (NumPy + Matplotlib). Funkcja `fit` składa macierz $Phi$ (funkcja `basis_matrix`, kwadraty odległości liczone działaniami w miejscu) i rozwiązuje układ bezpośrednio funkcją `np.linalg.solve` (rozkład LU). Funkcja `evaluate` liczy $s_beta$ w dowolnych punktach jako iloczyn macierzy $Q times K$ wartości $phi_beta$ przez wektor wag. Funkcja `errors` przyjmuje model, funkcję $f$ i punkty $bold(q)_j$ i zwraca

$ e_j = s_beta (bold(q)_j) - f(bold(q)_j), quad E_"RMS" = sqrt(1/Q sum_(j=1)^Q e_j^2), quad E_max = max_(1 <= j <= Q) |e_j|. $

*Punkty strojące i testowe.* Generator inicjujemy raz (`numpy.random.default_rng(42)`, seed $= 42$) i wykonujemy dwa kolejne losowania `rng.random((200, 2))`, przeskalowane do $D$. Pierwszy zbiór ($Q = 200$) służy do doboru $beta$, drugi (również 200 punktów) - wyłącznie do końcowej oceny wybranego dopasowania. Oba zbiory są stałe w całym eksperymencie.

*Dobór $beta$.* Kandydatów podajemy jako iloczyn $beta h$, gdzie $h$ to krok siatki. Ponieważ kroki w kierunkach $x$ i $y$ są różne, przyjęto większy z nich: $h = max(h_x, h_y) = 3.5 \/ (N - 1)$. Dla każdego $N$ sprawdzano tych samych kandydatów $beta h in {0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.7, 1, 2, 4}$ - zestaw startowy z instrukcji zagęszczono w przedziale $[0.1, 0.5]$, bo tam wypadały najlepsze dopasowania. `np.linalg.solve` nie ostrzega o złym uwarunkowaniu macierzy, dlatego dla każdego dopasowania rejestrujemy wyjątek solvera (`LinAlgError`) oraz sprawdzamy, czy wyniki są skończone i czy interpolant odtwarza dane w centrach: dopasowanie uznajemy za wiarygodne, gdy $max_i |s_beta (bold(x)_i) - F_i| < 10^(-6)$. Spośród wiarygodnych dopasowań wybieramy to o najmniejszym błędzie $E_"RMS"$ na zbiorze strojącym.

*Pomiar czasu.* Czas $t_"fit"$ obejmuje złożenie macierzy $Phi$ i rozwiązanie układu (siatka i wartości $F_i$ są przygotowane przed uruchomieniem stopera), a czas $t_"err"$ - wywołanie procedury błędu dla 200 punktów testowych (obliczenie $s_beta$ i $f$ oraz obu miar błędu). Dobór parametru, rysowanie i zapis do pliku są poza pomiarem. Przed pomiarami procedury rozgrzano na siatce $10 times 10$. Czas mierzono funkcją `time.perf_counter()`, a raportowana jest mediana z 3 powtórzeń. Dla $N <= 25$ użyto $beta$ z doboru, a dla większych siatek ostatniego wybranego ilorazu $beta h = 0.15$, czyli $beta = 0.15 (N - 1) \/ 3.5$. Błąd w centrach i test RMS dla tabeli czasów liczono poza stoperem.

Obliczenia wykonano na komputerze z procesorem AMD Ryzen 5 PRO 8540U i 16 GB RAM (Python 3.13.12, NumPy 2.3.4).

= Wyniki

== Dobór parametru kształtu

#figure(
  align(center, tab(
    ([$beta h$], [$N = 5$], [$N = 9$], [$N = 13$], [$N = 17$], [$N = 25$]),
    (
      ([0.10], bad[6.09e-01], bad[1.02e+00], bad[9.70e-03], bad[9.47e-04], bad[2.02e-06]),
      ([0.15], bad[2.48e-01], bad[3.74e-02], bad[5.20e-04], bad[6.02e-07], sel[9.55e-08]),
      ([0.20], bad[2.30e-01], bad[5.36e-04], bad[2.20e-05], sel[5.45e-07], bad[7.01e-07]),
      ([0.25], ok[2.08e-01], bad[2.69e-05], sel[2.47e-05], ok[3.77e-06], ok[1.63e-06]),
      ([0.30], ok[1.83e-01], ok[5.32e-04], ok[4.30e-05], ok[2.11e-05], ok[2.46e-05]),
      ([0.35], ok[1.56e-01], ok[8.31e-04], ok[1.16e-04], ok[1.74e-04], ok[1.15e-04]),
      ([0.40], ok[1.29e-01], sel[3.71e-04], ok[6.43e-04], ok[5.57e-04], ok[3.11e-04]),
      ([0.50], ok[7.61e-02], ok[3.42e-03], ok[2.96e-03], ok[2.04e-03], ok[1.00e-03]),
      ([0.70], sel[2.76e-02], ok[1.59e-02], ok[9.29e-03], ok[5.87e-03], ok[2.73e-03]),
      ([1], ok[1.09e-01], ok[2.62e-02], ok[1.42e-02], ok[8.80e-03], ok[4.10e-03]),
      ([2], ok[2.61e-01], ok[1.32e-01], ok[1.07e-01], ok[9.89e-02], ok[9.44e-02]),
      ([4], ok[3.87e-01], ok[3.69e-01], ok[3.71e-01], ok[3.69e-01], ok[3.69e-01]),
    ),
  )),
  kind: table,
  caption: [Błąd $E_"RMS"$ na zbiorze strojącym dla wszystkich kandydatów $beta h$. Pogrubiono wybrane dopasowania; szare wartości z gwiazdką to dopasowania niewiarygodne (błąd w centrach $>= 10^(-6)$).],
) <strojenie>

Optymalny iloczyn $beta h$ maleje wraz z $N$: $0.7$, $0.4$, $0.25$, $0.2$ i $0.15$ dla kolejnych siatek. Mniejsze $beta h$ oznacza szersze funkcje Gaussa, które lepiej przybliżają gładką funkcję, ale wiersze macierzy $Phi$ stają się do siebie coraz bardziej podobne i macierz jest coraz gorzej uwarunkowana. Dla $beta h = 0.1$ dopasowanie jest niewiarygodne przy każdym $N$, a dla $N = 9$ - nawet do $beta h = 0.25$. W kilku przypadkach odrzucone dopasowanie miało mniejszy błąd strojący niż wybrane (np. $N = 9$, $beta h = 0.25$: $2.69 dot 10^(-5)$ wobec $3.71 dot 10^(-4)$, przy błędzie w centrach $1.29 dot 10^(-6)$). Granica wiarygodności nie jest ostra: dla $N = 25$ dopasowanie z $beta h = 0.15$ spełnia kryterium (błąd w centrach $4.64 dot 10^(-7)$), a z $beta h = 0.2$ już nie ($1.21 dot 10^(-6)$). Solver ani razu nie zgłosił błędu i nie pojawiły się wartości nieskończone ani NaN - złe uwarunkowanie objawiało się wyłącznie utratą dokładności w centrach.

Dla dużych $beta h$ ($2$, $4$) macierz jest bliska jednostkowej i dane w centrach są odtwarzane z dokładnością maszynową (błąd rzędu $10^(-16)$), ale wąskie funkcje Gaussa opadają do zera między węzłami i błąd strojący wynosi $0.09$-$0.39$. Na małej siatce ($N = 5$, $beta h = 0.7$) interpolant odtwarza wartości w centrach z błędem $2.6 dot 10^(-14)$, czyli z dokładnością numeryczną.

== Błędy dla wybranych parametrów

#figure(
  align(center, tab(
    ([$N$], [$K = N^2$], [$beta h$], [$beta$], [Tuning RMS], [Test RMS], [Test max]),
    (
      ([5], [25], [0.70], [0.80], [2.76e-02], [2.82e-02], [7.76e-02]),
      ([9], [81], [0.40], [0.91], [3.71e-04], [3.26e-04], [1.26e-03]),
      ([13], [169], [0.25], [0.86], [2.47e-05], [1.96e-05], [1.17e-04]),
      ([17], [289], [0.20], [0.91], [5.45e-07], [4.11e-07], [2.99e-06]),
      ([25], [625], [0.15], [1.03], [9.55e-08], [6.91e-08], [6.10e-07]),
    ),
  )),
  kind: table,
  caption: [Wybrany parametr kształtu oraz błędy na zbiorze strojącym i testowym (seed $= 42$).],
) <bledy>

Błąd szybko maleje ze wzrostem siatki: test RMS spada z $2.82 dot 10^(-2)$ dla $N = 5$ do $6.91 dot 10^(-8)$ dla $N = 25$, czyli o ponad pięć rzędów wielkości przy 25-krotnym wzroście liczby centrów. Błędy na zbiorze testowym są bardzo bliskie błędom strojącym (stosunek od $0.72$ do $1.02$), więc wybór $beta$ nie jest dopasowany do konkretnych punktów strojących, a błąd strojący nie zawyża dokładności. Błąd maksymalny jest od ok. 3 ($N = 5$) do ok. 9 ($N = 25$) razy większy od RMS - przy gęstszych siatkach największe błędy skupiają się w nielicznych punktach.

== Wykres interpolantu

#figure(image("fig_interpolant.png", width: 70%), kind: image, caption: [Interpolant $s_beta (x, y)$ dla $N = 25$ i $beta = 1.03$ ($beta h = 0.15$), obliczony na siatce $200 times 200$ punktów.])

Interpolant ma sześć ekstremów ułożonych w szachownicę - zera funkcji $sin(5 pi x \/ 6)$ leżą w $x = 0, 1.2, 2.4$, a funkcji $sin(6 pi y \/ 7)$ w $y = 0, 7\/6, 7\/3, 3.5$. Czynnik $exp[-5\/36 (x - 0.72)^2]$ osłabia ekstrema w prawej kolumnie ($x approx 1.8$) do ok. $0.85$ wartości ekstremów lewej kolumny. Przy test RMS rzędu $10^(-7)$ interpolant jest na wykresie nieodróżnialny od funkcji $f$.

== Czas obliczeń

#figure(
  align(center, tab(
    ([$N$], [$K = N^2$], [$beta$], [$t_"fit"$ [s]], [$t_"err"$ [s]], [Test RMS], [Status]),
    (
      ([5], [25], [0.80], [0.0001], [0.000169], [2.82e-02], [ok]),
      ([9], [81], [0.91], [0.0003], [0.000349], [3.26e-04], [ok]),
      ([13], [169], [0.86], [0.0012], [0.000696], [1.96e-05], [ok]),
      ([17], [289], [0.91], [0.0018], [0.000574], [4.11e-07], [ok]),
      ([25], [625], [1.03], [0.0204], [0.002719], [6.91e-08], [ok]),
      ([35], [1225], [1.46], [0.0786], [0.003082], [4.87e-07], [niewiarygodny ($2.3 dot 10^(-6)$)]),
      ([50], [2500], [2.10], [0.4642], [0.006473], [4.63e-08], [ok]),
      ([70], [4900], [2.96], [2.8505], [0.011477], [5.97e-07], [niewiarygodny ($5.3 dot 10^(-6)$)]),
      ([80], [6400], [3.39], [5.5406], [0.013650], [3.04e-05], [niewiarygodny ($4.3 dot 10^(-4)$)]),
      ([90], [8100], [3.81], [12.3653], [0.020422], [5.68e-06], [niewiarygodny ($1.1 dot 10^(-4)$)]),
      ([100], [10000], [4.24], [6.1444], [0.023125], [3.60e-06], [niewiarygodny ($7.0 dot 10^(-5)$)]),
      ([120], [14400], [5.10], [16.0495], [0.037503], [8.57e-04], [niewiarygodny ($2.2 dot 10^(-2)$)]),
      ([140], [19600], [5.96], [36.4891], [0.051078], [3.24e-04], [niewiarygodny ($7.6 dot 10^(-3)$)]),
      ([160], [25600], [6.81], [96.7673], [0.123264], [2.55e-03], [niewiarygodny ($1.5 dot 10^(-1)$)]),
    ),
  )),
  kind: table,
  caption: [Czasy dopasowania i oceny błędu (mediana z 3 powtórzeń; AMD Ryzen 5 PRO 8540U, 16 GB RAM, Python 3.13.12, NumPy 2.3.4). Dla $N > 25$ użyto $beta h = 0.15$. W kolumnie statusu podano w nawiasie maksymalny błąd w centrach.],
) <czasy>

Przy $K = N^2$ złożenie gęstej macierzy $Phi$ wymaga $O(K^2) = O(N^4)$ operacji i pamięci, bezpośrednie rozwiązanie układu - $O(K^3) = O(N^6)$ operacji, a obliczenie interpolantu w $Q$ punktach - $O(Q K)$, czyli przy stałym $Q = 200$ tylko $O(N^2)$. Dla dużych $N$ czas $t_"fit"$ powinien więc rosnąć w przybliżeniu jak $N^6$, a $t_"err"$ - jak $N^2$.

Zmierzony czas $t_"fit"$ rośnie od $0.46 "s"$ dla $N = 50$ do $96.8 "s"$ dla $N = 160$ (208 razy przy $3.2$-krotnym wzroście $N$). Lokalny wykładnik wzrostu zwiększa się z $N$: między $N = 50$ a $100$ wynosi ok. $3.7$, między $100$ a $140$ - ok. $5.3$, a między $100$ a $160$ - ok. $5.9$, co zbliża się do przewidywanego $N^6$. Dla małych siatek przeważają stałe narzuty (wywołania funkcji, alokacja), więc czasy rosną wolniej. Odstaje pomiar dla $N = 90$ ($12.4 "s"$, więcej niż $6.1 "s"$ dla $N = 100$) - prawdopodobnie jest to zakłócenie pomiaru, którego mediana z 3 powtórzeń nie usunęła. Wzrost między $N = 140$ a $160$ (wykładnik ok. $7.3$) jest szybszy niż $N^6$; przy $N = 160$ macierz wraz z kopią w solverze zajmuje ok. $10.5 "GB"$ z 16 GB pamięci, więc na wynik prawdopodobnie wpływa obciążenie pamięci.

Czas $t_"err"$ między $N = 25$ a $140$ wzrósł ok. 19 razy przy $5.6$-krotnym wzroście $N$ (wykładnik ok. $1.7$), a między $N = 50$ a $140$ - jak $N^(2.0)$, zgodnie z $O(Q K)$. Ocena błędu jest o 2-3 rzędy wielkości tańsza od dopasowania (dla $N = 140$: $0.05 "s"$ wobec $36.5 "s"$), więc o koszcie obliczeń decyduje rozwiązanie układu.

Przy stałym $beta h = 0.15$ zwiększanie siatki ponad $N = 25$-$50$ nie poprawia dokładności. Najmniejszy test RMS ($4.63 dot 10^(-8)$) uzyskano dla $N = 50$, a dla większych siatek błąd w centrach i test RMS rosną (do $0.15$ i $2.55 dot 10^(-3)$ dla $N = 160$), bo uwarunkowanie macierzy pogarsza się wraz z liczbą centrów.

== Praktyczny limit

Jako budżet czasu dla pojedynczego dopasowania przyjęto $60 "s"$, a dostępną pamięć ogranicza 16 GB RAM. Zapotrzebowanie na pamięć szacujemy przed alokacją: sama macierz $Phi$ zajmuje $8 K^2 = 8 N^4$ bajtów, a w szczycie potrzebne są dwie tablice $K times K$ (przy składaniu macierzy funkcja `basis_matrix` trzyma jednocześnie $r^2$ i składową $Delta y^2$, a `np.linalg.solve` pracuje na kopii macierzy), czyli ok. $16 N^4$ bajtów:

#figure(
  align(center, tab(
    ([$N$], [$K$], [Macierz $8 N^4$], [Szczyt $approx 16 N^4$]),
    (
      ([140], [19600], [3.1 GB], [6.1 GB]),
      ([160], [25600], [5.2 GB], [10.5 GB]),
      ([180], [32400], [8.4 GB], [16.8 GB]),
    ),
  )),
  kind: table,
  caption: [Szacowane zapotrzebowanie na pamięć (liczby podwójnej precyzji).],
)

W budżecie czasu i pamięci mieszczą się wszystkie siatki do $N = 140$ ($t_"fit" = 36.5 "s"$). Dla $N = 160$ macierz mieści się jeszcze w pamięci, ale dopasowanie trwa $96.8 "s"$ i przekracza budżet, a kolejny rozmiar $N = 180$ wymagałby ok. $16.8 "GB"$, czyli więcej niż zainstalowana pamięć. Żadna z tych siatek nie daje jednak rozwiązania numerycznie użytecznego. Największą siatką spełniającą wszystkie warunki jest $N = 50$ ($K = 2500$, $t_"fit" = 0.46 "s"$, test RMS $4.63 dot 10^(-8)$, błąd w centrach $< 10^(-6)$). Kolejną próbę ($N = 70$) zatrzymało złe uwarunkowanie macierzy (błąd w centrach $5.3 dot 10^(-6)$), a nie czas ani pamięć. Od $N = 120$ błąd w centrach przekracza $10^(-2)$, a test RMS jest większy niż dla siatki $9 times 9$.

== Pomysły na przesunięcie limitu

- *Większe $beta h$ dla dużych siatek* (np. $0.3$-$0.5$) - poprawia uwarunkowanie, które jest obecnie głównym ograniczeniem, kosztem dokładności: dla $N = 25$ błąd strojący przy $beta h = 0.5$ wynosi $10^(-3)$ wobec $9.6 dot 10^(-8)$ przy $beta h = 0.15$.
- *Rozkład Cholesky'ego zamiast LU* - macierz $Phi$ jest symetryczna i dodatnio określona, więc rozkład Cholesky'ego wymaga ok. połowy operacji ($K^3 \/ 3$ zamiast $2 K^3 \/ 3$) i może nadpisać macierz w miejscu bez kopii (ok. $8 N^4$ zamiast $16 N^4$ bajtów). Dotyczy czasu i pamięci; przy bardzo złym uwarunkowaniu rozkład może się nie powieść, co jednak jest użytecznym sygnałem utraty dokładności.
- *Składanie macierzy blokami wierszy* - usuwa drugą tablicę $K times K$ przy składaniu i obniża szczytowe zużycie pamięci, bez wpływu na wynik.
- *Obliczenia w pojedynczej precyzji (`float32`)* - połowa pamięci i szybsze operacje, ale tylko ok. 7 cyfr znaczących, co przy źle uwarunkowanej macierzy jest nie do przyjęcia dla małych $beta h$.
- *Funkcje o zwartym nośniku (np. Wendlanda) lub obcięte funkcje Gaussa* - macierz staje się rzadka, więc pamięć i czas rosną znacznie wolniej niż $N^4$ i $N^6$; kosztem jest mniejsza dokładność i konieczność doboru promienia nośnika.
- *Rozkład dziedziny (lokalne interpolanty łączone np. metodą podziału jedności)* - wiele małych układów zamiast jednego dużego zmniejsza czas, pamięć i problemy z uwarunkowaniem, kosztem bardziej złożonej implementacji i dodatkowego błędu na styku poddziedzin.
- *Metody iteracyjne z prekondycjonowaniem* - nie wymagają rozkładu macierzy, ale przy źle uwarunkowanej macierzy $Phi$ zbiegają wolno.

= Wnioski

+ Interpolacja RBF z funkcją Gaussa jest bardzo dokładna dla gładkiej funkcji: test RMS maleje z $2.8 dot 10^(-2)$ dla $N = 5$ do $6.9 dot 10^(-8)$ dla $N = 25$, a błędy na zbiorze testowym są bliskie błędom strojącym, więc dobór $beta$ nie jest przeuczony.
+ Dobór $beta$ to kompromis między dokładnością a uwarunkowaniem: optymalne $beta h$ maleje z $N$ (od $0.7$ do $0.15$) aż do granicy, za którą solver traci dokładność. `np.linalg.solve` tego nie sygnalizuje - utratę dokładności wykrywa dopiero sprawdzenie odtworzenia danych w centrach.
+ Czas dopasowania rośnie dla dużych $N$ w przybliżeniu jak $N^6$ (lokalny wykładnik $5.3$-$5.9$ dla $N >= 100$), a czas oceny błędu - jak $N^2$, zgodnie z kosztami $O(K^3)$ i $O(Q K)$.
+ Praktyczny limit to $N = 50$ ($K = 2500$, $t_"fit" = 0.46 "s"$): przy $beta h = 0.15$ większe siatki są źle uwarunkowane. Budżet czasu $60 "s"$ zostałby przekroczony przy $N = 160$ ($96.8 "s"$), a pamięć - przy $N = 180$ (ok. $16.8 "GB"$).
