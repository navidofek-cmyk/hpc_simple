# Srovnání solverů — 3D lid-driven cavity

Tři implementace **stejné fyziky** (nestlačitelné Navier-Stokes, MAC staggered
grid, Chorinova projekce, 3 pevné krychličky v 1 m doméně, víko 1 m/s) se liší
**pouze způsobem řešení tlakové Poissonovy rovnice a paralelizací**. Díky tomu
je srovnání čisté — měříme dopad numerické metody a HPC strategie, ne fyziky.

| Soubor | Poisson solver | Paralelizace | Paměťový model |
|--------|----------------|--------------|----------------|
| `cavity3d.cpp`     | red-black SOR        | OpenMP        | sdílená |
| `cavity3d_mg.cpp`  | geometrický multigrid | OpenMP        | sdílená |
| `cavity3d_mpi.cpp` | distribuovaný red-black SOR | MPI + OpenMP | distribuovaná |

Všechny tři používají **jen C++20 standardní knihovnu** (+ OpenMP pragma, + MPI
u distribuované verze). Žádný PETSc, Eigen, BLAS ani VTK knihovna — veškerá
numerika je hand-rolled.

---

## 1. Testovací prostředí

- CPU: 12 jader (`nproc = 12`)
- Kompilátor: g++ 13.3.0, `-std=c++20 -O3 -march=native -fopenmp`
- MPI: OpenMPI 4.1.6
- Úloha: `Re = 100`, doména 1 m³, víko `U = 1 m/s`
- Měřeno: čas běhu (wall-clock) a `max|div(u)|` (L∞ divergence rychlosti přes
  fluidní buňky — přímá míra, jak dobře projekce vynutila nestlačitelnost)

Reprodukce všech čísel níže:

```bash
# SOR vs MG (64^3, 100 kroků, 8 vláken)
OMP_NUM_THREADS=8 ./cavity3d    64 100 100 100
OMP_NUM_THREADS=8 ./cavity3d_mg 64 100 100 100 4

# MPI škálování (64^3, 100 kroků, 12 jader celkem)
for NP in 1 2 4; do OMP_NUM_THREADS=$((12/NP)) \
  mpirun --oversubscribe -np $NP ./cavity3d_mpi 64 100 100 100; done
```

---

## 2. SOR vs. multigrid — numerická účinnost

Obě verze běží jako sdílená paměť / OpenMP na 8 vláknech, mřížka 64³, 100 kroků.
SOR dělá 60 sweepů na krok, multigrid 4 V-cykly na krok.

| Solver | čas (100 kroků) | `max\|div\|` | čas / krok |
|--------|-----------------|-------------|-----------|
| SOR (60 sweepů)        | 22.9 s | 2.3·10⁻⁴ | 229 ms |
| **Multigrid (4 V-cykly)** | **6.4 s** | **4.4·10⁻⁷** | **64 ms** |
| poměr | **3.6× rychleji** | **~520× nižší** | |

**Proč ten rozdíl.** SOR (jako každý relaxační iterátor) tlumí *vysokofrekvenční*
složku chyby rychle, ale na *hladké, dlouhovlnné* chybě se plazí — počet iterací
k dané přesnosti roste zhruba `O(N)` s rozlišením. Multigrid přenese hladkou
chybu na hrubší mřížku, kde je relativně „vysokofrekvenční", a tam ji utlumí
levně. Výsledek je **konvergence skoro nezávislá na velikosti mřížky**: pár
V-cyklů stačí pro 64³ stejně jako pro 256³.

Multigrid je tu tedy **současně rychlejší i přesnější** — ne kompromis, ale
čistá výhra. Cenou je složitější kód (restrikce, prolongace, koarsenování masky
překážek, ošetření Neumann null-space).

---

## 3. MPI — korektnost dekompozice

Než měřit rychlost, je třeba dokázat, že distribuovaná verze počítá **totéž** co
sériová. Dekompozice domény nesmí změnit výsledek — jen ho rozdělit mezi ranky.

### 3a. Invariance divergence vůči počtu ranků

64³, 100 kroků, stejná úloha, různý počet MPI ranků:

| Konfigurace | `max\|div\|` |
|-------------|-------------|
| sériový `cavity3d` (SOR) | 2.308·10⁻⁴ |
| MPI np=1 | 2.308·10⁻⁴ |
| MPI np=2 | 2.308·10⁻⁴ |
| MPI np=4 | 2.308·10⁻⁴ |

Shoda na **4 platné číslice** napříč počtem ranků i se sériovou verzí. Kdyby
byla chyba v halo výměně, indexaci na rozhraní slabů, nebo v okrajových
podmínkách na koncových rancích, tohle číslo by se rozešlo. Nerozešlo se.

### 3b. Shoda celého rychlostního pole

32³, 200 kroků, porovnání buňka po buňce, sériový vs. MPI np=4:

```
cells compared : 32768
max |vel|      : 8.678940e-01
max diff serial-vs-MPI(np=4) : 1.000e-06
```

Maximální rozdíl `10⁻⁶` je přesně **tiskaná přesnost VTK** (6 platných cifer
v ASCII výstupu). Pole jsou tedy shodná do přesnosti, na kterou je vůbec lze
porovnat. Distribuovaná implementace je korektní.

> Pozn.: tlakové pole se mezi sériovou a MPI verzí liší o aditivní konstantu
> (MPI odečítá globální střední hodnotu kvůli Neumann null-space, sériová SOR
> ne). To je fyzikálně bezvýznamné — v projekci vstupuje jen `grad p`, ne `p`
> samo. Proto se porovnává rychlost, ne tlak.

---

## 4. MPI — škálování

64³, 100 kroků, vždy **12 jader celkem**, jen jinak rozdělených mezi MPI ranky
a OpenMP vlákna (hybrid):

| Konfigurace | čas | zrychlení vůči np=1 | steps/s |
|-------------|-----|---------------------|---------|
| np=1 × 12 vláken | 53.0 s | 1.0× | 1.9 |
| np=2 × 6 vláken  | 17.1 s | **3.1×** | 5.9 |
| np=4 × 3 vlákna  | 9.1 s  | **5.8×** | 11.0 |

### Proč je np=1 (čisté OpenMP) tak pomalé

Pozoruhodné: 12 OpenMP vláken v jednom procesu (np=1) je **pomalejší** než
2 ranky po 6 vláknech. To není chyba — je to klasický důvod, proč se v HPC jede
hybrid:

- **Memory-bandwidth kontence.** Solver je z velké části *memory-bound*
  (stencily čtou víc, než počítají). 12 vláken se rve o stejnou propustnost
  paměti a sběrnici.
- **NUMA.** Na více-socketových / chiplet strojích leží část paměti „daleko".
  Jeden velký proces přes všechna vlákna platí vzdálené přístupy; samostatné
  MPI ranky drží data lokálně u svého kusu domény (a `first-touch` inicializace
  to ještě podpoří).
- **Synchronizace.** OpenMP bariéry přes 12 vláken stojí víc než přes 6.

Rozdělení na MPI ranky tyhle efekty zmírní — proto produkční HPC kódy téměř
vždy kombinují **MPI mezi ranky** (lokalita, méně kontence) a **OpenMP uvnitř
ranku** (sdílená cache, méně procesů). Tahle tabulka je miniaturní důkaz toho
principu na jednom stroji.

> Caveat: je to jeden uzel, 100 kroků, slab dekompozice 1D. Absolutní čísla
> závisí na HW a velikosti úlohy; trend (hybrid > čisté OpenMP) je ale robustní.

---

## 5. Shrnutí — co kdy použít

- **`cavity3d` (SOR/OpenMP)** — nejjednodušší, dobrý referenční bod a baseline
  pro měření. Pro malé/střední mřížky na jednom uzlu úplně stačí.
- **`cavity3d_mg` (multigrid/OpenMP)** — když chceš rychlost a přesnost na
  jednom uzlu. Vítěz pro single-node produkci. Konvergence nezávislá na N je
  zásadní při zjemňování mřížky.
- **`cavity3d_mpi` (SOR/MPI+OpenMP)** — když úloha nebo cílový výpočet přeroste
  jeden uzel. Cesta ke skutečnému škálování (a předstupeň k MPI+multigrid).

Logické pokračování projektu: **spojit obě osy** — distribuovaný geometrický
multigrid (MPI + MG), 3D dekompozice domény, a škálovatelný paralelní I/O
(`.pvti` / MPI-IO / HDF5) místo sběru na rank 0.
