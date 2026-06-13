# cavity3d — 3D lid-driven cavity (HPC, C++20)

Nestlačitelné Navier-Stokesovy rovnice ve 3D, řešené **Chorinovou projekční
metodou** na **MAC staggered gridu**, paralelizované přes **OpenMP** (a MPI).

---

# ▶️ JAK TO SPUSTIT (GUI)

> ### 1) Sestav (jednou)
> ```bash
> cd /home/ivand/hpc/hpc_simple
> # solvery:
> g++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d.cpp    -o cavity3d
> g++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d_mg.cpp -o cavity3d_mg
> mpic++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d_mpi.cpp -o cavity3d_mpi
> # GUI:
> cmake -S gui -B gui/build && cmake --build gui/build -j
> ```
>
> ### 2) Spusť GUI — ⚠️ **z kořene projektu** (kvůli „pracovnímu adresáři")
> ```bash
> cd /home/ivand/hpc/hpc_simple
> ./gui/build/cfd_cube_qt
> ```
>
> ### 3) Přes MobaXterm (X11) — nejdřív ověř displej
> ```bash
> echo $DISPLAY      # musí být neprázdné, např. localhost:10.0
> ```
> Když je prázdné → zapni v MobaXtermu **X server** (zelené „X" vpravo nahoře)
> a v SSH session **X11-Forwarding**, pak se znovu připoj.
>
> ### 4) V okně
> - **pracovní adresář** musí ukazovat na `/home/ivand/hpc/hpc_simple` (tlačítko **„…"** = výběr složky).
> - vyber solver → nastav N / Re / kroky / vlákna → **▶ Play**.
> - dole běží **monitor reziduí** (živě), nahoře 2D řez + 3D doména.
> - **■ Stop** zastaví výpočet · **Konec** zavře okno.

---

> 📊 Podrobné srovnání všech tří solverů (numerická účinnost, korektnost MPI
> dekompozice, škálování) — viz **[BENCHMARKS.md](BENCHMARKS.md)**.
>
> 🖥️ Qt **viewer & spouštěč** (2D řezy, 3D doména, živá konvergence; funguje
> přes MobaXterm / X11) — viz **[gui/README.md](gui/README.md)**.
>
> 🧪 Možnosti **testování** (V&V: smoke, divergence, shoda solverů, MMS, Ghia
> validace, grid convergence) — viz **[TESTING.md](TESTING.md)**.
>
> 🗺️ Další **etapy** projektu (mesher, atmosférický dycore, MPI+MG) — viz **[ROADMAP.md](ROADMAP.md)**.

## Úloha

- Doména: jednotková krychle `[0,1]³ m`
- Víko: horní stěna (`z = 1`) se pohybuje v `+x` rychlostí `U = 1 m/s`
- Ostatní stěny: no-slip
- Uvnitř: **3 pevné krychličky** (immersed no-slip překážky, maska buněk)
- `Re = U·L/ν` je parametr → `ν = U·L/Re`

## Numerika

| Krok | Co | Diskretizace |
|------|----|--------------|
| 1. Predictor | `u* = uⁿ + dt(-(u·∇)u + ν∇²u)` | explicitně, 2. řád centrálně |
| 2. Poisson   | `∇²p = (1/dt)∇·u*` | red-black SOR (ω = 1.7) |
| 3. Corrector | `uⁿ⁺¹ = u* − dt·∇p` | divergence-free korekce |

MAC grid (rychlosti na stěnách, tlak v centrech) dává přesnou dualitu
divergence/gradient — **žádný checkerboard v tlaku**. Stěny a překážky vstupují
do Poissona jako uzavřené stěny → homogenní Neumann (`∂p/∂n = 0`).

## HPC

- **OpenMP** přes mřížku s `collapse(2)`; **red-black barvení** odstraňuje
  loop-carried závislost obyčejného Gauss-Seidela → datově paralelní.
- **First-touch** inicializace polí → stránky přistanou na NUMA uzlu, který je používá.
- Plochý `std::vector<double>`, `i` nejrychlejší → unit-stride vnitřní smyčka, SIMD.
- Monitoring `max|div|` (zdraví projekce) a `MLUPS`.

## Build

```bash
cmake -B build && cmake --build build -j
# nebo přímo:
g++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d.cpp -o cavity3d
```

## Spuštění

```bash
# argy: N (cells/strana)  Re  nsteps  out_every
OMP_NUM_THREADS=8 ./build/cavity3d 64 100 4000 1000
```

Výstup: `cavity_<step>.vtk` (legacy VTK STRUCTURED_POINTS) → otevři v **ParaView**.
Pole: `pressure`, `solid` (maska překážek), `velocity` (vektor v centru buňky).

## Vizualizace v ParaView

1. Načti `cavity_*.vtk`
2. `solid` → Threshold (1) = překážky; `velocity` → Glyph / Stream Tracer
3. Slice rovinou `z` pro klasický cavity vír

## Poznámky bez příkras

- Explicitní advekce/difuze → `dt` omezený CFL i difuzí; pro vysoké `Re`
  na jemné mřížce poroste počet kroků. Steady-state poznáš podle ustálení polí.
- SOR je robustní a dobře paralelní, ale ne nejrychlejší. Proto je vedle něj
  **multigrid** varianta `cavity3d_mg.cpp` (viz níže).
- Škálování za hranici jednoho uzlu = **MPI domain decomposition** (halo výměny),
  přesně jako to dělá OpenFOAM. Tady je to záměrně shared-memory baseline.
- `solid` překážky jsou „schodišťové" (cell-masked). Pro hladké stěny by se
  hodila cut-cell / immersed boundary metoda.

## Varianta: geometrický multigrid (`cavity3d_mg.cpp`)

Stejná fyzika, ale tlakový Poisson řeší **geometrický multigrid V-cycle** místo SOR.
SOR rychle utlumí vysoké frekvence chyby, ale na hladké dlouhovlnné chybě se plazí
→ počet iterací roste ~O(N). Multigrid řeší každou vlnovou délku na vlastní úrovni
mřížky → konvergence skoro **nezávislá na N**.

Komponenty V-cyklu: red-black GS smoother, full-weighting restrikce (průměr přes
fluidní potomky), piecewise-constant prolongace, re-diskretizovaný maskovaný
operátor na každé úrovni, koarsenování masky (hrubá buňka solid ⟺ všech 8 jemných
potomků solid), odečet střední hodnoty kvůli Neumann null-space.

```bash
g++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d_mg.cpp -o cavity3d_mg
OMP_NUM_THREADS=8 ./cavity3d_mg 64 100 4000 1000 4   # poslední arg = V-cykly/krok
```

**Benchmark (64³, 100 kroků, 8 vláken):**

| Solver | čas | max\|div\| |
|--------|-----|-----------|
| SOR (60 sweepů) | 22.9 s | 2.3·10⁻⁴ |
| Multigrid (4 V-cykly) | **6.4 s** | **4.4·10⁻⁷** |

~3.6× rychleji a o ~3 řády nižší divergence.

## Varianta: MPI + OpenMP hybrid (`cavity3d_mpi.cpp`)

Distribuovaná paměť — škálování za hranici jednoho uzlu, přesně jako OpenFOAM.
**1D slab dekompozice v ose z**: z je nejpomaleji se měnící index, takže každá
z-rovina je souvislý blok v paměti → halo výměna je jeden `MPI_Sendrecv`
`nx·ny` doublů, žádné packování. Uvnitř každého ranku běží OpenMP (hybrid).

- Každý rank vlastní `nzl` vrstev buněk + 1 ghost vrstvu na každé z-straně.
- `exchange()` swapne hraniční roviny se sousedem (`MPI_PROC_NULL` = no-op na okraji domény).
- Tlak: distribuovaný red-black SOR — p-halo se vyměňuje **mezi barvami** (každá
  barva čte druhou přes rozhraní). Neumann null-space se odečítá globálně přes `MPI_Allreduce`.
- Z-stěny (no-slip dole, pohyblivé víko nahoře) aplikují koncové ranky do svých z-ghostů.
- Výstup: každý rank interpoluje slab do center, rank 0 sesbírá (`MPI_Gatherv`,
  slaby se řadí podle ranku = globální pořadí) a zapíše **jeden** VTK ve stejném
  formátu jako sériová verze → výsledky jdou přímo porovnat.

```bash
mpic++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d_mpi.cpp -o cavity3d_mpi
mpirun -np 4 ./cavity3d_mpi 64 100 4000 1000
OMP_NUM_THREADS=3 mpirun -np 4 ./cavity3d_mpi 64 100 4000 1000   # hybrid 4×3 = 12
```

**Korektnost (64³, 100 kroků):** `max|div| = 2.308·10⁻⁴` identicky pro np = 1, 2, 4
i pro sériovou verzi; rychlostní pole sériové vs MPI(np=4) se shoduje na 10⁻⁶
(= tiskaná přesnost VTK).

**Škálování (64³, 100 kroků, 12 jader celkem):**

| Konfigurace | čas | zrychlení |
|-------------|-----|-----------|
| np=1 × 12 vláken | 53.0 s | 1.0× |
| np=2 × 6 vláken  | 17.1 s | 3.1× |
| np=4 × 3 vlákna  | 9.1 s  | 5.8× |

Pozn.: čisté OpenMP na 12 vláknech (np=1) je pomalejší než hybrid — typický
projev memory-bandwidth / NUMA kontence, kterou rozdělení na MPI ranky zmírní.
To je přesně ten důvod, proč se v praxi jede hybrid MPI+OpenMP, ne čisté OpenMP.

## Limity MPI verze (bez příkras)

- Poisson je distribuovaný **SOR**, ne multigrid. MG přes MPI ranky (koarsenování
  + paralelní hrubý solver) je výrazně složitější; tady je záměrně SOR. Spojení
  „MPI + geometrický multigrid" je logický další krok.
- Dekompozice je **1D** (jen z). Pro velké běhy je lepší **3D** dekompozice
  (menší poměr halo/objem). 1D je tu pro čitelnost.
- VTK se sbírá na rank 0 — pohodlné, ale na velkých mřížkách je úzké hrdlo.
  Škálovatelně by se psalo paralelně (pieces `.pvti`, nebo MPI-IO / HDF5).
