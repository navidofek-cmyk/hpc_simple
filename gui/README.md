# cfd_cube_qt — Qt viewer & launcher

Nativní Qt GUI pro cavity solvery: **spouštěč** (vybereš solver + parametry,
Play spustí výpočet jako podproces) a **viewer** (živý konvergenční graf z
stdoutu solveru + 2D řezy a 3D doména z VTK výstupu).

Inspirováno [cfd_simple_cube_qt](https://github.com/navidofek-cmyk/cfd_simple_cube_qt),
přizpůsobeno tomuto projektu.

## Návrh — proč takhle

- **Čistě QPainter, žádný OpenGL ani VTK knihovna.** 2D heatmapa (turbo
  colormap), 3D wireframe i graf se kreslí ručně. Důvod: **funguje přes X11
  forwarding** (MobaXterm). OpenGL přes indirect GLX bývá problém; QPainter ne.
- **Launcher = `QProcess`**, ne in-process worker. GUI spustí binárku z `src/`
  a parsuje její stdout (`step … max|div| = …`). Výhody: GUI zůstává responzivní,
  numerický core na Qt **vůbec nezávisí**, a funguje to i pro **MPI** (spustí `mpirun`).
- VTK soubory psané solverem se načítají podle čísla kroku ze stdoutu → výpočet
  vidíš „naživo", jak se objevují snímky.

## Závislosti

Qt je **systémová** závislost (ne v repu). Na Ubuntu 24.04:

```bash
# Qt6 (doporučeno, nativní pro 24.04) — stačí base, QtCharts NENÍ potřeba:
sudo apt install qt6-base-dev cmake g++

# nebo Qt5:
sudo apt install qtbase5-dev cmake g++
```

> Numerický core (`../src/*.cpp`) zůstává čistě std + OpenMP/MPI — Qt se dotýká
> jen tohoto adresáře. GUI je volitelný komponent; smažeš ho a solvery běží dál.

## Build

```bash
cd gui
cmake -B build && cmake --build build -j
# binárka: gui/build/cfd_cube_qt
```

Nejdřív zkompiluj solvery (potřebuje je launcher):

```bash
cd ..
g++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d.cpp    -o cavity3d
g++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d_mg.cpp -o cavity3d_mg
mpic++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d_mpi.cpp -o cavity3d_mpi
```

## Spuštění přes MobaXterm (X11 forwarding)

1. V MobaXtermu měj zapnuté **X11-Forwarding** (výchozí v SSH session; běží
   vestavěný X server). Po přihlášení ověř, že je nastaveno `DISPLAY`:
   ```bash
   echo $DISPLAY        # např. localhost:10.0
   ```
   Když je prázdné: připoj se přes `ssh -X user@host` (nebo zaškrtni X11 v session).
2. Spusť GUI **z kořene projektu** (kvůli „pracovnímu adresáři"):
   ```bash
   cd ~/hpc/hpc_simple
   ./gui/build/cfd_cube_qt
   ```
3. V GUI: vyber solver, nastav N/Re/kroky/vlákna (pro MPI i ranky), **Play**.
   Sleduj konvergenci dole, řezy nahoře (přepínej pole/rovinu/posuvník), 3D
   doménu táhni myší.

> Tip: přes síť je QPainter trochu lag — pro plynulost drž menší N (32–64)
> a větší „výstup každých" (méně překreslení).

## Ovládání

- **Solver**: SOR / Multigrid / MPI. Ranky se zapnou jen pro MPI, V-cykly jen pro MG.
- **pracovní adresář**: kde leží binárky solverů a kam se píší `cavity_*.vtk`
  (default = aktuální adresář). Tlačítko **„…"** otevře dialog pro výběr složky.
- **Načíst VTK…**: otevři libovolný hotový `.vtk` (i z dřívějška).
- **Načíst poslední**: najde v adresáři nejnovější `cavity*.vtk` (nejvyšší krok) a načte ho.
  Adresář se navíc **sleduje** — když přibude nový VTK (i z běhu mimo GUI), načte se sám.
- **Uložit PNG…**: uloží aktuální 2D řez.

### Záložky (taby)
- **2D řez** — jen proudové pole (heatmapa); před výpočtem prázdné.
- **2D síť** — jen výpočetní mřížka + průřez překážkami, **nezávisle na výpočtu**
  (řízeno N / rovinou / posuvníkem). Oddělené, aby se během běhu nepralo s polem.
- **3D doména** — mesh + průhledné stěny + řez rovinou.

### Vizualizace řezu
- **pole / rovina / řez (posuvník)**: co a kde se zobrazuje.
- **vektory**: glyphy rychlosti v rovině řezu.
- **streamlines**: proudnice integrované z pole rychlosti v řezu.
- **síť** (překryv 2D): mřížka (hranice buněk) přes řez; pro velká N se prořídí.
- **3D síť** (combo vyp/schéma/skutečná): mesh v 3D doméně — *skutečná* = N dílků
  na stěnách (překresluje se při změně N), *schéma* = hrubá orientační mřížka.
  Při zapnuté síti se mřížka kreslí i na rovinu řezu („řez v síti").
- 3D doména má **průhledné stěny** a promítá **aktuální 2D řez jako barevnou rovinu**
  na správné pozici (rotace myší, zoom kolečkem).

### Nastavení
Parametry (solver, N, Re, kroky, vlákna, adresář, zvolené pole/rovina, překryvy) se
ukládají při zavření a obnoví při dalším spuštění (QSettings).

## Limity (bez příkras)

- VTK se čte celé ze souboru (ASCII) — pro velké N to chvíli trvá; OK do ~128³.
- „Živost" je po krocích `výstup každých`, ne každý krok (jinak by se solver
  utopil v I/O). To je záměr.
- Žádné 3D řezání objemu / streamlines — to by chtělo VTK/OpenGL, což zde
  záměrně nepoužíváme kvůli X11. Pro pokročilou vizualizaci otevři `.vtk` v ParaView.
