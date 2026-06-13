# Testování — možnosti pro tento projekt

> ✅ **Hotový spustitelný základ:** `bash tests/run_tests.sh` — build všech tří
> solverů → smoke (vznik VTK) → divergence (< 5·10⁻³) → shoda serial SOR vs
> MPI np=2 (do 10⁻⁵). Žádný test framework, jen bash + `tests/compare_vtk.py`.
> Vrací exit 0/1, jde zapojit do CI / CTest. Pokrývá body A, B, C níže.
> Zbytek (MMS, Ghia validace, grid convergence) je dál jako možnosti.


Přehled, jak by se dal CFD solver testovat, seřazeno od nejlevnějšího po
nejhodnotnější. Rámec je klasické **V&V** (Verification & Validation), které
znáš z CFD:

- **Verification** = „řeším rovnice správně?" (numerika, kód) — MMS, řád přesnosti,
  konvergence Poissona, shoda solverů.
- **Validation** = „řeším správné rovnice?" (fyzika) — srovnání s benchmarky a daty.

Stav teď: **žádné automatizované testy.** Pár věcí jsme ale ověřili ručně
(viz `BENCHMARKS.md`): `max|div|` jako zdravotní metrika a shoda sériové vs MPI
verze na 10⁻⁶. Tenhle dokument je menu, co z toho udělat pořádně.

---

## A) Smoke / build testy — nejlevnější, dělej hned

Zkompiluje se, doběhne, vrátí 0, vznikne VTK.

```bash
g++ -std=c++20 -O3 -march=native -fopenmp src/cavity3d.cpp -o cavity3d
./cavity3d 16 100 50 50 && test -f cavity_50.vtk
```

**Chytí:** rozbití buildu, pády, regrese v I/O. **Náročnost:** triviální.

---

## B) Kontrola divergence (nestlačitelnost)

Po projekci musí být `max|div(u)|` malé (solver ho už tiskne). Test = doběhni
a zkontroluj, že je pod tolerancí.

```bash
./cavity3d_mg 32 100 200 200 4 | grep -q "max|div| = [0-9.]*e-0[5-9]"
```

**Chytí:** chybu v projekci, okrajovkách, korekci rychlosti. **Náročnost:** nízká.
Je to nejpřímější invariant solveru.

---

## C) Shoda solverů (cross-check)

SOR / multigrid / MPI musí dát **stejné rychlostní pole** (liší se jen tlak o
konstantu kvůli Neumann null-space). Už ověřeno ručně (MPI np=1/2/4 == sériový
na 10⁻⁶) — udělat z toho automatický test.

```python
# porovnej VECTORS bloky dvou VTK, max abs rozdíl < tol
```

**Chytí:** chybu specifickou pro jednu variantu (halo výměna, MG operátor).
**Náročnost:** nízká (skript na porovnání VTK už máme rozepsaný v historii).

---

## D) Method of Manufactured Solutions (MMS) — zlatý standard verifikace

Zvolíš analytické řešení `u*(x,t)`, dosadíš do rovnic → vypadne zdrojový člen `f`.
Ten přidáš do solveru a měříš, jak chyba `‖u − u*‖` klesá se zjemňováním mřížky.
Pro 2. řád centrálních schémat musí klesat **~h²**.

```
h        L2 chyba     řád
1/16     ...          —
1/32     ...          ~2.0
1/64     ...          ~2.0
```

**Chytí:** špatný řád přesnosti = skrytá chyba v diskretizaci, kterou benchmarky
nemusí odhalit. **Náročnost:** střední (nutný režim se zdrojovým členem +
periodické/Dirichlet BC). **Hodnota:** nejvyšší z verifikačních testů.

---

## E) Grid convergence / Richardson (řád přesnosti bez MMS)

Bez známého řešení: spočítej na 3 mřížkách (h, h/2, h/4), z Richardsonovy
extrapolace odhadni pozorovaný řád a **GCI** (Grid Convergence Index, Roache).
Sleduješ např. střed víru nebo profil rychlosti.

**Chytí:** že řešení vůbec konverguje a jak rychle. **Náročnost:** střední.

---

## F) Validace na benchmarku — lid-driven cavity

Klasická referenční data:
- **2D**: Ghia, Ghia & Shin (1982) — profily `u` po vertikální a `v` po
  horizontální ose středem dutiny pro Re = 100/400/1000.
- **3D**: Albensoeder & Kuhlmann (2005), Ku et al. — 3D cavity reference.

Spustíš **bez překážek**, vytáhneš centerline profily, proložíš referenčními body.

**Chytí:** fyzikální správnost (validation), ne jen numeriku. **Náročnost:** střední
(extrakce profilů + referenční tabulky). **Pozn.:** tvoje úloha má navíc překážky
a víko v 3D — pro čistou validaci je vypneš a porovnáš kanonický case.

---

## G) Poisson solver — jednotkové testy

- vyřeš `∇²p = f` se známým `p*` → zkontroluj chybu
- **MG vs SOR** dají stejné řešení (na konstantu)
- **grid-independence MG**: počet V-cyklů ke konvergenci ~nezávislý na N
  (to je celá pointa multigridu — otestovat, že to platí)

**Chytí:** regrese v Poisson solveru zvlášť, izolovaně od advekce. **Náročnost:** nízká–střední.

---

## H) Symetrie a konzervace

- **symetrie**: symetrický setup → řešení respektuje symetrii (v rámci zaokrouhlení)
- **konzervace hmoty**: integrál divergence ≈ 0; žádný tok skrz stěny/překážky
- **bounded θ** (až bude dycore): teplota nepřeteče mimo fyzikální rozsah

**Chytí:** porušení základních invariantů. **Náročnost:** nízká.

---

## I) Regrese / golden-file

Ulož referenční skaláry (max |u|, poloha víru, `max|div|`, checksum VTK) a hlídej
drift při změnách kódu.

**Chytí:** nechtěné změny chování. **Náročnost:** nízká, ale je třeba udržovat referenci.

---

## Tooling — bez těžkých závislostí

V duchu projektu (jen vlastní + std):
- **CTest** (součást CMake) na orchestraci — `add_test()`, `ctest`. Žádná externí lib.
- jednotkové asserty: malý hand-rolled `assert`-styl, nebo header-only **doctest**
  (1 soubor), pokud bys výjimku připustil.
- porovnání VTK: krátký Python skript (numpy volitelně) nebo C++ čtečka.
- CI volitelně později (GitHub Actions): build + `ctest`.

```cmake
# příklad zapojení do CMake
enable_testing()
add_test(NAME smoke_sor COMMAND cavity3d 16 100 50 50)
add_test(NAME divergence_mg COMMAND ${CMAKE_SOURCE_DIR}/tests/check_div.sh)
```

---

## Doporučený minimální start (priorita)

1. **B) divergence** + **A) smoke** — pár řádků, okamžitá záchranná síť proti pádům/regresi
2. **C) shoda solverů** — využije, co už máme; chytí chyby specifické pro variantu
3. **G) Poisson grid-independence** — ověří hlavní claim multigridu
4. **F) Ghia validace (2D, bez překážek)** — fyzikální důvěra
5. **D) MMS** — když chceš tvrdou verifikaci řádu přesnosti

> Bez příkras: A–C + G je za půl dne a dá velkou hodnotu. MMS a Ghia validace
> jsou „pravé" CFD V&V, ale dají víc práce (zdrojový člen / extrakce profilů +
> referenční data). Pro portfolio je kombinace **C + G + F** nejpřesvědčivější:
> ukazuje, že rozumíš verifikaci (shoda, řád) i validaci (benchmark).
