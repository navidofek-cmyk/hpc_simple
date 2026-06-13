# Roadmap — kam dál

Stav teď: ✅ 3 solvery (SOR / multigrid / MPI) + benchmarky + Qt viewer/launcher.
Tenhle dokument drží možné další etapy. Každá je samostatný kus práce.

---

## A) Mesher: 2D polyhedral FVM + boundary layer  ⭐ doporučený start

Hand-rolled mesher proof-of-concept pro cell-centered FVM:

- **interiér**: Voronoi (duál Delaunay, Bowyer-Watson) → konvexní polyedrické cely
- **boundary layer**: prizmatické vrstvy u stěny (extruze stěnových hran dovnitř,
  growth ratio, počet vrstev)
- **face-based konektivita**: `owner` / `neighbour`, hraniční patche (= OpenFOAM `polyMesh`)
- **geometrie**: plochy, normály, těžiště stěn; objemy, centroidy buněk
- **kvalita**: kontrola non-orthogonality, skewness, pozitivních objemů
- ověření: Laplace / difuze na vygenerovaném meshi

**Proč to:** obsahuje všechny koncepty polyhedrálního FVM meshe + mezní vrstvy,
ale ve 2D je to čitelné a ověřitelné — neutopíš se v 3D geometrických edge-case.
Čistě std knihovna, ve stylu zbytku projektu.

**Náročnost:** střední–vysoká. **Riziko:** boundary recovery / ořez Voronoi na hranici.

---

## B) Mesher: STL → voxel maska (3D)

Načíst STL těleso → klasifikace buněk uvnitř/venku (ray-casting nebo winding
number) → `solid` maska pro stávající cavity solver.

**Proč to:** nejrychlejší hodnota — najednou strkáš do solveru **reálnou
geometrii** místo 3 krychliček. Napojí se přímo na současný cell-mask přístup.

**Náročnost:** nízká–střední. **Riziko:** robustnost klasifikace u děravých/
nekonzistentních STL (potřeba watertight, nebo winding number).

---

## C) Solver: spojit MPI + multigrid

Distribuovaný geometrický multigrid — MG uvnitř MPI dekompozice (obě osy
škálování dohromady). Jádro: koarsenování přes hranice ranků, paralelní hrubý
solver (nebo gather hrubé úrovně na rank 0), halo výměny na každé MG úrovni.

**Proč to:** „pravé" produkční HPC — rychlost MG × škálování MPI.

**Náročnost:** vysoká. **Riziko:** korektnost MG operátoru přes rozhraní ranků,
hrubé úrovně menší než počet ranků.

---

## D) GUI: vylepšení vieweru

- vektory / streamlines v 2D řezu
- lepší 3D (průhledné stěny, řez rovinou, barvení pole na řezu)
- auto-načtení posledního VTK v adresáři
- uložení/načtení nastavení (QSettings)
- export animace (sekvence PNG)

**Proč to:** leštění hotového nástroje, hned viditelný užitek.

**Náročnost:** nízká–střední. Pořád čistě QPainter (kvůli X11 / MobaXterm).

---

## E) Atmosférický dycore (model počasí, mezoškála)

Mezoškálový non-hydrostatický model nad doménou ~20×20×10 km. Ve verzi
**anelastic/Boussinesq** je to strukturálně **PIMPLE/PISO + rovnice pro
potenciální teplotu θ + vztlakový gravitační člen + sponge** — tj. rozšíření
stávajícího projekčního solveru (+ multigrid na tlak). Suchý 2D dycore (warm
bubble / mountain wave) = postavitelný PoC; plná předpověď s vlhkostí/radiací/
asimilací = celý obor.

→ podrobně viz **[ATMOSPHERIC_DYCORE.md](ATMOSPHERIC_DYCORE.md)**

---

## Logická posloupnost mesheru (kdyby ses do něj pustil)

```
STL → voxel maska (B)         ← nejmenší krok, reálná geometrie hned
   └─→ octree / cut-cell      ← hladké stěny místo "schodů"
        └─→ 2D polyhedral + BL (A)   ← všechny koncepty, čitelně
             └─→ 3D polyhedral, jednoduchá geometrie
                  └─→ 3D + boundary layer na CAD   ← research/produkční level, past
```

## Poznámka k rozsahu (bez příkras)

- 2D polyhedral + boundary layer (A) = reálně dodatelný kompletní PoC.
- 3D polyhedral s robustní mezní vrstvou na obecném CAD = roky engineeringu
  (snappyHexMesh, STAR-CCM+, Fluent meshing). Hand-rolled na produkční kvalitu
  nereálné — ale na jednoduché geometrii (kanál + těleso) proveditelné po etapách.
