# Atmosférický dycore — poznámky k možné etapě

Záznam diskuze: dal by se nad stávající projekční/FV mašinerií postavit
mezoškálový model počasí (doména např. 20×20×10 km)? Co by uměl, odkud ho vzít,
jak řešit horní okrajovku a jak se to mapuje na známé PISO/PIMPLE.

> Shrnutí: **dynamické jádro (dycore)** sdílí ~80 % s tím, co projekt už má.
> Ve verzi **anelastic/Boussinesq je to strukturálně PIMPLE/PISO + rovnice pro
> potenciální teplotu θ + vztlakový (gravitační) člen + sponge nahoře.** Plná
> předpověď počasí (vlhkost, radiace, asimilace dat) je celý obor, ne PoC.

---

## 1) Odkud „vzít" model — tři vrstvy

Model se **nestahuje, odvozuje se.**

### a) Rovnice (dycore)
Pro mezoškálu 20×20×10 km jdeš na **non-hydrostatické** rovnice (vertikální
zrychlení je podstatné, hydrostatickou rovnováhu nelze předpokládat). Dvě sady:

- **Stlačitelné Eulerovy** se split-explicit integrací (Klemp–Wilhelmson 1978,
  Wicker–Skamarock 2002) — to dělá WRF.
- **Anelastické / pseudo-incompressible** (Ogura–Phillips, Lipps–Hemler) —
  odfiltrují akustické vlny → eliptická tlaková rovnice, blízko stávajícímu
  projekčnímu solveru.

K tomu: transport **potenciální teploty θ**, kontinuita, stavová rovnice,
**vztlakový člen** (gravitace × hustotní/teplotní porucha).

Reference (učebnicové): Markowski & Richardson *Mesoscale Meteorology*, Holton
*Dynamic Meteorology*, Durran *Numerical Methods for Fluid Dynamics*.

### b) Počáteční podmínky (IC)
- **Idealizované** — analytický sounding (profil teploty, vlhkosti, větru).
  Kanonické case: warm-bubble (konvekce), Straka (density current),
  Weisman–Klemp sounding (supercela).
- **Reálná data** — reanalýzy: **ERA5** (ECMWF, zdarma přes Copernicus CDS),
  **GFS** (NOAA, zdarma), ICON. Vyřízneš okno 20×20 km a interpoluješ na mřížku.
  Tohle je „odkud bereš počasí".

### c) Okrajové podmínky
- **boční** — open/radiation, nebo nesting do hrubšího modelu / ERA5
- **spodní** — terén + povrchové toky
- **horní** — viz sekce 3 (rigid lid + sponge)

---

## 2) Co by to umělo — podle přidané fyziky

| Úroveň | Co zvládne |
|--------|-----------|
| **suchý dycore** (PoC) | konvekce/termika stoupá, gravitační vlny, proudění přes kopec, **mountain waves**, density currents. Žádné mraky. |
| + vlhkost + jednoduchá mikrofyzika | kupovitá oblačnost, **idealizovaná bouřka/supercela**, srážky |
| + radiace + PBL + půdní model | denní cyklus ohřevu, realističtější mezní vrstva |
| + asimilace dat | skutečná **předpověď** reálného počasí — to už je WRF/ICON, roky práce |

Realistický PoC: **suchý non-hydrostatický dycore** s idealizovaným soundingem —
stoupající termika a vlny nad „kopcem", ověřitelné proti Straka/bubble benchmarkům.

---

## 3) Horní okrajovka — stratosféra jako *sponge*, ne stěna

10 km strop = horní troposféra; tropopauza ve středních šířkách ~11–12 km, nad ní
**stratosféra** (teplotní inverze, silně stabilní stratifikace).

**Problém:** konvekce a terén generují **gravitační vlny** mířící nahoru. Na tvrdém
„rigid lid" stropu se **odrazí zpět dolů** → nefyzikální rezonance, model lže/exploduje.

**Řešení:** horní ~2–3 km = **sponge / Rayleigh damping vrstva** — člen tlumící
poruchy k referenčnímu stavu, takže vlny „odejdou" a neodrazí se (simuluje únik
energie do stratosféry). Stabilní stratifikace spodní stratosféry navíc vlny
přirozeně lapá. Umístit strop do spodní stratosféry + sponge je standard (WRF).

> Tedy: **horní OP = rigid lid (w=0) + sponge vrstva pod ním.** Stratosféru
> nemodeluješ celou — bereš ji jako tlumící horní hranici.

---

## 4) Mapování na PISO/PIMPLE a na stávající solver

### Větev A — anelastic / Boussinesq → JE to PIMPLE/PISO + θ + vztlak
Odfiltrováním akustiky vznikne **eliptická tlaková rovnice**, řešená jako PISO/PIMPLE:

1. **predictor** hybnosti (advekce + difuze + zdroje)
2. **tlaková Poissonova rovnice** (PISO korektor / projekce)
3. **korekce** rychlosti na nestlačitelnost

Stávající cavity solver = **Chorinova projekce = PISO s jedním korektorem.**
PISO dělá víc korektorů; PIMPLE přidá vnější SIMPLE smyčku + podrelaxaci pro větší Courant.

Přidat oproti cavity:
- **energetická rovnice** → transport potenciální teploty θ (advekce-difuze)
- **vztlak** ve vertikální hybnosti: `+ g·(θ'/θ₀)` (Boussinesq) nebo `+ g·ρ'/ρ₀`,
  vůči **stratifikovanému** referenčnímu stavu
- **sponge** vrstva nahoře

**OpenFOAM analogie:** skoro 1:1 **`buoyantBoussinesqPimpleFoam`** (PIMPLE, vztlak
`ρ_k·g`, energetická rovnice) — jen s θ místo T, stratifikovaným základním stavem
a sponge vrstvou. Tlakový krok = ten **multigrid**, co už v projektu je.

### Větev B — plně stlačitelné (WRF) → NENÍ PISO
Akustické vlny zůstávají; místo eliptického řešení **split-explicit**: velký
advekční krok, uvnitř sub-cyklus jen levných rychlých akustických/gravitačních
členů. Density-based, ne tlakově-korekční. Jiný kód.

### „Vysoký časový krok" — jádro volby
Limit je **rychlost zvuku ~340 m/s**:
- plně explicitní stlačitelný → akustický Courant → **mrňavý dt**
- PISO/PIMPLE/anelastický → akustika odfiltrovaná nebo implicitní → dt omezený jen
  **advekčním Courantem** → **řádově větší krok**

Proto PIMPLE umí `Co > 1` s vnějšími korektory. „Vysoký časový krok" = odměna za
zbavení se akustické vazby.

---

## 5) Bez příkras — rozsah

- **Suchý anelastic/Boussinesq dycore + sponge** = postavitelný PoC nad stávající
  projekční mašinerií. Přidáš θ transport, vztlak, referenční stratifikaci, sponge.
  Nejlepší start: **2D non-hydrostatický** (warm bubble / mountain wave) — všechny
  koncepty čitelně.
- **Plně stlačitelná WRF větev** = jiný (split-explicit) solver.
- **Reálná předpověď** (vlhkost, mikrofyzika, radiace, asimilace dat) = celý obor,
  ne hand-rolled PoC.
