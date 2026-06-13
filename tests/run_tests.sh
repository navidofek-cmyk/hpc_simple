#!/usr/bin/env bash
# Sada testů pro cavity3d (V&V základ): build → smoke → divergence → shoda solverů.
# Spuštění:  bash tests/run_tests.sh
# Návrat: 0 když vše PASS, jinak 1.
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
WORK="$ROOT/tests/work"
PASS=0; FAIL=0
ok()  { echo "  PASS: $1"; PASS=$((PASS+1)); }
bad() { echo "  FAIL: $1"; FAIL=$((FAIL+1)); }

DIVTOL=5e-3            # projekce musí držet divergenci hluboko pod tímto
VELTOL=1e-5           # shoda rychlostního pole serial vs MPI

# poslední max|div| z logu (přes python, ať je parsování robustní)
lastdiv() {
  python3 - "$1" <<'PY'
import re, sys
v = ""
for line in open(sys.argv[1]):
    m = re.search(r'max\|div\| = ([0-9.eE+-]+)', line)
    if m: v = m.group(1)
print(v)
PY
}
below() { python3 -c "import sys; sys.exit(0 if float('$1')<=float('$2') else 1)"; }

echo "== build =="
g++ -std=c++20 -O3 -march=native -fopenmp "$ROOT/src/cavity3d.cpp"    -o "$ROOT/cavity3d"    || exit 1
g++ -std=c++20 -O3 -march=native -fopenmp "$ROOT/src/cavity3d_mg.cpp" -o "$ROOT/cavity3d_mg" || exit 1
mpic++ -std=c++20 -O3 -march=native -fopenmp "$ROOT/src/cavity3d_mpi.cpp" -o "$ROOT/cavity3d_mpi" || exit 1
echo "  ok"

rm -rf "$WORK"; mkdir -p "$WORK"; cd "$WORK" || exit 1

echo "== 1) smoke + divergence (N=24, 80 kroků) =="
OMP_NUM_THREADS=4 "$ROOT/cavity3d"    24 100 80 80   > sor.log 2>&1
OMP_NUM_THREADS=4 "$ROOT/cavity3d_mg" 24 100 80 80 4 > mg.log  2>&1
OMP_NUM_THREADS=2 mpirun --oversubscribe -np 2 "$ROOT/cavity3d_mpi" 24 100 80 80 > mpi.log 2>&1

declare -A PREF=( [sor]=cavity [mg]=cavity_mg [mpi]=cavity_mpi )
for s in sor mg mpi; do
  f="${PREF[$s]}_80.vtk"
  [ -f "$f" ] && ok "$s: VTK '$f' vytvořen" || bad "$s: chybí '$f'"
  d=$(lastdiv "$s.log")
  if [ -n "$d" ] && below "$d" "$DIVTOL"; then ok "$s: max|div|=$d < $DIVTOL"
  else bad "$s: max|div|='$d' (nad tolerancí nebo chybí)"; fi
done

echo "== 2) shoda solverů: serial SOR vs MPI np=2 (stejný algoritmus) =="
if python3 "$ROOT/tests/compare_vtk.py" cavity_80.vtk cavity_mpi_80.vtk "$VELTOL"; then
  ok "rychlostní pole serial == MPI(np=2) do $VELTOL"
else
  bad "serial SOR vs MPI(np=2) se rozchází"
fi

echo
echo "== výsledek: $PASS PASS / $FAIL FAIL =="
cd "$ROOT"; rm -rf "$WORK"
[ "$FAIL" -eq 0 ]
