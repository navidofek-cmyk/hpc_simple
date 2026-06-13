#!/usr/bin/env python3
# Porovná rychlostní pole (VECTORS velocity) dvou VTK souborů.
# Použití:  compare_vtk.py a.vtk b.vtk [tol]
# Návrat: 0 když max |rozdíl složek| <= tol, jinak 1.
import sys


def velocity(path):
    lines = open(path).read().splitlines()
    i = lines.index("VECTORS velocity double") + 1
    out = []
    for line in lines[i:]:
        parts = line.split()
        if len(parts) != 3:
            break
        out.append((float(parts[0]), float(parts[1]), float(parts[2])))
    return out


def main():
    if len(sys.argv) < 3:
        print("usage: compare_vtk.py a.vtk b.vtk [tol]")
        return 2
    tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-5
    a, b = velocity(sys.argv[1]), velocity(sys.argv[2])
    if len(a) != len(b):
        print(f"FAIL: rozdílný počet buněk ({len(a)} vs {len(b)})")
        return 1
    md = mv = 0.0
    for (ax, ay, az), (bx, by, bz) in zip(a, b):
        md = max(md, abs(ax - bx), abs(ay - by), abs(az - bz))
        mv = max(mv, abs(ax), abs(ay), abs(az))
    print(f"  buněk={len(a)}  max|U|={mv:.4e}  max_diff={md:.3e}  tol={tol:.1e}")
    return 0 if md <= tol else 1


if __name__ == "__main__":
    sys.exit(main())
