"""Census tables for shiftedschur-lab.  Run: python3 -m benchmarks.bench"""

from fractions import Fraction

from shiftedschurlab.core import (
    avoid_counts,
    count_avoid,
    find_avoid,
    greedy_reach,
    minimal_modulus,
    modular_coloring,
    offdiag_constraints,
    parity_coloring,
    rado_number,
    solution_count_distribution,
    system_constraints,
    system_rado,
    verify_offdiag,
    verify_system,
)


def table1_ordinary_rado():
    print("== 1. Ordinary Rado numbers, equal shifts c >= 0 ==")
    for r in (1, 2, 3):
        row = []
        for c in range(0, 5):
            if r == 3 and c > 3:
                row.append("  -")
                continue
            R, _ = rado_number([c] * r)
            row.append(f"{R:3d}")
        print(f"  r={r}: c=0..4 -> {' '.join(row)}")
    print("  fit: r=1: c+2, r=2: 4c+5, r=3: 13c+14"
          "  (coefficients 1, 4, 13 = (3^r-1)/2)")


def table2_negative():
    print("== 2. Negative shifts ==")
    for r in (2, 3):
        vals = [rado_number([c] * r)[0] for c in range(-8, 0)]
        print(f"  r={r}: c=-8..-1 -> {vals}")


def table3_extremal():
    print("== 3. Extremal avoid-coloring counts at N = Rado-1 ==")
    for r, c in [(2, 0), (2, 1), (2, 2), (2, 3), (3, 0), (3, 1), (3, 2)]:
        R, col = rado_number([c] * r)
        n = count_avoid(R - 1, r, offdiag_constraints(R - 1, [c] * r))
        print(f"  r={r} c={c}: Rado={R} extremal={n} example={col}")


def table4_avoid_counts():
    print("== 4. Avoid-coloring counts by N (non-monotone) ==")
    print("  r=2 c=0:", avoid_counts([0, 0], 6))
    print("  r=2 c=1:", avoid_counts([1, 1], 10))
    print("  r=3 c=0:", avoid_counts([0, 0, 0], 14))


def table5_offdiag():
    print("== 5. Off-diagonal: unequal shifts keep avoiding ==")
    for shifts in [(0, 0, 0), (0, 0, 1), (0, 1, 2), (0, 2, 4), (1, 1, 2)]:
        counts = [count_avoid(N, 3, offdiag_constraints(N, list(shifts)))
                  for N in (10, 15)]
        m, found = minimal_modulus(list(shifts))
        col = modular_coloring(400, list(shifts))
        ok = verify_offdiag(400, list(shifts), col) if col else None
        print(f"  shifts={shifts}: avoid N=10 {counts[0]}, N=15 {counts[1]},"
              f" minimal modulus={m} assignments={len(found)},"
              f" periodic coloring avoids N=400: {ok}")


def table6_modulus():
    print("== 6. Minimal modulus for unequal shift tuples ==")
    for shifts in [(0, 0, 1), (0, 2, 4), (0, 3, 6), (0, 6, 12),
                   (2, 4, 6), (-3, 5, 5), (0, 9, 18)]:
        m, found = minimal_modulus(list(shifts))
        print(f"  shifts={shifts}: m={m} assignments={len(found)}"
              f" example={found[0] if found else None}")


def table7_systems():
    print("== 7. Two-equation systems (2 colors) ==")
    for kind in ("sharez", "sharex"):
        for c in range(-1, 4):
            row = []
            for k in range(c, 4):
                if (c - k) % 2:
                    ok = verify_system(200, c, k, kind, parity_coloring(200))
                    row.append(f"k={k}:inf(parity {ok})")
                else:
                    R, _ = system_rado(c, k, kind)
                    row.append(f"k={k}:{R}")
            print(f"  {kind} c={c}: {' '.join(row)}")
    pat = [0, 0, 1, 1] * 50
    print("  contrast 'sum' c=-1 k=1: periodic 0011 avoids N=200:",
          verify_system(200, -1, 1, "sum", pat),
          "| search avoids N=40:",
          find_avoid(40, 2, system_constraints(40, -1, 1, "sum")) is not None)


def table8_variants():
    print("== 8. Weak (x<y) and distinct variants ==")
    for mode in ("weak", "distinct"):
        for r in (2, 3):
            vals = []
            for c in (-1, 0, 1):
                R, _ = rado_number([c] * r, mode=mode)
                vals.append(R)
            print(f"  {mode} r={r}: c=-1,0,1 -> {vals}")


def table9_greedy():
    print("== 9. Greedy reach vs maximum avoidable N ==")
    for r, c in [(2, 0), (2, 1), (2, 2), (3, 0), (3, 1), (3, 2)]:
        reach, _ = greedy_reach(r, c)
        R, _ = rado_number([c] * r)
        print(f"  r={r} c={c}: greedy={reach} max={R - 1}"
              f" ratio={Fraction(reach, R - 1)}")


def table10_distribution():
    print("== 10. Monochromatic-solution census over all colorings ==")
    for N, r, c in [(5, 2, 0), (8, 2, 0), (10, 2, 0), (9, 2, 1)]:
        dist, mean, ntr = solution_count_distribution(N, r, c)
        print(f"  N={N} r={r} c={c}: triples={ntr} min={min(dist)}"
              f" argmin count={dist[min(dist)]} mean={mean}"
              f" avoid fraction={Fraction(dist.get(0, 0), r ** N)}")


if __name__ == "__main__":
    table1_ordinary_rado()
    table2_negative()
    table3_extremal()
    table4_avoid_counts()
    table5_offdiag()
    table6_modulus()
    table7_systems()
    table8_variants()
    table9_greedy()
    table10_distribution()
