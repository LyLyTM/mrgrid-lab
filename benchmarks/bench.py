"""Benchmark tables for mrgrid-lab (exact, seeded)."""

import itertools
import random
from collections import Counter

from mrgridlab.core import (
    additive_g,
    ap_free_max,
    cycle_count_formula,
    cycles,
    cyclomatic,
    dimension,
    erasure_recoverable,
    expected_random_general,
    failing_cycles,
    field_of_q,
    greedy_rank_one_y,
    is_mr,
    max_rank_one_n,
    random_general_success,
    random_rank_one_success,
    rank_one_g,
    search_general,
    search_rank_one,
)

QS = [4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32]


def existence_row(m, n, qs, general=False):
    row = []
    for q in qs:
        if q < max(m, n):
            row.append("-")
            continue
        F = field_of_q(q)
        sol = search_general(m, n, F) if general else search_rank_one(m, n, F)
        row.append("Y" if sol is not None else ".")
    return "".join(row)


def table1_cycles():
    print("== 1. Cycle constraints and dimension ==")
    for m, n in [(3, 3), (3, 4), (3, 6), (4, 4), (4, 5), (4, 6), (5, 5)]:
        by_k = Counter(len(c) // 2 for c in cycles(m, n))
        print(f"m={m} n={n} cycles={len(cycles(m, n))} "
              f"formula={cycle_count_formula(m, n)} by_k={dict(sorted(by_k.items()))} "
              f"dim={dimension(m, n)} q_lower_bound={max(m, n)}")


def table2_erasures():
    print("== 2. Erasure census 3x3 over GF(7), rank-one MR g ==")
    F = field_of_q(7)
    g = rank_one_g((0, 1, 2), (0, 1, 3), F)
    cells = [(i, j) for i in range(3) for j in range(3)]
    stats = Counter()
    for r in range(10):
        for E in itertools.combinations(cells, r):
            c = cyclomatic(3, 3, E)
            stats[(min(c, 2), erasure_recoverable(3, 3, E, [g], F))] += 1
            stats[("noglab", min(c, 2),
                   erasure_recoverable(3, 3, E, [], F))] += 1
    for c in (0, 1, 2):
        print(f"cyclomatic={c if c < 2 else '>=2'} patterns="
              f"{stats[(c, True)] + stats[(c, False)]} "
              f"recoverable_with_global={stats[(c, True)]} "
              f"recoverable_without={stats[('noglab', c, True)]}")
    bad = rank_one_g((0, 1, 2), (0, 1, 2), F)
    print(f"bad rank-one y=(0,1,2): failing cycles by k="
          f"{ {k: len(v) for k, v in failing_cycles(bad, F).items()} }")


def table3_rank_one_m3():
    print("== 3. Rank-one existence, m=3 (exhaustive) ==")
    print(f"q = {QS}")
    for n in range(3, 9):
        print(f"n={n} {existence_row(3, n, QS)}")


def table4_rank_one_m4():
    print("== 4. Rank-one existence, m=4 (exhaustive) ==")
    qs = QS + [37]
    print(f"q = {qs}")
    print(f"n=4 {existence_row(4, 4, qs)}")
    qs5 = [5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 37]
    print(f"n=5 q={qs5} {existence_row(4, 5, qs5)}")


def table5_general():
    print("== 5. General g existence (exhaustive, selected) ==")
    qs = [5, 7, 8, 9, 11, 13, 16, 17, 19]
    print(f"q = {qs}")
    for n in range(3, 6):
        print(f"m=3 n={n} {existence_row(3, n, qs, general=True)}")
    qs6 = [11, 13, 16, 17]
    print(f"m=3 n=6 q={qs6} {existence_row(3, 6, qs6, general=True)}")
    print(f"m=4 n=4 {existence_row(4, 4, qs, general=True)}")
    for m, n, q in [(3, 7, 23), (3, 7, 32)]:
        sol = search_general(m, n, field_of_q(q))
        ro = search_rank_one(m, n, field_of_q(q))
        print(f"m={m} n={n} q={q} general={'Y' if sol else '.'} "
              f"rank_one={'Y' if ro else '.'}")


def table6_max_n():
    print("== 6. Largest n for rank-one MR, by field (exhaustive) ==")
    for m, qs in [(3, [8, 9, 11, 13, 16, 17, 19, 23, 25, 27]),
                  (4, [16, 17, 19, 23, 25, 27])]:
        for q in qs:
            F = field_of_q(q)
            n_max, x, y = max_rank_one_n(m, F)
            print(f"m={m} q={q} char={F.p} n_max={n_max} x={x} y={y}")


def table7_ap_free():
    print("== 7. m=3, x=(0,1,2): AP-free y-sets vs best x ==")
    for p in [7, 11, 13, 17, 19, 23, 29]:
        n_ap, _, y_ap = ap_free_max(p)
        n_best, x_best, y_best = max_rank_one_n(3, field_of_q(p))
        print(f"p={p} ap_free_n={n_ap} y={y_ap} best_n={n_best} "
              f"x={x_best} y={y_best}")


def table8_families():
    print("== 8. Failing cycles by family (m=4, n=6) ==")
    for q in (13, 17, 23, 31):
        F = field_of_q(q)
        fams = {
            "additive": additive_g((0, 1, 2, 3), (0, 1, 2, 3, 4, 5), F),
            "consecutive": rank_one_g((0, 1, 2, 3), (0, 1, 2, 3, 4, 5), F),
            "squares_y": rank_one_g(
                (0, 1, 2, 3),
                tuple(F.mul(v, v) for v in (0, 1, 2, 3, 4, 5)), F),
        }
        for name, g in fams.items():
            bad = failing_cycles(g, F)
            print(f"q={q} {name}: failing="
                  f"{ {k: len(v) for k, v in sorted(bad.items())} } "
                  f"total_cycles={len(cycles(4, 6))}")


def table9_random():
    print("== 9. Random success rates (seeded) ==")
    for m, n, q, trials in [(3, 3, 13, 2000), (3, 4, 17, 2000),
                            (4, 4, 31, 2000), (4, 4, 61, 2000)]:
        F = field_of_q(q)
        hits = random_general_success(m, n, F, trials, seed=42)
        print(f"general m={m} n={n} q={q}: {hits}/{trials} "
              f"heuristic_exp={expected_random_general(m, n, q):.4f}")
    for m, n, q, trials in [(3, 5, 31, 2000), (4, 4, 61, 2000),
                            (4, 5, 61, 2000), (4, 6, 127, 1000)]:
        F = field_of_q(q)
        hits = random_rank_one_success(m, n, F, trials, seed=43)
        print(f"rank_one m={m} n={n} q={q}: {hits}/{trials}")


def table10_greedy_and_two_globals():
    print("== 10. Greedy vs optimum; second global parity ==")
    for m, q in [(3, 19), (4, 25), (4, 16)]:
        F = field_of_q(q)
        n_max, x, y = max_rank_one_n(m, F)
        greedy = greedy_rank_one_y(x, F)
        print(f"m={m} q={q} optimum_n={n_max} greedy_n={len(greedy)} "
              f"x={x} greedy_y={greedy}")
    # Two global parities: patterns of cyclomatic number 2 become
    # recoverable exactly when the two cycle functionals are
    # independent on the row/column kernel; cyclomatic >= 3 never.
    F = field_of_q(16)
    g1 = search_general(4, 4, F)
    rng = random.Random(7)
    g2 = [[rng.randrange(F.q) for _ in range(4)] for _ in range(4)]
    cells = [(i, j) for i in range(4) for j in range(4)]
    stats = Counter()
    for _ in range(3000):
        E = tuple(sorted(rng.sample(cells, 9)))
        c = cyclomatic(4, 4, E)
        stats[(c, 1, erasure_recoverable(4, 4, E, [g1], F))] += 1
        stats[(c, 2, erasure_recoverable(4, 4, E, [g1, g2], F))] += 1
    for c in sorted({k[0] for k in stats}):
        print(f"sample |E|=9 cyclomatic={c}: "
              f"one_global={stats[(c, 1, True)]}/"
              f"{stats[(c, 1, True)] + stats[(c, 1, False)]} "
              f"two_globals={stats[(c, 2, True)]}/"
              f"{stats[(c, 2, True)] + stats[(c, 2, False)]}")


if __name__ == "__main__":
    table1_cycles()
    table2_erasures()
    table3_rank_one_m3()
    table4_rank_one_m4()
    table5_general()
    table6_max_n()
    table7_ap_free()
    table8_families()
    table9_random()
    table10_greedy_and_two_globals()
