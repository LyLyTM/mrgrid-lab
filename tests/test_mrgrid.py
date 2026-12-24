import itertools
import random
import unittest

from mrgridlab.core import (
    Field,
    additive_g,
    ap_free_max,
    cycle_count_formula,
    cycles,
    cyclomatic,
    dimension,
    erasure_recoverable,
    failing_cycles,
    field_of_q,
    greedy_rank_one_y,
    is_mr,
    max_rank_one_n,
    rank_one_g,
    search_general,
    search_general_m3,
    search_rank_one,
)


class TestField(unittest.TestCase):
    def test_prime_power_fields(self):
        for q in (4, 8, 9, 16, 25, 27, 32):
            F = field_of_q(q)
            self.assertEqual(F.q, q)
            for a in range(q):
                self.assertEqual(F.add(a, 0), a)
                self.assertEqual(F.add(a, F.neg(a)), 0)
                if a:
                    self.assertEqual(F.mul(a, F.inv(a)), 1)
            rng = random.Random(q)
            for _ in range(200):
                a, b, c = (rng.randrange(q) for _ in range(3))
                self.assertEqual(F.mul(a, F.add(b, c)),
                                 F.add(F.mul(a, b), F.mul(a, c)))

    def test_characteristic(self):
        for q, p in ((8, 2), (9, 3), (25, 5), (27, 3), (32, 2)):
            F = field_of_q(q)
            total = 0
            for _ in range(p):
                total = F.add(total, 1)
            self.assertEqual(total, 0)
            self.assertEqual(F.p, p)

    def test_non_prime_power_rejected(self):
        with self.assertRaises(ValueError):
            field_of_q(6)


class TestCycles(unittest.TestCase):
    def test_cycle_counts(self):
        for m in range(2, 7):
            for n in range(2, 7):
                self.assertEqual(len(cycles(m, n)), cycle_count_formula(m, n))

    def test_additive_g_fails_every_rectangle(self):
        F = field_of_q(11)
        g = additive_g((0, 1, 2, 3), (0, 1, 2, 3, 4), F)
        bad = failing_cycles(g, F)
        self.assertEqual(len(bad[2]), 6 * 10)  # C(4,2)*C(5,2) rectangles
        self.assertFalse(is_mr(g, F))

    def test_rank_one_rectangles_ok_but_longer_cycles_may_fail(self):
        F = field_of_q(7)
        g = rank_one_g((0, 1, 2), (0, 1, 2), F)
        bad = failing_cycles(g, F)
        self.assertNotIn(2, bad)
        self.assertIn(3, bad)  # y = 0,1,2 is a 3-term progression

    def test_affine_invariance(self):
        F = field_of_q(13)
        x, y = (0, 1, 4), (0, 1, 2, 6, 9)
        base = failing_cycles(rank_one_g(x, y, F), F)
        x2 = tuple(F.add(F.mul(3, v), 5) for v in x)
        y2 = tuple(F.add(F.mul(7, v), 2) for v in y)
        moved = failing_cycles(rank_one_g(x2, y2, F), F)
        self.assertEqual({k: len(v) for k, v in base.items()},
                         {k: len(v) for k, v in moved.items()})


class TestErasureOracle(unittest.TestCase):
    def test_cyclomatic_characterisation_m3n3(self):
        F = field_of_q(7)
        g = rank_one_g((0, 1, 2), (0, 1, 3), F)
        self.assertTrue(is_mr(g, F))
        cells = [(i, j) for i in range(3) for j in range(3)]
        for r in range(10):
            for E in itertools.combinations(cells, r):
                rec = erasure_recoverable(3, 3, E, [g], F)
                self.assertEqual(rec, cyclomatic(3, 3, E) <= 1, E)

    def test_no_global_parity_rectangle_unrecoverable(self):
        F = field_of_q(7)
        rect = [(0, 0), (0, 1), (1, 0), (1, 1)]
        self.assertEqual(cyclomatic(3, 3, rect), 1)
        self.assertFalse(erasure_recoverable(3, 3, rect, [], F))
        g = rank_one_g((0, 1, 2), (0, 1, 3), F)
        self.assertTrue(erasure_recoverable(3, 3, rect, [g], F))

    def test_two_rectangles_never_recoverable(self):
        g = search_general(4, 4, field_of_q(16))
        E = [(0, 0), (0, 1), (1, 0), (1, 1),
             (2, 2), (2, 3), (3, 2), (3, 3)]
        self.assertEqual(cyclomatic(4, 4, E), 2)
        self.assertFalse(erasure_recoverable(4, 4, E, [g], field_of_q(16)))

    def test_dimension(self):
        self.assertEqual(dimension(3, 3), 3)
        self.assertEqual(dimension(4, 5), 11)


class TestSearch(unittest.TestCase):
    def test_rank_one_known_values(self):
        self.assertIsNone(search_rank_one(3, 3, field_of_q(5)))
        self.assertIsNotNone(search_rank_one(3, 3, field_of_q(7)))
        self.assertIsNone(search_rank_one(3, 4, field_of_q(8)))
        sol = search_rank_one(3, 4, field_of_q(9))
        self.assertIsNotNone(sol)
        x, y = sol
        self.assertTrue(is_mr(rank_one_g(x, y, field_of_q(9)), field_of_q(9)))

    def test_rank_one_char2_beats_prime_m4n4(self):
        sol = search_rank_one(4, 4, field_of_q(16))
        self.assertIsNotNone(sol)
        x, y = sol
        self.assertTrue(is_mr(rank_one_g(x, y, field_of_q(16)),
                              field_of_q(16)))
        self.assertIsNone(search_rank_one(4, 4, field_of_q(13)))

    def test_general_search_witness_and_none(self):
        F = field_of_q(13)
        self.assertIsNone(search_general(3, 5, field_of_q(11)))
        g = search_general(3, 5, F)
        self.assertIsNotNone(g)
        self.assertTrue(is_mr(g, F))

    def test_general_at_least_rank_one(self):
        # Wherever rank-one exists, general search must find something.
        for m, n, q in ((3, 4, 9), (3, 5, 13), (4, 4, 16)):
            self.assertIsNotNone(search_general(m, n, field_of_q(q)))

    def test_general_m3_point_oracle_agrees(self):
        for n in (3, 4, 5):
            for q in (5, 7, 8, 9, 11, 13):
                if q < n:
                    continue
                F = field_of_q(q)
                point = search_general_m3(n, F)
                general = search_general(3, n, F)
                self.assertEqual(point is None, general is None, (n, q))
                if point is not None:
                    self.assertTrue(is_mr(point, F))

    def test_q_below_max_impossible(self):
        self.assertIsNone(search_rank_one(4, 6, field_of_q(5)))
        self.assertIsNone(search_general(4, 6, field_of_q(5)))


class TestMaxAndGreedy(unittest.TestCase):
    def test_ap_free_equivalence(self):
        # m=3, x=(0,1,2): valid y-sets are exactly AP-free sets.
        p = 11
        n_max, x, y = ap_free_max(p)
        self.assertEqual(x, (0, 1, 2))
        for a, b, c in itertools.permutations(y, 3):
            self.assertNotEqual((a + c) % p, (2 * b) % p)
        # Brute-force check of maximality over subsets containing 0,1.
        best = 0
        rest = list(range(2, p))
        for r in range(len(rest) + 1):
            for extra in itertools.combinations(rest, r):
                S = (0, 1) + extra
                if all((a + c) % p != (2 * b) % p
                       for a, b, c in itertools.permutations(S, 3)):
                    best = max(best, len(S))
        self.assertEqual(n_max, best)

    def test_max_rank_one_n_consistency(self):
        F = field_of_q(13)
        n_max, x, y = max_rank_one_n(3, F)
        self.assertEqual(len(y), n_max)
        self.assertTrue(is_mr(rank_one_g(x, y, F), F))
        self.assertIsNotNone(search_rank_one(3, n_max, F))
        self.assertIsNone(search_rank_one(3, n_max + 1, F))

    def test_greedy_not_better_than_optimum(self):
        F = field_of_q(19)
        n_max, x, _ = max_rank_one_n(3, F)
        greedy = greedy_rank_one_y(x, F)
        self.assertLessEqual(len(greedy), n_max)
        self.assertTrue(is_mr(rank_one_g(x, greedy, F), F))


if __name__ == "__main__":
    unittest.main()
