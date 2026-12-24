import unittest
from fractions import Fraction

from shiftedschurlab.core import (
    avoid_counts,
    count_avoid,
    find_avoid,
    greedy_reach,
    minimal_modulus,
    modular_assignments,
    modular_coloring,
    offdiag_constraints,
    parity_coloring,
    rado_number,
    solution_count_distribution,
    solutions,
    system_constraints,
    system_rado,
    verify_offdiag,
    verify_system,
)


class TestSolutions(unittest.TestCase):
    def test_plain_includes_repeated(self):
        self.assertIn((3, 3, 6), solutions(6, 0))
        self.assertIn((1, 1, 1), solutions(1, -1))

    def test_weak_and_distinct(self):
        self.assertNotIn((3, 3, 6), solutions(6, 0, "weak"))
        self.assertNotIn((1, 2, 3), solutions(3, 0, "distinct")[:0])
        self.assertIn((1, 2, 3), solutions(3, 0, "distinct"))
        self.assertNotIn((2, 2, 4), solutions(4, 0, "distinct"))

    def test_repeated_variable_constraint_collapses(self):
        # (3,3,6) must forbid {3,6} monochromatic, not slip through
        cons = offdiag_constraints(6, [0, 0])
        self.assertIn((frozenset((3, 6)), 0), cons)


class TestOrdinaryRado(unittest.TestCase):
    def test_two_colors_linear(self):
        for c in range(0, 5):
            R, col = rado_number([c, c])
            self.assertEqual(R, 4 * c + 5)
            self.assertTrue(verify_offdiag(R - 1, [c, c], col))

    def test_three_colors_linear(self):
        for c in range(0, 3):
            R, col = rado_number([c, c, c])
            self.assertEqual(R, 13 * c + 14)
            self.assertTrue(verify_offdiag(R - 1, [c, c, c], col))

    def test_one_color(self):
        for c in range(0, 4):
            self.assertEqual(rado_number([c])[0], c + 2)

    def test_negative_shifts(self):
        self.assertEqual(rado_number([-1, -1])[0], 1)
        for c in range(-8, 0):
            self.assertEqual(rado_number([c, c, c])[0], -c)
        self.assertEqual(rado_number([-8, -8])[0], 7)
        self.assertEqual(rado_number([-5, -5])[0], 5)

    def test_extremal_counts(self):
        # 2 colors: extremal coloring unique up to swapping colors
        for c in range(0, 4):
            R = 4 * c + 5
            self.assertEqual(
                count_avoid(R - 1, 2, offdiag_constraints(R - 1, [c, c])), 2)
        self.assertEqual(
            count_avoid(13, 3, offdiag_constraints(13, [0, 0, 0])), 18)
        self.assertEqual(
            count_avoid(26, 3, offdiag_constraints(26, [1, 1, 1])), 24)

    def test_avoid_counts_nonmonotone(self):
        self.assertEqual(avoid_counts([0, 0], 6), [2, 2, 4, 2, 0, 0])
        counts = avoid_counts([0, 0, 0], 14)
        self.assertEqual(counts[-2:], [18, 0])
        self.assertEqual(max(counts), 546)


class TestOffDiagonal(unittest.TestCase):
    def test_unequal_shifts_modular_avoid_large(self):
        for shifts in [(0, 0, 1), (0, 1, 2), (0, 2, 4), (-3, 5, 5)]:
            col = modular_coloring(400, list(shifts))
            self.assertIsNotNone(col)
            self.assertTrue(verify_offdiag(400, list(shifts), col))

    def test_equal_shifts_no_modular_assignment(self):
        for m in range(2, 12):
            self.assertEqual(modular_assignments([2, 2, 2], m), [])
        self.assertIsNone(modular_coloring(50, [2, 2, 2]))

    def test_minimal_modulus(self):
        self.assertEqual(minimal_modulus([0, 0, 1])[0], 2)
        self.assertEqual(minimal_modulus([0, 2, 4])[0], 3)
        self.assertEqual(len(modular_assignments([0, 2, 4], 3)), 2)
        self.assertEqual(minimal_modulus([0, 6, 12])[0], 4)
        self.assertEqual(minimal_modulus([0, 3, 6])[0], 2)

    def test_unequal_counts_grow_past_equal_threshold(self):
        # equal shifts (0,0,0) die at N=14; unequal still have many
        self.assertEqual(count_avoid(15, 3,
                                     offdiag_constraints(15, [0, 0, 0])), 0)
        self.assertEqual(count_avoid(15, 3,
                                     offdiag_constraints(15, [0, 0, 1])), 3756)
        self.assertEqual(count_avoid(15, 3,
                                     offdiag_constraints(15, [0, 2, 4])), 16264)


class TestSystems(unittest.TestCase):
    def test_sharez_sharex_match_4k_plus_5(self):
        for kind in ("sharez", "sharex"):
            for c in range(-1, 4):
                for k in range(c, 4):
                    if (c - k) % 2:
                        continue
                    R, col = system_rado(c, k, kind)
                    self.assertEqual(R, 4 * k + 5, (kind, c, k))
                    if col is not None:
                        self.assertTrue(verify_system(R - 1, c, k, kind, col))

    def test_opposite_parity_parity_coloring_avoids(self):
        for kind in ("sharez", "sharex", "sum"):
            for c, k in [(-1, 0), (0, 1), (1, 2), (-1, 2)]:
                self.assertTrue(
                    verify_system(200, c, k, kind, parity_coloring(200)))

    def test_shared_pair_definition_is_weaker(self):
        # "sum" (shared x, y) does NOT have threshold 4k+5: an explicit
        # periodic coloring avoids c=-1, k=1 far past 9.
        pattern = [0, 0, 1, 1] * 50
        self.assertTrue(verify_system(200, -1, 1, "sum", pattern))
        self.assertIsNotNone(
            find_avoid(40, 2, system_constraints(40, -1, 1, "sum")))


class TestVariantsAndCensus(unittest.TestCase):
    def test_weak_distinct_thresholds(self):
        self.assertEqual(rado_number([0, 0], mode="weak")[0], 9)
        self.assertEqual(rado_number([0, 0, 0], mode="weak")[0], 24)
        self.assertEqual(rado_number([-1, -1], mode="weak")[0], 4)
        self.assertEqual(rado_number([-1, -1], mode="distinct")[0], 10)
        self.assertEqual(rado_number([1, 1], mode="weak")[0], 12)

    def test_greedy_falls_short(self):
        self.assertEqual(greedy_reach(2, 0)[0], 3)    # max avoid is 4
        self.assertEqual(greedy_reach(3, 0)[0], 7)    # max avoid is 13
        self.assertEqual(greedy_reach(3, 2)[0], 27)   # max avoid is 39

    def test_solution_distribution(self):
        dist, mean, ntr = solution_count_distribution(5, 2, 0)
        self.assertEqual(min(dist), 1)          # Rado: no zero
        self.assertEqual(dist[1], 16)
        self.assertEqual(sum(dist.values()), 32)
        # distinct triples are monochromatic w.p. 1/4, repeated ones
        # (x, x, z) w.p. 1/2: 4 distinct + 2 repeated gives mean 2
        self.assertEqual(mean, Fraction(2))
        dist13, _, _ = solution_count_distribution(10, 2, 0)
        self.assertEqual(min(dist13), 4)


if __name__ == "__main__":
    unittest.main()
