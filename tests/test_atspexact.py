import random
import unittest
from fractions import Fraction

from atspexact.core import (
    assignment, arc_fixing, branch_and_bound, brute_force, enumeration,
    exact_universe, heuristic_tour, held_karp, is_tour, planted_tour,
    planted_two_cycles, relabel, subtours, tour_cost, uniform_discrete,
    uniform_float,
)


class TestSolvers(unittest.TestCase):
    def instances(self):
        rng = random.Random(42)
        out = []
        for n in (4, 5, 6, 7):
            out.append(uniform_float(n, rng))
            out.append(uniform_discrete(n, 5, rng))
        out.append(planted_two_cycles(6, rng))
        out.append(planted_tour(7, rng))
        return out

    def test_all_solvers_agree_with_brute_force(self):
        for cost in self.instances():
            opt, _ = brute_force(cost)
            self.assertAlmostEqual(held_karp(cost)[0], opt, places=9)
            for strategy in ("subtour", "arc"):
                res = branch_and_bound(cost, strategy=strategy)
                self.assertFalse(res["capped"])
                self.assertAlmostEqual(res["cost"], opt, places=9)
                self.assertAlmostEqual(tour_cost(cost, res["tour"]), opt,
                                       places=9)
            enum = enumeration(cost)
            self.assertAlmostEqual(enum["cost"], opt, places=9)

    def test_assignment_is_lower_bound(self):
        for cost in self.instances():
            opt, _ = brute_force(cost)
            bound, succ = assignment(cost)
            self.assertLessEqual(bound, opt + 1e-9)
            self.assertEqual(sorted(succ), list(range(len(cost))))

    def test_assignment_forced_and_forbidden(self):
        rng = random.Random(1)
        cost = uniform_float(6, rng)
        bound, succ = assignment(cost)
        forced = ((0, succ[0]),)
        b2, s2 = assignment(cost, forced=forced)
        self.assertEqual(s2[0], succ[0])
        self.assertAlmostEqual(b2, bound, places=9)
        b3, s3 = assignment(cost, forbidden=frozenset({(0, succ[0])}))
        self.assertNotEqual(s3[0], succ[0])
        self.assertGreaterEqual(b3, bound - 1e-9)
        # ép hai cung cùng cột: không khả thi
        self.assertIsNone(assignment(cost, forced=((0, 1), (2, 1))))

    def test_subtours_partition(self):
        succ = (1, 0, 3, 4, 2)
        subs = subtours(succ)
        self.assertEqual(sorted(len(s) for s in subs), [2, 3])
        self.assertFalse(is_tour(succ))
        self.assertTrue(is_tour((1, 2, 0)))

    def test_planted_two_cycles_assignment_not_tour(self):
        rng = random.Random(7)
        cost = planted_two_cycles(8, rng)
        bound, succ = assignment(cost)
        self.assertFalse(is_tour(succ))
        self.assertEqual(sorted(len(s) for s in subtours(succ)), [2, 2, 2, 2])
        opt, _ = brute_force(cost)
        self.assertGreater(opt, bound + 1.0)

    def test_planted_tour_assignment_is_tour(self):
        rng = random.Random(7)
        cost = planted_tour(8, rng)
        bound, succ = assignment(cost)
        self.assertTrue(is_tour(succ))
        self.assertAlmostEqual(bound, brute_force(cost)[0], places=9)

    def test_heuristic_is_upper_bound(self):
        for cost in self.instances():
            opt, _ = brute_force(cost)
            ub, tour = heuristic_tour(cost)
            self.assertGreaterEqual(ub, opt - 1e-9)
            self.assertEqual(sorted(tour), list(range(len(cost))))

    def test_arc_fixing_preserves_optimum(self):
        rng = random.Random(3)
        for n in (6, 7, 8):
            cost = uniform_float(n, rng)
            opt, _ = brute_force(cost)
            fix = arc_fixing(cost)
            res = branch_and_bound(cost, init_forbidden=fix["forbidden"],
                                   init_forced=fix["forced"])
            self.assertAlmostEqual(res["cost"], opt, places=9)
            # cung bị cấm không nằm trong tour tối ưu nào chạm ub:
            # kiểm tra trực tiếp tour tối ưu của B&B không dùng cung cấm
            tour = res["tour"]
            arcs = {(tour[k], tour[(k + 1) % n]) for k in range(n)}
            self.assertFalse(arcs & set(fix["forbidden"]))
            self.assertTrue(set(fix["forced"]) <= arcs)

    def test_selective_arc_fixing_preserves_optimum(self):
        rng = random.Random(9)
        for n in (7, 8, 9):
            cost = uniform_float(n, rng)
            opt, _ = brute_force(cost)
            fix = arc_fixing(cost, mode="subtour")
            res = branch_and_bound(cost, init_forbidden=fix["forbidden"],
                                   init_forced=fix["forced"])
            self.assertAlmostEqual(res["cost"], opt, places=9)

    def test_relabel_preserves_optimum_and_bound(self):
        rng = random.Random(5)
        cost = uniform_float(7, rng)
        perm = list(range(7))
        rng.shuffle(perm)
        cost2 = relabel(cost, perm)
        self.assertAlmostEqual(brute_force(cost)[0], brute_force(cost2)[0],
                               places=9)
        self.assertAlmostEqual(assignment(cost)[0], assignment(cost2)[0],
                               places=9)

    def test_exact_universe_n3(self):
        stats = exact_universe(3, 2)
        self.assertEqual(stats["count"], 64)
        self.assertIsInstance(stats["mean_nodes"], Fraction)
        self.assertEqual(sum(stats["dist"].values()), 64)
        # n=3: assignment hoặc là tour hoặc là... mọi hoán vị không
        # điểm cố định của 3 phần tử đều là 3-cycle
        self.assertEqual(stats["p_assign_tour"], Fraction(1))
        self.assertEqual(stats["mean_nodes"], Fraction(1))

    def test_exact_universe_n4_k2_strategies(self):
        a = exact_universe(4, 2, strategy="subtour")
        b = exact_universe(4, 2, strategy="arc")
        self.assertEqual(a["count"], 4096)
        self.assertLess(a["p_assign_tour"], 1)
        self.assertGreater(a["mean_nodes"], 1)
        self.assertGreaterEqual(a["max_nodes"], b["max_nodes"] - 100)

    def test_discrete_ties_many_optimal_assignments(self):
        # chi phí toàn 0: mọi assignment đều tối ưu, B&B vẫn phải
        # chứng minh tối ưu; tour chi phí 0
        n = 5
        cost = tuple(tuple(None if i == j else 0 for j in range(n))
                     for i in range(n))
        res = branch_and_bound(cost)
        self.assertEqual(res["cost"], 0)


if __name__ == "__main__":
    unittest.main()
