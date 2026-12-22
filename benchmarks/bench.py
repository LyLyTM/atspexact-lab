"""8 bảng benchmark cho atspexact-lab. Chạy: python3 -m benchmarks.bench"""
import random
import time

from atspexact.core import (
    arc_fixing, assignment, branch_and_bound, enumeration, exact_universe,
    heuristic_tour, held_karp, is_tour, mc_stats, planted_two_cycles,
    uniform_discrete, uniform_float,
)


def table1_exact():
    print("== 1. Kỳ vọng CHÍNH XÁC trên mọi ma trận chi phí rời rạc ==")
    print(f"{'n':>2} {'K':>2} {'chiến lược':>9} {'ma trận':>8} "
          f"{'E[nút]':>9} {'max':>4} {'P(assign=tour)':>14} {'E[gap]':>8}")
    for n, k in ((3, 3), (4, 2)):
        for st in ("subtour", "arc"):
            s = exact_universe(n, k, st)
            print(f"{n:>2} {k:>2} {st:>9} {s['count']:>8} "
                  f"{float(s['mean_nodes']):>9.4f} {s['max_nodes']:>4} "
                  f"{float(s['p_assign_tour']):>14.4f} "
                  f"{float(s['mean_gap']):>8.4f}")


def table2_uniform(rng):
    print("\n== 2. Chi phí đều [0,1]: B&B loại subtour theo n (50 mẫu) ==")
    print(f"{'n':>2} {'E[nút]':>8} {'trung vị':>8} {'p95':>5} {'max':>5} "
          f"{'P(assign=tour)':>14} {'gap TB %':>9}")
    for n in (6, 8, 9, 10, 12):
        nodes, gaps, pt = [], [], 0
        for _ in range(50):
            c = uniform_float(n, rng)
            r = branch_and_bound(c)
            nodes.append(r["nodes"])
            b, succ = assignment(c)
            pt += is_tour(succ)
            gaps.append(100 * (r["cost"] - b) / r["cost"])
        st = mc_stats(nodes)
        print(f"{n:>2} {st['mean']:>8.2f} {st['median']:>8} "
              f"{st['p95']:>5} {st['max']:>5} {pt / 50:>14.2f} "
              f"{sum(gaps) / len(gaps):>9.2f}")


def table3_discrete(rng):
    print("\n== 3. Chi phí rời rạc {0..K-1} n=9: hoà (ties) giúp cắt tỉa "
          "(60 mẫu) ==")
    for k in (2, 4, 16, 256):
        nodes, pt = [], 0
        for _ in range(60):
            c = uniform_discrete(9, k, rng)
            nodes.append(branch_and_bound(c)["nodes"])
            pt += is_tour(assignment(c)[1])
        print(f"K={k:>3}: E[nút]={sum(nodes) / 60:6.2f} max={max(nodes):>3} "
              f"P(assign=tour)={pt / 60:.3f}")


def table4_hard(rng):
    print("\n== 4. Họ hiếm khó: 2-cycle trồng (assignment = hợp 2-cycle) ==")
    for n, m in ((6, 30), (8, 30), (10, 20), (12, 10)):
        nodes, gaps = [], []
        for _ in range(m):
            c = planted_two_cycles(n, rng)
            r = branch_and_bound(c)
            nodes.append(r["nodes"])
            gaps.append(r["cost"] - assignment(c)[0])
        st = mc_stats(nodes)
        print(f"n={n:>2}: E[nút]={st['mean']:8.1f} trung vị={st['median']:>4} "
              f"max={st['max']:>4} gap TB={sum(gaps) / m:.3f}")


def table5_mixture(rng):
    print("\n== 5. Hỗn hợp hiếm khó n=12: xác suất cao nhanh != kỳ vọng "
          "nhanh ==")
    easy = [branch_and_bound(uniform_float(12, rng))["nodes"]
            for _ in range(30)]
    hard = [branch_and_bound(planted_two_cycles(12, rng))["nodes"]
            for _ in range(10)]
    e_easy, e_hard = sum(easy) / len(easy), sum(hard) / len(hard)
    print(f"E[nút|đều]={e_easy:.1f}  E[nút|2-cycle]={e_hard:.1f}")
    for eps in (0.0, 0.001, 0.01, 0.05, 0.1):
        exp = (1 - eps) * e_easy + eps * e_hard
        share = eps * e_hard / exp if exp else 0.0
        print(f"eps={eps:<6}: E[nút]={exp:8.2f}  phần do họ khó="
              f"{100 * share:5.1f}%")


def table6_strategies(rng):
    print("\n== 6. So chiến lược: nút/trạng thái trung bình ==")
    for label, gen, m in (("đều n=9", lambda: uniform_float(9, rng), 40),
                          ("2-cycle n=10",
                           lambda: planted_two_cycles(10, rng), 15)):
        agg = {"subtour": [], "arc": [], "enum": [], "hk": []}
        for _ in range(m):
            c = gen()
            agg["subtour"].append(branch_and_bound(c, "subtour")["nodes"])
            agg["arc"].append(branch_and_bound(c, "arc")["nodes"])
            agg["enum"].append(enumeration(c)["nodes"])
            agg["hk"].append(held_karp(c)[2])
        print(label + ": " + "  ".join(
            f"{k}={sum(v) / len(v):.1f}" for k, v in agg.items()))


def table7_fixing(rng):
    print("\n== 7. Cố định cung: kiểm định mọi cung vs chọn lọc subtour "
          "(30 mẫu) ==")
    for n in (9, 10):
        instances = [uniform_float(n, rng) for _ in range(30)]
        for mode in ("all", "subtour"):
            tests, before, after = [], [], []
            for c in instances:
                before.append(branch_and_bound(c)["nodes"])
                f = arc_fixing(c, mode=mode)
                tests.append(f["tests"])
                after.append(branch_and_bound(
                    c, init_forbidden=f["forbidden"],
                    init_forced=f["forced"])["nodes"])
            print(f"n={n} mode={mode:>7}: kiểm định TB="
                  f"{sum(tests) / 30:7.1f}  nút {sum(before) / 30:.2f} -> "
                  f"{sum(after) / 30:.2f}  (tổng việc kiểm định+nút="
                  f"{sum(tests) / 30 + sum(after) / 30:.1f})")


def table8_tail(rng):
    print("\n== 8. Đuôi phân phối n=10 đều (400 mẫu) + heuristic ==")
    nodes, hopt = [], 0
    for _ in range(400):
        c = uniform_float(10, rng)
        r = branch_and_bound(c)
        nodes.append(r["nodes"])
        hopt += abs(heuristic_tour(c)[0] - r["cost"]) < 1e-9
    st = mc_stats(nodes)
    print(f"E[nút]={st['mean']:.2f} trung vị={st['median']} "
          f"p95={st['p95']} max={st['max']} "
          f"P(nút=1)={sum(x == 1 for x in nodes) / 400:.3f} "
          f"P(nút>20)={sum(x > 20 for x in nodes) / 400:.3f} "
          f"top1% chiếm {100 * st['top1_share']:.1f}% tổng nút")
    print(f"heuristic greedy+relocate/swap đã tối ưu: {hopt}/400")


def main():
    t0 = time.time()
    rng = random.Random(20261222)
    table1_exact()
    table2_uniform(rng)
    table3_discrete(rng)
    table4_hard(rng)
    table5_mixture(rng)
    table6_strategies(rng)
    table7_fixing(rng)
    table8_tail(rng)
    print(f"\nTổng thời gian benchmark: {time.time() - t0:.1f} giây")


if __name__ == "__main__":
    main()
