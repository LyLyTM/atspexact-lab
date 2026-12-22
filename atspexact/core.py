"""ATSP chính xác thu nhỏ: assignment relaxation, branch-and-bound loại
subtour, cố định cung theo reduced cost, liệt kê có cắt tỉa, Held-Karp.

Tái dựng tường minh cơ chế trong abstract arXiv:2612.33861 (chỉ đọc
abstract): thuật toán xác định chính xác cho ATSP, thời gian kỳ vọng đa
thức khi chi phí cung độc lập đều [0,1]; tìm kiếm cố định từng cung
trước khi chuyển sang liệt kê; thuật toán "nhanh với xác suất cao"
trước đó có kỳ vọng công việc hàm mũ trên cùng phân phối.

Ma trận chi phí: tuple các tuple, cost[i][i] is None (cấm tự vòng),
các phần tử còn lại là int/Fraction/float không âm.
"""
from fractions import Fraction
from heapq import heappop, heappush
from itertools import permutations, product
import random


def tour_cost(cost, tour):
    n = len(cost)
    return sum(cost[tour[k]][tour[(k + 1) % n]] for k in range(n))


def succ_cost(cost, succ):
    return sum(cost[i][succ[i]] for i in range(len(cost)))


def subtours(succ):
    n = len(succ)
    seen = [False] * n
    out = []
    for s in range(n):
        if seen[s]:
            continue
        cyc = []
        v = s
        while not seen[v]:
            seen[v] = True
            cyc.append(v)
            v = succ[v]
        out.append(cyc)
    return out


def is_tour(succ):
    return len(subtours(succ)) == 1


def brute_force(cost):
    n = len(cost)
    best, best_tour = None, None
    for perm in permutations(range(1, n)):
        tour = (0,) + perm
        c = tour_cost(cost, tour)
        if best is None or c < best:
            best, best_tour = c, tour
    return best, best_tour


def held_karp(cost):
    """DP Held-Karp chính xác; trả (chi phí, tour, số trạng thái)."""
    n = len(cost)
    INF = None
    dp = {}
    parent = {}
    for j in range(1, n):
        dp[(1 << j, j)] = cost[0][j]
        parent[(1 << j, j)] = 0
    states = len(dp)
    full = (1 << n) - 2  # bit 1..n-1
    for mask in range(1, full + 1):
        for j in range(1, n):
            if not mask & (1 << j):
                continue
            cur = dp.get((mask, j))
            if cur is INF:
                continue
            for k in range(1, n):
                if mask & (1 << k):
                    continue
                nmask = mask | (1 << k)
                val = cur + cost[j][k]
                states += 1
                if (nmask, k) not in dp or val < dp[(nmask, k)]:
                    dp[(nmask, k)] = val
                    parent[(nmask, k)] = j
    best, last = None, None
    for j in range(1, n):
        val = dp[(full, j)] + cost[j][0]
        if best is None or val < best:
            best, last = val, j
    tour = [0]
    mask, j = full, last
    rev = []
    while j != 0:
        rev.append(j)
        pj = parent[(mask, j)]
        mask ^= 1 << j
        j = pj
    tour.extend(reversed(rev))
    return best, tuple(tour), states


def assignment(cost, forbidden=frozenset(), forced=()):
    """Bài toán gán (assignment relaxation) bằng DP tập con chính xác.

    forced: tuple các cung (i, j) bắt buộc dùng. Trả (chi phí, succ)
    hoặc None nếu không khả thi.
    """
    n = len(cost)
    forced_map = {}
    forced_cols = set()
    for i, j in forced:
        if i in forced_map or j in forced_cols or i == j:
            return None
        if (i, j) in forbidden:
            return None
        forced_map[i] = j
        forced_cols.add(j)
    # dp[mask] = chi phí gán các hàng 0..popcount(mask)-1 vào cột mask
    size = 1 << n
    dp = [None] * size
    parent = [-1] * size
    dp[0] = 0
    popcount = [bin(m).count("1") for m in range(size)]
    for mask in range(size):
        cur = dp[mask]
        if cur is None:
            continue
        i = popcount[mask]
        if i >= n:
            continue
        row = cost[i]
        if i in forced_map:
            cand = (forced_map[i],)
        else:
            cand = range(n)
        for j in cand:
            if mask & (1 << j) or j == i or (i, j) in forbidden:
                continue
            nmask = mask | (1 << j)
            val = cur + row[j]
            if dp[nmask] is None or val < dp[nmask]:
                dp[nmask] = val
                parent[nmask] = j
    full = size - 1
    if dp[full] is None:
        return None
    succ = [None] * n
    mask = full
    while mask:
        j = parent[mask]
        pmask = mask ^ (1 << j)
        succ[popcount[pmask]] = j
        mask = pmask
    return dp[full], tuple(succ)


def heuristic_tour(cost):
    """Greedy từ mọi điểm bắt đầu + relocate/swap cục bộ (chặn trên)."""
    n = len(cost)
    best, best_tour = None, None
    for start in range(n):
        tour = [start]
        left = set(range(n)) - {start}
        while left:
            nxt = min(left, key=lambda j: cost[tour[-1]][j])
            tour.append(nxt)
            left.discard(nxt)
        # cải thiện cục bộ: relocate một thành phố, swap hai thành phố
        improved = True
        cur = tour_cost(cost, tour)
        while improved:
            improved = False
            for a in range(n):
                for b in range(n):
                    if a == b:
                        continue
                    cand = tour[:]
                    city = cand.pop(a)
                    cand.insert(b, city)
                    c = tour_cost(cost, cand)
                    if c < cur:
                        tour, cur, improved = cand, c, True
            for a in range(n):
                for b in range(a + 1, n):
                    cand = tour[:]
                    cand[a], cand[b] = cand[b], cand[a]
                    c = tour_cost(cost, cand)
                    if c < cur:
                        tour, cur, improved = cand, c, True
        if best is None or cur < best:
            best, best_tour = cur, tuple(tour)
    return best, best_tour


def branch_and_bound(cost, strategy="subtour", node_cap=200000,
                     init_forbidden=frozenset(), init_forced=()):
    """B&B trên assignment relaxation, best-bound-first.

    strategy='subtour': rẽ nhánh cấm từng cung của subtour nhỏ nhất
    (kiểu loại subtour Bellmore–Malone; các nhánh chồng nhau).
    strategy='arc': cố định một cung của subtour nhỏ nhất — nhánh
    dùng cung / nhánh cấm cung (phân hoạch, "cố định từng cung").
    Trả dict: cost, tour, nodes (số lần giải assignment), capped.
    """
    n = len(cost)
    ub, ub_tour = heuristic_tour(cost)
    arcs = {(ub_tour[k], ub_tour[(k + 1) % n]) for k in range(n)}
    if arcs & set(init_forbidden) or not set(init_forced) <= arcs:
        ub, ub_tour = float("inf"), None
    root = assignment(cost, init_forbidden, init_forced)
    if root is None:
        return {"cost": None, "tour": None, "nodes": 1, "capped": False}
    nodes = 1
    # heap: (bound, counter, forbidden, forced, succ)
    heap = [(root[0], 0, init_forbidden, tuple(sorted(init_forced)), root[1])]
    counter = 0
    capped = False
    while heap:
        bound, _, forbidden, forced, succ = heappop(heap)
        if bound >= ub:
            continue
        subs = subtours(succ)
        if len(subs) == 1:
            ub = bound
            tour = [0]
            v = succ[0]
            while v != 0:
                tour.append(v)
                v = succ[v]
            ub_tour = tuple(tour)
            continue
        sub = min(subs, key=len)
        arcs = [(sub[k], sub[(k + 1) % len(sub)]) for k in range(len(sub))]
        forced_set = set(forced)
        free_arcs = [a for a in arcs if a not in forced_set]
        if not free_arcs:
            continue  # subtour toàn cung bắt buộc: không thành tour được
        if strategy == "subtour":
            children = [(forbidden | {a}, forced) for a in free_arcs]
        elif strategy == "arc":
            a = free_arcs[0]
            children = [(forbidden, tuple(sorted(forced + (a,)))),
                        (forbidden | {a}, forced)]
        else:
            raise ValueError(strategy)
        for fbd, frc in children:
            if nodes >= node_cap:
                capped = True
                heap = []
                break
            res = assignment(cost, fbd, frc)
            nodes += 1
            if res is None or res[0] >= ub:
                continue
            counter += 1
            heappush(heap, (res[0], counter, fbd, frc, res[1]))
    return {"cost": ub, "tour": ub_tour, "nodes": nodes, "capped": capped}


def enumeration(cost, node_cap=2000000):
    """Liệt kê đường đi DFS từ thành phố 0, cắt tỉa bằng chặn dưới
    tổng min cung ra. Trả dict cost/tour/nodes."""
    n = len(cost)
    ub, ub_tour = heuristic_tour(cost)
    nodes = 0
    capped = False

    def dfs(last, mask, so_far, path):
        nonlocal ub, ub_tour, nodes, capped
        nodes += 1
        if nodes > node_cap:
            capped = True
            return
        if mask == (1 << n) - 1:
            total = so_far + cost[last][0]
            if total < ub:
                ub, ub_tour = total, tuple(path)
            return
        # chặn dưới: mỗi nút chưa có cung ra (last + chưa thăm) phải
        # trả ít nhất min cung tới (chưa thăm hoặc 0)
        bound = so_far
        targets = [j for j in range(n) if not mask & (1 << j)] + [0]
        for i in [last] + [j for j in range(n) if not mask & (1 << j)]:
            bound += min(cost[i][j] for j in targets if j != i)
        if bound >= ub:
            return
        nxts = sorted((j for j in range(n) if not mask & (1 << j)),
                      key=lambda j: cost[last][j])
        for j in nxts:
            dfs(j, mask | (1 << j), so_far + cost[last][j], path + [j])
            if capped:
                return

    dfs(0, 1, 0, [0])
    return {"cost": ub, "tour": ub_tour, "nodes": nodes, "capped": capped}


def arc_fixing(cost, ub=None, eps=1e-9, mode='all'):
    """Cố định/cấm cung theo kiểm định chặn (reduced-cost fixing):
    với mỗi cung ngoài assignment tối ưu, ép dùng cung đó mà chặn
    dưới >= ub thì cấm; với mỗi cung trong assignment, cấm cung đó
    mà chặn dưới >= ub thì cố định. Các kiểm định phụ thuộc nhau:
    áp dụng tuần tự, cập nhật tập cấm/cố định sau mỗi kiểm định.

    Trả dict: tests, forbidden, forced, root_bound.
    """
    n = len(cost)
    if ub is None:
        ub, _ = heuristic_tour(cost)
    forbidden = frozenset()
    forced = ()
    root = assignment(cost, forbidden, forced)
    tests = 0
    changed = True
    while changed:
        changed = False
        res = assignment(cost, forbidden, forced)
        if res is None:
            break
        succ = res[1]
        in_assign = {(i, succ[i]) for i in range(n)}
        if mode == 'subtour':
            # chỉ kiểm định cung nằm trong subtour của assignment hiện
            # tại ("cố định từng cung" chọn lọc thay vì mọi cung)
            subs = subtours(succ)
            if len(subs) == 1:
                break
            sub_arcs = {(sub[k], sub[(k + 1) % len(sub)])
                        for sub in subs for k in range(len(sub))}
            in_assign &= sub_arcs
            only_assign = True
        else:
            only_assign = False
        for i in range(n):
            if changed:
                break
            for j in range(n):
                if changed:
                    break
                if i == j or (i, j) in forbidden or (i, j) in forced:
                    continue
                if (i, j) in in_assign:
                    # cấm thử: nếu chặn dưới chạm ub, cung này bắt buộc
                    tests += 1
                    r = assignment(cost, forbidden | {(i, j)}, forced)
                    if r is None or r[0] > ub + eps:
                        forced = tuple(sorted(forced + ((i, j),)))
                        changed = True
                else:
                    if only_assign:
                        continue
                    if any(a == i or b == j for a, b in forced):
                        continue
                    tests += 1
                    r = assignment(cost, forbidden,
                                   tuple(sorted(forced + ((i, j),))))
                    if r is None or r[0] > ub + eps:
                        forbidden = forbidden | {(i, j)}
                        changed = True
    return {"tests": tests, "forbidden": forbidden, "forced": forced,
            "root_bound": root[0] if root else None, "ub": ub}


# ---------- bộ sinh instance ----------

def uniform_discrete(n, k, rng):
    return tuple(tuple(None if i == j else rng.randrange(k)
                       for j in range(n)) for i in range(n))


def uniform_float(n, rng):
    return tuple(tuple(None if i == j else rng.random()
                       for j in range(n)) for i in range(n))


def planted_two_cycles(n, rng, cheap=0.0, lo=0.5, hi=1.0):
    """n chẵn: các cặp 2-cycle chi phí ~cheap, mọi cung khác đắt.
    Assignment tối ưu là hợp các 2-cycle; tour thật phải trả đắt."""
    assert n % 2 == 0
    pairs = set()
    for a in range(0, n, 2):
        pairs.add((a, a + 1))
        pairs.add((a + 1, a))
    return tuple(tuple(None if i == j else
                       (cheap + rng.random() * 0.01 if (i, j) in pairs
                        else lo + rng.random() * (hi - lo))
                       for j in range(n)) for i in range(n))


def planted_tour(n, rng, cheap=0.0, lo=0.5, hi=1.0):
    order = list(range(n))
    rng.shuffle(order)
    good = {(order[k], order[(k + 1) % n]) for k in range(n)}
    return tuple(tuple(None if i == j else
                       (cheap + rng.random() * 0.01 if (i, j) in good
                        else lo + rng.random() * (hi - lo))
                       for j in range(n)) for i in range(n))


def relabel(cost, perm):
    n = len(cost)
    return tuple(tuple(cost[perm[i]][perm[j]] for j in range(n))
                 for i in range(n))


# ---------- kỳ vọng chính xác trên vũ trụ rời rạc nhỏ ----------

def exact_universe(n, k, strategy="subtour"):
    """Liệt kê MỌI ma trận chi phí nguyên 0..k-1 ngoài đường chéo;
    kỳ vọng số nút B&B chính xác bằng Fraction, kèm phân phối."""
    arcs = [(i, j) for i in range(n) for j in range(n) if i != j]
    total_nodes = 0
    dist = {}
    assign_is_tour = 0
    gap_sum = Fraction(0)
    count = 0
    for vals in product(range(k), repeat=len(arcs)):
        grid = [[None] * n for _ in range(n)]
        for (i, j), v in zip(arcs, vals):
            grid[i][j] = v
        cost = tuple(tuple(r) for r in grid)
        res = branch_and_bound(cost, strategy=strategy)
        total_nodes += res["nodes"]
        dist[res["nodes"]] = dist.get(res["nodes"], 0) + 1
        root = assignment(cost)
        if is_tour(root[1]):
            assign_is_tour += 1
        gap_sum += Fraction(res["cost"] - root[0])
        count += 1
    return {
        "count": count,
        "mean_nodes": Fraction(total_nodes, count),
        "max_nodes": max(dist),
        "dist": dist,
        "p_assign_tour": Fraction(assign_is_tour, count),
        "mean_gap": gap_sum / count,
    }


def quantile(sorted_vals, q):
    if not sorted_vals:
        return None
    idx = min(len(sorted_vals) - 1, int(q * len(sorted_vals)))
    return sorted_vals[idx]


def mc_stats(values):
    vals = sorted(values)
    m = len(vals)
    total = sum(vals)
    top1 = sum(vals[max(0, m - max(1, m // 100)):])
    return {
        "mean": total / m,
        "median": vals[m // 2],
        "p95": quantile(vals, 0.95),
        "max": vals[-1],
        "top1_share": top1 / total if total else 0.0,
    }
