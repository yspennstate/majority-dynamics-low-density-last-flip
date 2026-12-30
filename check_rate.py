"""Finite checks for the last-flip upper bound (Python 3, standard library).

1. Flip inequalities and the drift inequality for every set in a 4 x 4 box
   and for random sets in larger boxes.
2. The splitting into star clusters, on random runs with common clocks, d=2,3.
3. The four flips which show that no nonnegative degree weights have q(0) < 4/3.
"""
import itertools, json, random

N4 = ((1, 0), (-1, 0), (0, 1), (0, -1))
Q = (8, 7, 6, 3, 0)          # six times q(d) = 4/3, 7/6, 1, 1/2, 0


def neighbours(d):
    out = []
    for k in range(d):
        for s in (1, -1):
            v = [0] * d
            v[k] = s
            out.append(tuple(v))
    return out


def add(x, v):
    return tuple(a + b for a, b in zip(x, v))


def degree(S, x, nb):
    return sum(add(x, v) in S for v in nb)


def flippable(S, nb):
    d = len(nb) // 2
    out = [x for x in S if degree(S, x, nb) <= d - 1]
    seen = set()
    for x in S:
        for v in nb:
            y = add(x, v)
            if y not in S and y not in seen:
                seen.add(y)
                if degree(S, y, nb) >= d + 1:
                    out.append(y)
    return out


def P(S):
    return sum(4 - degree(S, x, N4) for x in S)


def Q6(S):
    return sum(Q[degree(S, x, N4)] for x in S)


def check_set(S, eps_list, stats):
    fl = flippable(S, N4)
    if S:
        assert Q6(S) >= 6 and P(S) >= 4
    if not fl:
        return
    p, q = P(S), Q6(S)
    succ = []
    for x in fl:
        T = S ^ {x}
        unstable = bool(flippable(T, N4))
        dp, dq = P(T) - p, Q6(T) - q
        assert dp <= -2, (S, x)
        assert dq <= 0, (S, x)
        if len(fl) == 1 and unstable:
            assert dq <= -6, (S, x)
            stats["solitary"] += 1
        succ.append((unstable, dp, dq, P(T), Q6(T)))
    for eps in eps_list:
        def logf(pp, qq):
            return 2.0 ** (pp / 2) * (2 * eps) ** (-qq / 6)
        f = logf(p, q)
        gen = sum((logf(pp, qq) if u else 1.0) - f for u, _, _, pp, qq in succ)
        assert gen <= -(1 - eps) * f * (1 - 1e-12), (S, eps)
    stats["unstable"] += 1
    stats["flips"] += len(fl)


def animal(m, d, rng):
    steps = [v for v in itertools.product((-1, 0, 1), repeat=d) if any(v)]
    S = {(0,) * d}
    while len(S) < m:
        S.add(add(rng.choice(sorted(S)), rng.choice(steps)))
    return frozenset(S)


def star_clusters(S, d):
    steps = [v for v in itertools.product((-1, 0, 1), repeat=d) if any(v)]
    left, out = set(S), []
    while left:
        st = [left.pop()]
        comp = set(st)
        while st:
            x = st.pop()
            for v in steps:
                y = add(x, v)
                if y in left:
                    left.remove(y)
                    comp.add(y)
                    st.append(y)
        out.append(comp)
    return out


def split_run(d, side, density, rings, rng, stats):
    nb = neighbours(d)
    box = list(itertools.product(range(side), repeat=d))
    S = {x for x in box if rng.random() < density}
    parts = star_clusters(S, d)
    for _ in range(rings):
        fl = flippable(S, nb)
        if not fl:
            break
        # a ring somewhere; rings at sites that cannot flip in S must not flip any part
        x = rng.choice(fl) if rng.random() < 0.7 else rng.choice(box)

        def flips(A, x):
            k = degree(A, x, nb)
            return k <= d - 1 if x in A else k >= d + 1

        moved = [i for i, A in enumerate(parts) if flips(A, x)]
        if flips(S, x):
            assert len(moved) == 1, (d, x, moved)
            parts[moved[0]] ^= {x}
            S ^= {x}
            stats["split_flips"] += 1
        else:
            assert not moved, (d, x, moved)
        union = set()
        for A in parts:
            assert not (union & A)
            union |= A
        assert union == S
    stats["split_runs"] += 1


def four_flips():
    """Change of the degree histogram for the four flips used in the paper."""
    def hist(S):
        h = [0] * 5
        for x in S:
            h[degree(S, x, N4)] += 1
        return h

    def cells(text):
        return frozenset((int(c[0]), int(c[1])) for c in text.split())

    # set, flipped site, expected change of (n0..n4), solitary
    data = [
        ("00 01 02 03 10 11", (0, 3), [0, 0, -1, 0, 0], True),
        ("00 01 03 04 10 11 13 14 21 22 23 31 32", (1, 2), [0, 0, 0, -2, 3], True),
        ("00 02 03 10 11", (0, 1), [0, -3, 3, 1, 0], False),
    ]
    for text, x, change, solitary in data:
        S = cells(text)
        T = S ^ {x}
        assert x in flippable(S, N4)
        assert [b - a for a, b in zip(hist(S), hist(T))] == change
        if solitary:
            assert flippable(S, N4) == [x] and flippable(T, N4)
    S = frozenset({(0, -1), (0, 1), (1, 0)})
    assert (0, 0) in flippable(S, N4)
    assert [b - a for a, b in zip(hist(S), hist(S | {(0, 0)}))] == [-3, 3, 0, 1, 0]


def main():
    four_flips()
    rng = random.Random(20261230)
    stats = {"unstable": 0, "flips": 0, "solitary": 0, "split_runs": 0, "split_flips": 0}
    eps = (0.5, 0.1, 0.01)
    cells = [(i, j) for i in range(4) for j in range(4)]
    for bits in range(1 << len(cells)):
        S = frozenset(c for k, c in enumerate(cells) if bits >> k & 1)
        check_set(S, eps if bits % 16 == 0 else (0.1,), stats)
    for _ in range(8000):
        m = rng.randint(2, 60)
        check_set(animal(m, 2, rng), eps, stats)
    for _ in range(4000):
        side = rng.randint(5, 10)
        rho = rng.uniform(0.3, 0.8)
        S = frozenset((i, j) for i in range(side) for j in range(side) if rng.random() < rho)
        check_set(S, (0.1,), stats)
    for _ in range(800):
        split_run(2, 9, rng.uniform(0.05, 0.6), 400, rng, stats)
    for _ in range(150):
        split_run(3, 5, rng.uniform(0.05, 0.6), 400, rng, stats)
    print(json.dumps(stats))


if __name__ == "__main__":
    main()
