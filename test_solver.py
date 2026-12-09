"""Correctness checks: solver and each method vs brute force."""
import itertools
import random

import main as solver


def brute(items, capacity):
    best = 0
    for r in range(len(items) + 1):
        for comb in itertools.combinations(items, r):
            if sum(w for w, v in comb) <= capacity:
                best = max(best, sum(v for w, v in comb))
    return best


def check_random(trials=400):
    rng = random.Random(42)
    for trial in range(trials):
        n = rng.randint(0, 15)
        style = trial % 4
        if style == 0:  # capacity-DP shape
            items = [(rng.randint(1, 40), rng.randint(0, 100))
                     for _ in range(n)]
            capacity = rng.randint(0, 60)
        elif style == 1:  # value-DP shape
            items = [(rng.randint(1, 10 ** 12), rng.randint(0, 10))
                     for _ in range(n)]
            capacity = rng.randint(0, 10 ** 13)
        elif style == 2:  # meet-in-the-middle shape
            items = [(rng.randint(10 ** 11, 10 ** 12),
                      rng.randint(10 ** 8, 10 ** 9)) for _ in range(n)]
            capacity = int(sum(w for w, v in items) * rng.random())
        else:  # many equal items
            items = [(rng.choice([1, 2, 3]), rng.randint(0, 5))
                     for _ in range(n)]
            capacity = rng.randint(0, 10)
        usable = [(w, v) for w, v in items if w <= capacity and v > 0]
        expected = brute(items, capacity)
        assert solver.solve_case(usable, capacity) == expected, trial
        if usable and capacity > 0:
            total_value = sum(v for w, v in usable)
            assert solver.meet_in_middle(usable, capacity) == expected
            assert solver.frontier(sorted(usable, reverse=True),
                                   capacity, 10 ** 9) == expected
            if capacity <= 2000:
                assert solver.dp_capacity(sorted(usable),
                                          capacity) == expected
            if total_value <= 2000:
                assert solver.dp_value(usable, capacity,
                                       total_value) == expected


def check_edges():
    assert solver.solve_case([], 10) == 0
    assert solver.solve_case([(5, 7)], 0) == 0
    assert solver.solve_case([(5, 7)], 5) == 7  # exact fit
    assert solver.solve_case([(3, 5), (4, 6)], 7) == 11
    assert solver.solve_case([(2, 3)] * 4, 6) == 9  # equal items


if __name__ == "__main__":
    check_edges()
    check_random()
    print("all tests passed")
