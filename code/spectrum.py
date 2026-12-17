"""Scalar checks for the bridge induction and numerical upper spectra."""
from fractions import Fraction


def delta(j):
    u = min(j, 248)
    return min(268**2 - u*u, 603*(248-u))


def check_endpoints():
    assert all(0 <= delta(j) <= 268**2-j*j for j in range(269))
    assert all(delta(j) >= delta(j+1) for j in range(268))
    assert all(delta(j) == 268**2-j*j for j in range(187))
    assert all(delta(j) == 0 for j in range(248, 269))
    count = 0
    min_positive = None
    for j in range(249):
        for k in [*range(249), 268]:
            d, f = delta(j), delta(k)
            z = 4*(268*248-j*k)-d-f
            assert 0 <= z <= 4*190112
            margin = z*(8*190112-z) - 16*268**2*(d+f) + 8*d*f
            assert margin >= 0
            if z:
                min_positive = margin if min_positive is None else min(margin, min_positive)
            count += 1
    print("pairs", count, "minimum margin for positive z", min_positive)
    assert (1-Fraction(4, 25))**2/9 > Fraction(20, 268)


def spectrum():
    n, previous, current, loss = 2, 1, 2, 1
    print("order threshold third second XOR")
    while n <= 64:
        if n >= 8:
            assert loss % 10 == 0
            print(n, current-loss, current-9*loss//10, current-7*loss//10, current)
        n, previous, current, loss = 2*n, current, 3*current**2-2*previous**4, loss*current


if __name__ == "__main__":
    check_endpoints()
    spectrum()

