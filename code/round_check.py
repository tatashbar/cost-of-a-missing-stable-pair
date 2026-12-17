"""Independent checks on XOR prefixes via window gains. Run without -O."""
if not __debug__:
    raise RuntimeError('Assertions must be enabled')


def bounds(f, a):
    """Compute bounds on whole counts and gains from an admissible prefix."""
    m = len(f) - 1
    n = 2*m
    total = [0, 1] + [0]*(n-1)
    gain = [0]*m
    for r in range(2, m+1):
        # Allow short windows of lengths 2 through r. A proper overlap
        # has length between 1 and min(r-1,m/2).
        z = f[r]
        for u in range(max(1, r-m//2), r):
            gain[u] = max(gain[u], z*z - max(1, z-a[u])**2)
        # Maximum over compositions of the total increment.
        increments = [0]*n
        for t in range(1, n):
            increments[t] = max(increments[t-j] + gain[j]
                                for j in range(1, min(m, t+1)))
        # Count from a longest window of length r.
        for t in range(r, n+1):
            total[t] = max(total[t], z*z + increments[t-r])
    return total, increments


def advance(a, size, value, half):
    # Periodic formula at every argument up through size-1.
    period = size//4
    return [(u//period)*(value*value-half**4)
            + (half**2+a[u % period])**2-half**4
            for u in range(size)]


f, a = [0, 1, 2], [0, 1]
previous, current, loss, d = 1, 2, 1, 1
for k in range(2, 9):
    n = 2**k
    predicted = advance(a, n, current, previous)
    f, a = bounds(f, a)
    assert a == predicted
    assert f[n//2:] == [current**2 + a[j] for j in range(n//2+1)]
    assert max(f[1:n//2+1]) == current**2
    previous, current, loss, d = (current, 3*current**2-2*previous**4,
                                  loss*(2*current-loss), d*current)
    assert f[n] == current and max(f[1:n]) == current-loss
    if n == 128:
        assert 4*loss > n*d
    if n == 256:
        assert 100*loss > 24*n*d and 32*loss < current
    print(n, 'lengths', n//2, 'through', n, 'and all increments verified')
