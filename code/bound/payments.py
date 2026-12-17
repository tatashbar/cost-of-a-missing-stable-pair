"""Additional payment in thousandths for the five-label sum."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')


def common_future(keys):
    """keys is a list of (type, index, waiting tuple, arrival) with multiplicity."""
    if sum(q == 'A' for q, i, w, u in keys) != 4:
        return 0
    if sum(q == 'C' and i == 2 for q, i, w, u in keys) != 2:
        return 0
    if any((q == 'C' and u == 1) or (q == 'S' and i == 4) for q, i, w, u in keys):
        return 0
    k = sum(q == 'S' and i == 3 for q, i, w, u in keys)
    return 133 + 50*k


def check_common():
    for k in range(5):
        assert 2*Q('.34657') - (4-k)*Q('.13994') - k*Q('.08918') > Q(133 + 50*k, 1000)


if __name__ == '__main__':
    check_common()
    print('Checked the common-future comparison for all five counts.')
