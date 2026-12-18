"""Structural checks for the common-future payment, on every normalized five-label history.
Uses cycles and change from checkfive.py in the same directory (or on PYTHONPATH).
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
from collections import Counter
from checkfive import cycles, change
from payments import common_future, check_common

if not __debug__:
    raise RuntimeError('Run with assertions enabled.')


def inspect(trace, keys):
    # Each event stores its support bitmask and the people in its cycle.
    swaps = [j for j, (mask, _) in enumerate(trace) if mask.bit_count() == 2]
    child, = [j for j, (mask, _) in enumerate(trace) if mask.bit_count() == 3]
    assert len(swaps) == 2
    a, = [j for j in swaps if trace[j][0] & trace[child][0]]
    b, = [j for j in swaps if not trace[j][0] & trace[child][0]]
    assert a < child
    assert all(mask == 31 or i in (a, b, child) for i, (mask, _) in enumerate(trace))
    lines = [[j for j, (_, p) in enumerate(trace) if v in p] for v in range(10)]
    next_b = sum(len(lines[v]) > 1 for v in trace[b][1])
    next_c = sum(lines[v][-1] > child for v in trace[child][1])
    assert next_b in (2, 4) and next_c in (2, 4)
    one_each = any(q == 'C' and u == 1 for q, i, w, u in keys)
    amount = common_future(keys)
    assert bool(amount) == (next_b == 4) == (not one_each)
    if not amount:
        return 0
    assert next_c == 4
    # Compute transitive futures without using the support test.
    def strict(e):
        people = set(trace[e][1])
        following = []
        for j in range(e + 1, len(trace)):
            if not people.isdisjoint(trace[j][1]):
                following.append(j)
                people.update(trace[j][1])
        return following
    assert strict(b) == strict(child) == [j for j, (mask, _) in enumerate(trace) if mask == 31]
    assert trace[b][1].isdisjoint(trace[a][1] | trace[child][1])
    assert len(trace[a][1] & trace[child][1]) == 2
    assert all(lines[v][0] == b and trace[lines[v][1]][0] == 31 for v in trace[b][1])
    children = trace[child][1] - trace[a][1]
    assert len(children) == 2
    k = sum(len(lines[v]) >= 3 for v in trace[b][1])
    assert amount == (300,360,428)[sum(len(lines[v])>=3 for v in children)]
    return amount


def run():
    keys, rows = {}, set()
    counts = Counter()
    num = 0
    def visit(p, men, women, masks, ids, trace):
        nonlocal num
        num += 1
        if ids:
            rows.add(ids)
            row = [list(keys)[j] for j in ids]
            if sum(key[0] == 'A' for key in row) == 4 and any(key[0] in 'PC' for key in row):
                amount = inspect(trace, row)
                counts[ids, amount] += 1
        if not trace:
            events = [tuple(range(k)) for k in range(2, 6)]
        else:
            allowed = [[y for y, w in enumerate(p) if person[2][w] >= 0] for person in men]
            events = (e for x in range(4) for e in cycles(allowed, (x,)))
        for event in events:
            support = 0
            for x in event:
                support |= masks[x]
            q, updated = p.copy(), masks.copy()
            new_m, new_w = men.copy(), women.copy()
            charges = []
            participants = set()
            for x, y in zip(event, event[1:] + event[:1]):
                w = p[y]
                participants.update((x, 5 + w))
                q[x], updated[x] = w, support
                new_m[x] = change(men[x], support, w, len(event), charges)
                new_w[w] = change(women[w], support, x, len(event), charges)
            extra = tuple(keys.setdefault(c, len(keys)) for c in charges)
            visit(q, new_m, new_w, updated, tuple(sorted(ids + extra)), trace + ((support, participants),))

    start = [('-', 1, tuple(-1 if j == x else 0 for j in range(5))) for x in range(5)]
    visit(list(range(5)), start, start, [1 << x for x in range(5)], (), ())
    assert (num, len(keys), len(rows)) == (517320, 51, 8442)
    indices = {row: j for j, row in enumerate(sorted(rows))}
    common = sum(n for (_, amount), n in counts.items() if amount)
    assert common == 900 and sum(counts.values()) == 1296
    print('Checked', num, 'histories, including', common, 'with common strict future.')
    print('row index   histories   payment in thousandths')
    for (row, amount), count in sorted(counts.items()):
        print(f'{indices[row]:9} {count:11} {amount:25}')


if __name__ == '__main__':
    check_common()
    run()
