"""Verify all transfers on a support of size five using integer arithmetic.

check(five) reconstructs the histories and takes no input from the optimizer.
Optional: python3 checkfive.py --generate mew_5sign.dat writes the rows for it.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules
if not __debug__:
    raise RuntimeError("Run without -O.")


def cycles(allowed, path):
    """Each man in path receives the current partner of his successor."""
    choices = allowed[path[-1]]
    if path[0] in choices:
        yield path
    for y in choices:
        if y > path[0] and y not in path:
            yield from cycles(allowed, path + (y,))


def change(person, support, partner, length, charges):
    # Entries are -1 for partners met, 0 outside the support, and otherwise
    # the first index at which the still unmet partner entered the support.
    kind, i, arrival = person
    s = support.bit_count()
    assert arrival[partner] >= 0
    if s == 5:
        waiting = tuple(sorted(a for a in arrival if a > 0))
        u = arrival[partner] or i
        charges.append((kind, i, waiting, u))
    if i == 1:
        if s == 3:
            kind = 'C' if length == 2 else 'T'
        else:
            kind = 'A' if s == 2 else 'O'
    elif i == 2 and kind == 'A':
        kind = 'P' if s == 3 else 'F' if s == 4 else 'S'
    elif i == 3 and kind == 'F':
        kind = 'D' if s == 4 else 'L'
    new = list(arrival)
    for j in range(5):
        if support & (1 << j) and not new[j]:
            new[j] = i
    new[partner] = -1
    return kind, i + 1, tuple(new)


def enumerate_rows():
    # Each row is the multiset of keys at full support across an entire history.
    keys, rows, count = {}, set(), 0

    def visit(p, men, women, masks, row):
        nonlocal count
        count += 1
        if row:
            rows.add(row)
        if count == 1:  # empty history, first cycle fixed up to relabeling
            events = [tuple(range(k)) for k in range(2, 6)]
        else:
            allowed = [[y for y, w in enumerate(p) if man[2][w] >= 0]
                       for man in men]
            events = (e for x in range(4) for e in cycles(allowed, (x,)))
        for event in events:
            support = 0
            for x in event:
                support |= masks[x]
            new_p, new_masks = p.copy(), masks.copy()
            new_m, new_w = men.copy(), women.copy()
            charges = []
            for x, y in zip(event, event[1:] + event[:1]):
                w = p[y]
                new_p[x], new_masks[x] = w, support
                new_m[x] = change(men[x], support, w, len(event), charges)
                new_w[w] = change(women[w], support, x, len(event), charges)
            ids = tuple(keys.setdefault(c, len(keys)) for c in charges)
            visit(new_p, new_m, new_w, new_masks, tuple(sorted(row + ids)))

    start = [('-', 1, tuple(-1 if j == x else 0 for j in range(5))) for x in range(5)]
    visit(list(range(5)), start, start, [1 << x for x in range(5)], ())
    assert (count, len(keys), len(rows)) == (517320, 51, 8442)
    return count, keys, rows


def check(five):
    count, keys, rows = enumerate_rows()
    assert keys.keys() == five.keys()
    values = [five[k] for k in keys]
    assert all(type(v) is int for v in values)
    kinds=[k[0] for k in keys]
    from payments import common_future
    keylist=list(keys)
    for row in rows:
        a=sum(kinds[i]=='A' for i in row)
        f=sum(kinds[i]=='F' for i in row)
        child=any(kinds[i] in ('C','P') for i in row)
        anc=[keylist[i] for i in row]
        def n(letter,j):return sum(q==letter and i==j for q,i,w,u in anc)
        bonus=1200 if a==8 else 800 if a==6 and child else 0
        if a==2 and f in (2,4) and child:
            kp=n('P',3)
            assert 0<=kp<=2
            bonus=(340 if f==4 else 240)+80*kp
            if f==4 and kp==n('S',3)==2:
                assert n('P',4)<=2
                bonus=536+44*n('P',4)
                from payments import increments
                assert n('S',4)<=2 and n('L',4)<=4
                bonus+=increments[n('P',4)][n('S',4)][max(0,n('L',4)-2)]
        if a==4 and child:
            bonus=240 if any(q=='C' and u==1 for q,i,w,u in anc) else common_future(anc)
        if child and any(kinds[i]=='O' for i in row):
            assert bonus==0
            assert sum(values[i] for i in row)<=400*10**11*sum(kinds[i]=='D' for i in row)
            continue
        if sorted(kinds[i] for i in row)==list('CFFP'):
            assert n('C',2)==n('P',3)==1
            bonus+=60
        assert sum(values[i] for i in row) <= bonus*10**12, row
    print('Five-label checks passed for', count, 'histories,', len(keys),
          'keys and', len(rows), 'distinct nonempty multisets.')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate', required=True, metavar='PATH')
    path = parser.parse_args().generate
    count, keys, rows = enumerate_rows()
    with open(path, 'w', encoding='ascii') as output:
        print(repr(keys), file=output)
        for row in sorted(rows):
            print(*row, file=output)
    print(count, 'histories,', len(keys), 'keys and', len(rows), 'rows.')
