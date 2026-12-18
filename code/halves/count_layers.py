"""Count the kernel generator's records independently using layer multiplicities.

There are no wire names or histories in this calculation. A state records
the number of unused sources and the multiset of buckets. Each bucket has
(size, obligation, previous-layer membership). Buckets remain distinct
even if they have equal attributes.
"""

from functools import lru_cache
from itertools import combinations_with_replacement

LIMIT = 24
EXPECTED = (6, 17, 32, 97, 192, 587, 1163, 3699, 7172, 23933, 45459,
            157903, 296973, 1058860, 1996187, 7204390, 13754438, 49680764)


@lru_cache(maxsize=None)
def count(fresh, buckets, budget):
    # A layer is a multiset of operations on old buckets and fresh sources.
    # An operation is (input bucket indices, fresh inputs, cost, new buckets).
    operations = []
    if not buckets:
        for j in range(2, fresh + 1):
            operations.append(((), j, j - 1, ((j - 1, True, True),)))
    for i, (size, debt, recent) in enumerate(buckets):
        if recent:
            for j in range(1, fresh + 1):
                if not debt:  # relay path
                    operations.append(((i,), j, j, ((j, True, True),)))
                # one old input to an internal cycle
                output = ((2, False, True),) if j == 1 else (
                    (1, False, True), (j, True, True))
                operations.append(((i,), j, j + 1, output))

    # Two old inputs can meet only at a swap and neither can be obligated.
    free = [i for i, b in enumerate(buckets) if not b[1]]
    for i, j in combinations_with_replacement(free, 2):
        if buckets[i][2] or buckets[j][2]:
            operations.append(((i, j), 0, 2, ((2, False, True),)))

    total = [0] * (budget + 1)
    if buckets and not any(b[1] for b in buckets):
        total[0] = 1
    available = [b[0] for b in buckets]

    def layers(start, unused, paid, born):
        for index in range(start, len(operations)):
            inputs, sources, fee, output = operations[index]
            if fee + paid > budget or unused < sources:
                continue
            if any(not available[i] for i in inputs):
                continue
            if len(inputs) == 2 and inputs[0] == inputs[1] and available[inputs[0]] < 2:
                continue
            for i in inputs:
                available[i] -= 1
            old = tuple((v, buckets[i][1], False)
                        for i, v in enumerate(available) if v)
            new = born + output
            cost = paid + fee
            rest = budget - cost
            updated = tuple(sorted(old + new))
            for b, ways in enumerate(count(unused - sources, updated, rest)):
                total[cost + b] += ways
            if rest:
                layers(index, unused - sources, cost, new)
            for i in inputs:
                available[i] += 1

    layers(0, fresh, 0, ())
    return tuple(total)


if __name__ == '__main__':
    result = count(8, (), LIMIT)[7:]
    for t, ways in enumerate(result, 7):
        print(t, ways)
    if result != EXPECTED:
        raise SystemExit('Kernel totals disagree')
    print('total', sum(result))
