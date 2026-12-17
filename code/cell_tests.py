"""Independent direct counts for the preference theorems. Pass path to compiled blocking.cpp."""
import sys, re, subprocess
from random import Random

I = {2: 2, 4: 10, 8: 268, 16: 195472, 32: 104310534400}
base = {2: 1, 8: 248}
rng = Random(9317104)


def profile(n):
    return [[(i % n) ^ r ^ (n - 1 if i >= n else 0)
             for r in range(n)] for i in range(2*n)]


def count(S, n, size):
    if n == size:
        return base[size] if S else I[n]
    m = n // 2
    left = {x for x in S if x < m // size}
    right = {x-m//size for x in S if x >= m // size}
    return I[n]-I[m]**2+count(left, m, size)*count(right, m, size)


def prediction(S, T, n, size):
    return count(S, n, size) + count(T, n, size) - I[n]


def check(profiles):
    data = []
    for i, p in enumerate(profiles):
        data.append(f"{i} {len(p)//2}")
        data.extend(" ".join(map(str,row)) for row in p)
    result = subprocess.run([sys.argv[1]], input="\n".join(data)+"\n", text=True,
                            capture_output=True, check=True)
    rows = result.stdout.splitlines()
    assert len(rows) == len(profiles)
    counts = []
    for i, row in enumerate(rows):
        val = row.split()
        assert int(val[0]) == i
        absent = {(int(x),int(y)) for x,y in re.findall(r"\((\d+),(\d+)\)",row)}
        assert len(absent) + int(val[4]) == (len(profiles[i])//2)**2
        counts.append((int(val[2]), absent))
    return counts


def swap(row):
    row[0], row[1] = row[1], row[0]


def test_top(n):
    prof = []
    expected = []
    for mask in range(1<<n):
        S, T = ({j for j in range(n//2) if (mask >> (a+j)) & 1}
                for a in [0,n//2])
        p = profile(n)
        for a,U in [(0,S),(n,T)]:
            for j in U:
                for r in [0,1]:
                    swap(p[a+2*j+r])
        prof.append(p)
        expected.append(prediction(S,T,n,2))
    assert expected == [x[0] for x in check(prof)]
    print("top two",n,"affected pair patterns checked",len(prof))


def restrict(p,x,y):
    return [[j%8 for j in p[16*a+8*b+i] if j//8==c]
            for a,b,c in ((0,x,y),(1,y,x)) for i in range(8)]


def test_cells():
    prof, meta = [], []
    for z in range(16+60):
        mask = z if z < 16 else rng.randrange(1,16)
        S, T = ({j for j in range(2) if (mask >> (a+j)) & 1}
                for a in (0,2))
        p = profile(16)
        for k in range(4):
            if mask >> k & 1:
                if z < 16:
                    swap(p[8*k])
                else:
                    for i in rng.sample(range(8), rng.randrange(1,9)):
                        row = p[8*k+i]
                        trial = row[:8]
                        while trial == row[:8]:
                            rng.shuffle(trial)
                        row[:8] = trial
        prof.append(p)
        prof.extend(restrict(p,x,y) for x in range(2) for y in range(2))
        meta.append((z,mask,prediction(S,T,16,8)))
    out = check(prof)
    for z, mask, bound in meta:
        value,missing = out[5*z]
        union = set()
        for r in range(4):
            x,y = divmod(r,2)
            for i,j in out[5*z+1+r][1]:
                union.add((8*x+i,8*y+j))
        assert union == missing and bool(missing) == bool(mask)
        assert value <= bound and (z >= 16 or value == bound)
    print("first eight",16,"all 16 attaining examples and 60 seeded edits passed")
    for n in (16,32):
        p = n//8
        print("order",n,"maxima by number of changed cells",
              *(prediction(set(range(min(c,p))),set(range(max(0,c-p))),n,8)
                for c in range(2*p+1)))


if __name__ == "__main__":
    test_top(4)
    test_top(8)
    test_cells()

