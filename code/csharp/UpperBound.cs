// Upper bound on the number of ideals J(W) over genuine histories, for each cost t,
// by a layer dynamic program written separately from all.cpp and verify.cpp.
// Usage: ub <n> <mode> [threads] [opts...]
//   mode 0: replacement rule of the paper (loss weights from tail bounds 2 and 1)
//   mode 1: weak rule: same key, V_P >= V_Q and a_P(S) >= a_Q(S) on every stored
//           row of size >= 5 (needs no tail bound at all)
//   opts: no342   drop the three-man rule (diagnostic only)
//         storeall store rows up to size min(n,4) even when larger than n-2 (small n)
//         nocap    drop all capacity tests (diagnostic only)
//         orbits   only count layer orbits over all layouts and exit
using System;
using System.Collections.Generic;
using System.Collections.Concurrent;
using System.Linq;
using System.Numerics;
using System.Text;
using System.Threading;
using System.Threading.Tasks;

sealed class Trans
{
    public int[] Ev;       // event masks, current coordinates
    public int Fr;         // cost of the layer = men in new blocks
    public int NewLayout;  // starts | front<<8 in new coordinates
    public int[] PermMask; // old mask -> new mask
    public int FrontNew;   // mask of the new blocks in new coordinates
}

sealed class Rec
{
    public long V;
    public int[] Big; // packed (mask<<24)|count, sorted by mask, rows of size >= 5
}

static class Ub
{
    static int N, Mode, StoreMax, MaxCost, Full;
    static bool Use342 = true, UseCap = true;
    static readonly int[] TailBound = { 0, 0, 1, 2, 9 };
    static readonly ConcurrentDictionary<int, Trans[]> TransCache = new ConcurrentDictionary<int, Trans[]>();
    static ConcurrentDictionary<string, List<Rec>>[] Tables;
    static long Attempts;
    static long Labeled;

    static int Pc(int x) { return BitOperations.PopCount((uint)x); }

    static Trans[] Gen(int layout)
    {
        int starts = layout & 255, front = layout >> 8;
        int frontMask = (1 << front) - 1;
        int[] grp = new int[N];
        int g = -1;
        for (int i = 0; i < N; i++) { if (((starts >> i) & 1) != 0) g++; grp[i] = g; }
        int ng = g + 1;
        var sigs = new Dictionary<string, int[]>();
        var cur = new List<int>();
        long Code(int s) { long c = 0; for (int i = 0; i < N; i++) if (((s >> i) & 1) != 0) c += 1L << (4 * grp[i]); return c; }
        void Rec(int used, int minMask)
        {
            if (cur.Count > 0) Interlocked.Increment(ref Labeled);
            if (cur.Count > 0)
            {
                var codes = cur.Select(Code).OrderBy(x => x).ToArray();
                string sig = string.Join(",", codes);
                if (!sigs.ContainsKey(sig)) sigs[sig] = cur.ToArray();
            }
            for (int s = minMask + 1; s <= Full; s++)
            {
                if ((s & used) != 0 || Pc(s) < 2 || (s & frontMask) == 0) continue;
                cur.Add(s); Rec(used | s, s); cur.RemoveAt(cur.Count - 1);
            }
        }
        Rec(0, 0);
        var res = new List<Trans>();
        foreach (var ev0 in sigs.Values)
        {
            var ev = ev0.OrderBy(e => Code(e)).ThenBy(e => e).ToArray();
            int[] pm = new int[N];
            int pos = 0, newStarts = 0, used = 0;
            foreach (int e in ev)
            {
                newStarts |= 1 << pos;
                for (int i = 0; i < N; i++) if (((e >> i) & 1) != 0) pm[i] = pos++;
                used |= e;
            }
            int fr = pos;
            for (int gg = 0; gg < ng; gg++)
            {
                bool any = false;
                for (int i = 0; i < N; i++)
                    if (grp[i] == gg && ((used >> i) & 1) == 0)
                    {
                        if (!any) { newStarts |= 1 << pos; any = true; }
                        pm[i] = pos++;
                    }
            }
            if (pos != N) throw new Exception("perm");
            int[] permMask = new int[Full + 1];
            for (int m = 1; m <= Full; m++)
            {
                int low = BitOperations.TrailingZeroCount(m);
                permMask[m] = permMask[m & (m - 1)] | (1 << pm[low]);
            }
            res.Add(new Trans { Ev = ev, Fr = fr, NewLayout = newStarts | (fr << 8), PermMask = permMask, FrontNew = (1 << fr) - 1 });
        }
        return res.ToArray();
    }

    // Does P replace Q (same key assumed)?
    static bool Dominates(Rec P, Rec Q)
    {
        long slack = P.V - Q.V;
        if (slack < 0) return false;
        int i = 0;
        long loss = 0;
        foreach (int q in Q.Big)
        {
            int m = (int)((uint)q >> 24), aq = q & 0xFFFFFF;
            while (i < P.Big.Length && (int)((uint)P.Big[i] >> 24) < m) i++;
            int ap = (i < P.Big.Length && (int)((uint)P.Big[i] >> 24) == m) ? (P.Big[i] & 0xFFFFFF) : 0;
            if (aq > ap)
            {
                if (Mode == 1) return false;
                loss += (long)TailBound[N - Pc(m)] * (aq - ap);
                if (loss > slack) return false;
            }
        }
        return true;
    }

    static void Insert(int u, string key, Rec r)
    {
        var list = Tables[u].GetOrAdd(key, _ => new List<Rec>());
        lock (list)
        {
            for (int i = list.Count - 1; i >= 0; i--)
            {
                if (Dominates(list[i], r)) return;
                if (Dominates(r, list[i])) { list[i] = list[list.Count - 1]; list.RemoveAt(list.Count - 1); }
            }
            list.Add(r);
        }
    }

    sealed class Scratch
    {
        public int[] Cnt = new int[256], Cst = new int[256], Touched = new int[256], Opt = new int[8];
        public int NT;
    }

    // returns false if the transition is rejected
    static bool Row(Trans tr, int S, int a, int c, bool small, Scratch sc, ref long V)
    {
        int p = Pc(S), req = S, d = 0, k = 0;
        foreach (int e in tr.Ev)
        {
            if ((e & S) != 0) { req |= e; if ((e & ~S) == 0) d += Pc(e); }
            else sc.Opt[k++] = e;
        }
        if (small && p <= 4 && UseCap)
        {
            if (c + d > p * (p - 1)) return false;
            if (Use342 && p == 3 && c == 4 && d == 2) return false;
        }
        V += (long)a * ((1 << k) - 1);
        if (Pc(req) > StoreMax) return true;
        for (int r = 0; r < (1 << k); r++)
        {
            int U = req;
            for (int h = 0; h < k; h++) if (((r >> h) & 1) != 0) U |= sc.Opt[h];
            int sz = Pc(U);
            if (sz > StoreMax) continue;
            int w = tr.PermMask[U];
            int nc = -1;
            if (sz <= 4)
            {
                nc = c + Pc(w & tr.FrontNew); // small S guaranteed since S subset of U
                if (UseCap && nc > sz * (sz - 1)) return false;
            }
            if (sc.Cnt[w] == 0) sc.Touched[sc.NT++] = w;
            sc.Cnt[w] += a;
            if (nc > sc.Cst[w]) sc.Cst[w] = nc;
        }
        return true;
    }

    static void Expand(int t, string key, Rec rec, Scratch sc, ref long att)
    {
        int layout = key[0];
        var trs = TransCache.GetOrAdd(layout, Gen);
        var sb = new StringBuilder();
        foreach (var tr in trs)
        {
            int u = t + tr.Fr;
            if (u > MaxCost) continue;
            att++;
            long V = rec.V;
            bool good = true;
            sc.NT = 0;
            for (int j = 1; good && j < key.Length; j += 3)
                good = Row(tr, key[j], key[j + 1], key[j + 2], true, sc, ref V);
            if (good)
                foreach (int q in rec.Big)
                {
                    good = Row(tr, (int)((uint)q >> 24), q & 0xFFFFFF, 0, false, sc, ref V);
                    if (!good) break;
                }
            if (good)
            {
                Array.Sort(sc.Touched, 0, sc.NT);
                sb.Clear();
                sb.Append((char)tr.NewLayout);
                int nbig = 0;
                for (int j = 0; j < sc.NT; j++)
                {
                    int w = sc.Touched[j];
                    if (Pc(w) <= 4)
                    {
                        if (sc.Cnt[w] >= 65536) throw new Exception("count overflow");
                        sb.Append((char)w); sb.Append((char)sc.Cnt[w]); sb.Append((char)sc.Cst[w]);
                    }
                    else nbig++;
                }
                int[] big = new int[nbig];
                int bi = 0;
                for (int j = 0; j < sc.NT; j++)
                {
                    int w = sc.Touched[j];
                    if (Pc(w) > 4)
                    {
                        if (sc.Cnt[w] >= (1 << 24)) throw new Exception("big overflow");
                        big[bi++] = (w << 24) | sc.Cnt[w];
                    }
                }
                Insert(u, sb.ToString(), new Rec { V = V, Big = big });
            }
            for (int j = 0; j < sc.NT; j++) { int w = sc.Touched[j]; sc.Cnt[w] = 0; sc.Cst[w] = 0; }
            sc.NT = 0;
        }
    }

    static int Main(string[] args)
    {
        N = int.Parse(args[0]);
        Mode = int.Parse(args[1]);
        int threads = args.Length > 2 ? int.Parse(args[2]) : 1;
        var opts = new HashSet<string>(args.Skip(3));
        Use342 = !opts.Contains("no342");
        UseCap = !opts.Contains("nocap");
        Full = (1 << N) - 1;
        MaxCost = N * (N - 1);
        StoreMax = N - 2;
        if (opts.Contains("storeall")) StoreMax = Math.Max(N - 2, Math.Min(N, 4));
        if (opts.Contains("orbits"))
        {
            // all compositions of N and all nonempty initial segments of groups as marking
            long cases = 0, orbits = 0;
            for (int starts = 1; starts <= Full; starts += 2)
            {
                for (int front = 1; front <= N; front++)
                {
                    if (front < N && ((starts >> front) & 1) == 0) continue;
                    cases++;
                    orbits += Gen(starts | (front << 8)).Length;
                }
            }
            Console.WriteLine("cases " + cases + " labeled " + Labeled + " orbits " + orbits);
            return 0;
        }
        Tables = new ConcurrentDictionary<string, List<Rec>>[MaxCost + 1];
        for (int t = 0; t <= MaxCost; t++) Tables[t] = new ConcurrentDictionary<string, List<Rec>>();
        // root: one group of N men, all marked; empty filter row (mask 0, count 1, cost 0)
        string root = new string(new char[] { (char)(1 | (N << 8)), (char)0, (char)1, (char)0 });
        Insert(0, root, new Rec { V = 1, Big = new int[0] });
        Console.WriteLine("n=" + N + " mode=" + Mode + " storeMax=" + StoreMax + " use342=" + Use342 + " cap=" + UseCap);
        Console.WriteLine("cost keys records attempts max");
        long best = 0;
        var sw = System.Diagnostics.Stopwatch.StartNew();
        for (int t = 0; t <= MaxCost; t++)
        {
            var items = new List<KeyValuePair<string, Rec>>();
            foreach (var kv in Tables[t]) foreach (var r in kv.Value) items.Add(new KeyValuePair<string, Rec>(kv.Key, r));
            long mx = 0;
            foreach (var it in items) mx = Math.Max(mx, it.Value.V);
            int keys = Tables[t].Count;
            int nrec = items.Count;
            Attempts = 0;
            var po = new ParallelOptions { MaxDegreeOfParallelism = threads };
            if (items.Count > 0) Parallel.ForEach(System.Collections.Concurrent.Partitioner.Create(0, items.Count, Math.Max(1, items.Count / (threads * 64) + 1)), po,
                () => new Tuple<Scratch, long[]>(new Scratch(), new long[1]),
                (range, state, local) =>
                {
                    for (int i = range.Item1; i < range.Item2; i++)
                        Expand(t, items[i].Key, items[i].Value, local.Item1, ref local.Item2[0]);
                    return local;
                },
                local => Interlocked.Add(ref Attempts, local.Item2[0]));
            Tables[t] = null;
            items = null;
            best = Math.Max(best, mx);
            Console.WriteLine(t + " " + keys + " " + nrec + " " + Attempts + " " + mx + "   sec=" + (sw.ElapsedMilliseconds / 1000.0).ToString("F1"));
        }
        Console.WriteLine("maximum " + best);
        return 0;
    }
}
