# Programs for "The Cost of a Missing Stable Pair"

Theorem, lemma and section numbers are those of the paper (theorem-like statements share one counter). No data are
read and no package or solver is needed. Assertions must be enabled (do not use `python -O` or `-DNDEBUG`): the
programs stop if a checked statement fails. Each program prints its output; the saved output is the file in
`results/` named in the tables. Every program was run twice with the same output (up to the run-time columns of the
C++ and C# searches). Run times are wall times of one run on a Windows desktop computer.

## Python programs (Python 3.11, standard library only, except `bound/conditions.py`, which needs mpmath)

Run from the top folder, for example `python3 -I code/xor_family.py` (on Windows `py -3 -I code\xor_family.py`).
`sm.py` (stable matchings by backtracking from the definition) and `unilateral.py` are modules used by the others.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `witnesses.py` | 3 s | `witnesses.out` | the Irving-Leather profile at order eight (268 stable matchings, all 64 pairs stable) and the profile of Proposition 9 (248, pairs (6,1) and (7,0) missing), by testing all 40,320 bijections |
| `additional.py` | 4 s | `additional.out` | the same profiles and the one-list example of Section 4: the stable matchings of each changed profile are the old ones without the pair (0,0), respectively (6,1) |
| `ideals.py` | 2 s | `ideals.out` | the counts J(W_k) = 1, 16, 49, 100, 133, 184, 217, 268 (Section 7), the counts for each set of middle swaps (eq. 4) and the 20 ideals lost in Proposition 9 |
| `compare.py`, `check_tables.py` | 1 s | - | the saved tables of `all.cpp` and `verify.cpp` agree at every cost and equal Table 4; maximum 248 through cost 55, 268 at cost 56 |
| `order4.py` | 1 s | `order4.out` | all histories on four men: H_4 = 8, M_4 = 10 (Section 3) |
| `xor_family.py` | 3 min | `xor_family.out` | Lemma 8 (frequencies) and Proposition 9 (I_n - D_n, two missing pairs) at n = 2, 4, 8, 16, from the definition of stability |
| `full250.py` | 3 min | `full250.out` | Section 4.5: the full-support profiles with 250 (n = 8) and 190,648 (n = 16) stable matchings, all pairs stable |
| `onelist_check.py` | 6 min | `onelist_check.out` | Corollary 28 for all 23 changed lists of man 0 at order four and all 40,319 at order eight |
| `window_base.py` | 1 min | `window_base.out` | the base of Theorem 3 (Appendix B): frequencies, first lower blockers, first moves at n = 2, 4, 8, 16 and the exact base inequalities of Lemma 27 |
| `window_check.py` | 25 min | `window_check.out` | the same numbers at n = 4, 8, 16 from the definitions of admissible and open matchings, Lemma 25 (open count), 2P_n - I_n = R_n and the inequalities of Section 9 at n = 8, 16 |
| `width_check.py` | 1 s | `width_check.out` | the exact arithmetic of Corollary 31 |
| `width16.py` | 1 min | `width16.out` | C(5) = 8, C(6) = 16, C(7) = 27 and the bound 180,481 of Proposition 32 |
| `separated_check.py` | 2 min | `separated_check.out` | random tests of Theorem 49 at orders four and eight |
| `bound/verify.py` | 30 s | `bound_verify.out` | Theorem 2 and Corollary 47: exact checks of all finite comparisons of Section 13 for the tables `bound/universal.txt` and `bound/sixteen.txt`; M(16) <= 905,426; 192,545 with at most 123 stable pairs |
| `bound/conditions.py` | 2 min | `bound_conditions.out` | `python3 -I code/bound/conditions.py code/bound`: the same finite comparisons for both tables, written separately (interval arithmetic for exp and log, mpmath); 905,426, 192,545 and 197,395 at 124 pairs; 0 failures |
| `bound/independent.py` | 20 s | `bound_independent.out` | the same comparisons for the universal table, written separately with interval arithmetic |
| `bound/check_four.py` | 1 s | `bound_check_four.out` | all intervening cycles in the four-label configuration of Lemma 43 |
| `check_ends.py` | 1 s | - | `python3 -I code/check_ends.py results/msvc/ends.out`: the saved output of `ends.cpp` gives the seven table bounds of Theorem 52 |

## C++ programs

They use `<bits/stdc++.h>` and GCC built-ins. With g++: `g++ -std=c++20 -O3 code/all.cpp -o all && ./all`.
With Microsoft C++ (Visual Studio 2022 Build Tools): `code\build.bat all`, which compiles with `/FIcompat.h` and the
header `code/bits/stdc++.h` (both only map GCC names to standard ones), then run `code\all.exe`.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `all.cpp` | 7 min | `all_cpp.out` | Algorithm 1 with the rule of Lemma 15: keys, records, transitions and the bound U_t for t = 0, ..., 56 (Lemma 18) |
| `verify.cpp` | 1 min | `verify_cpp.out`, `verify_cpp.log` (standard error) | the same table with the rule of Appendix A |
| `check_layers.cpp` | 3 min | `check_layers.out` | the layer generator of `all.cpp` against all 1,617,728 labeled layers (Lemma 16) |
| `split16.cpp` | 17 min | `split16.out` | Lemma 51 (weighted comparison); last line `weighted bound verified` |
| `ends.cpp` | 1 min | `ends.out` | the table in the proof of Theorem 52 |
| `gap.cpp` | 4 min | `gap.out` | the table in the proof of Theorem 54; `interior positions verified` |

## C# program

`csharp/UpperBound.cs` (with `UpperBound.csproj`, .NET 9) computes the order-eight table by a separate method: all
labeled layers, one representative per multiset of group histograms, the rule of Lemma 15. In `code/csharp`:
`dotnet run -c Release -- 8 0` (about 5 min); output `results/upperbound_cs.out`. The option `no342` omits the special
three-man test and gives the same bounds.

## Notes

- The numbers of records and transitions depend on the order in which records are compared; only the bounds are
  compared between programs.
- `all.cpp` and `verify.cpp` share the reduction, the local tests and the cut identity of the paper; the C# program
  shares the reduction. The direct counts in the Python programs use none of these.
- `results/replay_transcript.txt` is a transcript of an earlier complete run of the order-eight programs with g++ on Linux.
