# Programs for "The Cost of a Missing Stable Pair"

Theorem, lemma and section numbers are those of the paper (theorem-like statements share one counter). No data are
read, except the certificate tables of the folders `sixteen` and `fifteen`, and no package or solver is needed. Assertions must be enabled (do not use `python -O` or `-DNDEBUG`): the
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
| `onelist_check.py` | 6 min | `onelist_check.out` | Corollary 29 for all 23 changed lists of man 0 at order four and all 40,319 at order eight |
| `window_base.py` | 1 min | `window_base.out` | the base of Theorem 3 (Appendix B): frequencies, first lower blockers, first moves at n = 2, 4, 8, 16 and the exact base inequalities of Lemma 28 |
| `window_check.py` | 25 min | `window_check.out` | the same numbers at n = 4, 8, 16 from the definitions of admissible and open matchings, Lemma 26 (open count), 2P_n - I_n = R_n and the inequalities of Section 9 at n = 8, 16 |
| `width_check.py` | 1 s | `width_check.out` | the exact arithmetic of Corollary 32 |
| `width16.py` | 1 min | `width16.out` | C(5) = 8, C(6) = 16, C(7) = 27 and the bound 180,481 of Proposition 37 |
| `separated_check.py` | 2 min | `separated_check.out` | random tests of Theorem 54 at orders four and eight |
| `bound/verify.py` | 30 s | `bound_verify.out` | Theorem 2 and Corollary 52: exact checks of all finite comparisons of Section 13 for the tables `bound/universal.txt` and `bound/sixteen.txt`; the value 905,426 that this method gives at n = 16 (the stronger bound 558,441 of Theorem 33 is checked in `sixteen`); 192,545 with at most 123 stable pairs |
| `bound/conditions.py` | 2 min | `bound_conditions.out` | `python3 -I code/bound/conditions.py code/bound`: the same finite comparisons for both tables, written separately (interval arithmetic for exp and log, mpmath); 905,426, 192,545 and 197,395 at 124 pairs; 0 failures |
| `bound/independent.py` | 20 s | `bound_independent.out` | the same comparisons for the universal table, written separately with interval arithmetic |
| `bound/check_four.py` | 1 s | `bound_check_four.out` | all intervening cycles in the four-label configuration of Lemma 48 |
| `check_ends.py` | 1 s | - | `python3 -I code/check_ends.py results/msvc/ends.out`: the saved output of `ends.cpp` gives the seven table bounds of Theorem 57 |

## C++ programs

They use `<bits/stdc++.h>` and GCC built-ins. With g++: `g++ -std=c++20 -O3 code/all.cpp -o all && ./all`.
With Microsoft C++ (Visual Studio 2022 Build Tools): `code\build.bat all`, which compiles with `/FIcompat.h` and the
header `code/bits/stdc++.h` (both only map GCC names to standard ones), then run `code\all.exe`.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `all.cpp` | 7 min | `all_cpp.out` | Algorithm 1 with the rule of Lemma 15: keys, records, transitions and the bound U_t for t = 0, ..., 56 (Lemma 18) |
| `verify.cpp` | 1 min | `verify_cpp.out`, `verify_cpp.log` (standard error) | the same table with the rule of Appendix A |
| `check_layers.cpp` | 3 min | `check_layers.out` | the layer generator of `all.cpp` against all 1,617,728 labeled layers (Lemma 16) |
| `split16.cpp` | 17 min | `split16.out` | Lemma 56 (weighted comparison); last line `weighted bound verified` |
| `ends.cpp` | 1 min | `ends.out` | the table in the proof of Theorem 57 |
| `high.cpp` | 6 min | `high.out` | Theorem 21: from the tables of `split16.cpp` (included), all words of cost 56 with more than 248 ideals: 1,807 words (250: 1,483; 252: 96; 254: 216; 268: 12), of which 87 are genuine (250: 51; 254: 24; 268: 12); last line `high-count classification verified`. Run with g++ and with Microsoft C++; the outputs agree |
| `spectrum_check.cpp` | 41 + 51 min | `spectrum_check_0.out`, `spectrum_check_1.out` | Theorem 21, separate check written without the tables of the other programs: `spectrum_check 249 0 2` and `spectrum_check 249 1 2` search the two halves of the 1,134 keys at cost 56 whose bound is at least 249 and find 51 + 24 + 12 genuine words with 250, 254 and 268 ideals. It uses Microsoft intrinsics; build with `cl /nologo /std:c++20 /O2 /EHsc spectrum_check.cpp /link /STACK:268435456` |
| `gap.cpp` | 4 min | `gap.out` | the table in the proof of Theorem 59; `interior positions verified` |

## Upper bounds at fifteen and sixteen couples (Theorem 33, Corollary 34, Appendix E)

Two folders, each with one C++ program for the charges of the larger antichains and Python programs for the pair and
triple caps. The C++ programs read their certificate tables from the folder `prices` next to them, so they are run
from their own folder. They use only the standard library and GCC built-ins (mapped by `code/compat.h`) and were built
and run with Microsoft C++ (Visual Studio 2022 Build Tools) on Windows: `code\sixteen\build.bat`, then
`verify_sixteen.exe` in `code\sixteen`; `code\fifteen\build.bat`, then `verify_fifteen.exe n` in `code\fifteen`
for n = 8, ..., 16. The build line is
`cl /nologo /std:c++17 /O2 /EHsc /bigobj /FI..\compat.h /I.. verify_sixteen.cpp /link /STACK:268435456`.
The Python programs use exact integer and rational arithmetic: `py -3 -I code\sixteen\bounds\results.py` and
`py -3 -I code\fifteen\bounds\counts.py` (each adds its own folder to the module path, so `-I` is enough).

| Program | Time | Output | What it gives |
|---|---|---|---|
| `sixteen/verify_sixteen.cpp` | 4 min | `sixteen_charges.out` | conditions (R1)-(R3) of Proposition 92 for the certificates `prices/w6.txt`, `w7.txt`, `w8.txt` with the group charges `groups6-8.txt` (lines `verified 16 w ...`); the coverage counts of Appendix E.9 (154,940 five-label words, 913 summaries, 417,241 unions, 87,682,697 words and 197,889,000 split branches at ten labels). Only the width-eight certificate is used in the paper. It also checks the tables `reduced6-8.txt` with `links6-8.txt` (the second group of `verified` lines), which the paper does not use. |
| `sixteen/bounds/results.py` | 15 s | `sixteen_results.out`, `sixteen_rotation_bounds.csv` | the checks on three and four men of Lemma 86 (`small.py`), the pair caps (`paircap.py`, with `counts.py`, `edge.py`, `reserve.py`), the triple caps from the witnesses in `cross.json` (`cross.py`), and the maximum 558,441 at m = 120 with pair and triple caps 3,154 and 30,406 (line `maximum ...`); the csv file lists the caps for every number of events. The pair and triple caps at width six are used for Theorem 35 (and recomputed by `sixcuts/width_six.py`); the other columns of the output (the bounds at widths six and seven, six-element antichains) are not used in the paper. |
| `fifteen/verify_fifteen.cpp` | 6 min for n = 8, ..., 16 | `fifteen_charges.out` | conditions (R1)-(R3) without group charges for the certificates `prices/n8w4.txt`, ..., `n15w7.txt` (the ratios lambda_n of Table 8; the largest search, 86,477,213 words, is at n = 15). The rows for n = 16 (`n16w5.txt` to `n16w8.txt`) are not used in the paper. |
| `fifteen/bounds/counts.py` | 1 min | `fifteen_counts.out` | the caps of Table 8 (line `population caps`: 1, 2, 3, 10, 18, 61, 121, 390, 817, 2,391, 5,402, 14,432, 30,295, 86,901, 189,234), the products of Corollary 34 (line `split products`), the slopes omega and the rates of Appendix E.7; `small.py` enumerates the histories on at most five men. The rows for n = 16 (lines `maxima U,V`, `joint max`, `sixteen widths`) are not used in the paper. |

The C++ outputs in `results/` were produced with Microsoft C++ on Windows and were reproduced with the same output
by a second build and run; the Python outputs were reproduced twice.

## Histories of width at most six (Theorem 35, Appendix E.11)

Folder `sixcuts`. Build with `code\sixcuts\build.bat` (Microsoft C++, same build line as above with
`verify_sixcuts.cpp`), then run `..\verify_sixcuts.exe` inside `code\sixcuts\main`, which holds the tables of the
certificate (`charges.txt`, `groups.txt`, `credits.txt`, `gates.txt`, `lambda.txt`, and `stats`, the line printed by
`refined.py`). Python: `py -3 -I ..\refined.py` inside `main`; the others from any folder.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `sixcuts/verify_sixcuts.cpp` | 4 min | `sixcuts_charges.out` | Proposition 93: the charges with credits for antichains contained in an antichain of six events (`direct tests passed`, largest charge of a triple after credit 5,552,293,829 <= 5,552,294,327), with the coverage counts of Appendix E.9 |
| `sixcuts/refined.py` | 12 s | `sixcuts_refined.out` | Proposition 107: the prices on gate antichains; prints the seven integers of `main/stats` (999,999,429; -40,053,051,187; 5,552,294,327; 0; 0; 2,272,900,443; 0) |
| `sixcuts/small.py` | 1 s | `sixcuts_small.out` | Lemma 100: no three events on three men and no chain of six events on four men |
| `sixcuts/five.py` | 1 s | `sixcuts_five.out` | Lemma 100: at most two doubles (gates that change both marks) on two mark slots and one spare (first line; the two lines on six men are not used) |
| `sixcuts/two.py` | 1 s | `sixcuts_two.out` | Lemma 100: weight at most six on two mark slots and one spare |
| `sixcuts/local.py` | 3 s | `sixcuts_local.out` | Lemma 105: the two bounds on five tracks |
| `sixcuts/width_six.py` | 5 s | `sixcuts_width_six.out` | the arithmetic of Theorem 35: 268,205 overall, 195,341 with at most 94 events, and the case of width at most five, from the caps of `sixteen/bounds` at width six and `main/stats` |
| `sixcuts/examples/verify.py` | 7 s | `sixcuts_examples.out` | run inside `sixcuts/examples`: the two histories of width six with 118 and 120 swaps (`full118.word`, `full120.word`), their antichain counts, and all 77,120 and 64,624 stable matchings of the profiles `preferences118.csv`, `preferences120.csv` (each ideal gives a distinct stable matching) |

## Ordered omissions and deficits (Theorems 61, 63, Corollary 62, Proposition 36, Appendix D)

These programs are in `code` itself and are built with `code\build.bat <name>` (Microsoft C++, `/std:c++20 /J`).
Their outputs in `results/` are from runs with Microsoft C++ on Windows and agree with outputs of a g++ build;
`squares.out` also contains the progress lines that the program writes to standard error.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `flexend.cpp` | 18 min | `flexend.out` | the bounds by length and number of omitted swaps behind Table 7 (last line `ordered omissions with transfers verified`) |
| `scan_transfer.py` | 1 s | `scan_transfer.out` | `python3 -I code/scan_transfer.py results/flexend.out`: reads every column and computes the rows of the table in Appendix D.4 and the bounds of Table 7 (193,212, 187,452, 187,849, 183,089 and 177,533) |
| `audit_flex.cpp` | 2 min | `audit_flex.out` | the local tables of `flexend.cpp`, recomputed separately (445,506,500 projections) |
| `squares.cpp`, `zero.cpp`, `windows.cpp` | 7, 7 and 17 min | `squares.out`, `zero.out`, `windows.out` | Proposition 74 (one omitted swap) |
| `five_windows.py` | 1 s | `five_windows.out` | Lemma 73 |
| `runs.cpp` | 27 min | `runs.out` | Theorem 63: the bound 187,561 when a comparison is an equality |
| `run_audit.cpp` | 3 min | `run_audit.out` | the local tables of `runs.cpp`, recomputed from the single transfers |
| `two_transfers.py`, `run_example.py` | 1 s | `two_transfers.out`, `run_example.out` | Examples 64 and 65 (928 ideals each) |
| `thin.py` | 1 s | `thin.out` | Proposition 36 for d = 1: y_4 = 6, y_8 = 168, y_16 = 123,072 by enumeration with all maximal antichains, the recurrence up to n = 4096 and the limit interval |
| `deficits.py` | 2 s | `deficits.out` | the histories of Proposition 36 for one choice of the pairings: partners up to n = 128, swaps, ideals and all maximal antichains up to n = 16 |

## The three profiles of Theorem 21

| Program | Time | Output | What it gives |
|---|---|---|---|
| `verify_profiles.py` | 1 s | `spectrum8_profiles.out` | `python3 -I code/verify_profiles.py code/spectrum8_words.txt OUT`: for the three histories in `spectrum8_words.txt` (268, 254, 250), genuineness, the number of ideals, the profile of Proposition 6 and its stable matchings counted over all 8! bijections, with 64 stable pairs each |

## Lower bounds of Table 5

| Program | Time | Output | What it gives |
|---|---|---|---|
| `count_stable.py` | 10 s | `lower_bounds_count.out` | `python3 -I code/count_stable.py FILE`: counts the stable matchings of a complete strict instance by traversal of the lattice with a blocking-pair test, by the ideals of the rotation poset and (with `--brute`) by direct backtracking; used for the five recounted lower bounds of Table 5 |

The preference lists are not part of this repository. They are in the public repository elder-plinius/V3R1T4S, in the pull requests
1288 (head commit 64be1639b648d1d3ee0d59d255d37fcda0ba70d0, n = 10, 1,008), 1500 (4a6c364b27afdc9508c1202c58bedaf0e9a6ede1, n = 11, 1,883),
190 (ae601d1df7f1db6b24f02173fa9e9575e3898471, n = 13, 9,836), 156 (c15384f845fb532b590ae3b29bc257d499141310, n = 14, 24,992) and
151 (4522db923ecf3df79d71302a2b4a6efb0e3c79fc, n = 15, 30,362), each in the file `object/object.prefs` or `object/instance_n*.txt`
of its entry folder under `known-knowns/stable-marriage-max-stable-matchings`. The input format is n lines of men's lists, then
n lines of women's lists, 1-based, most preferred first; `#` starts a comment.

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
