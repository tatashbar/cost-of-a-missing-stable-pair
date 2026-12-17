# Programs for "The Cost of a Missing Stable Pair"

Theorem, lemma and section numbers are those of the paper (theorem-like statements share one counter). No data are
read, except the certificate tables of the folders `fifteen`, `sixcuts`, `sevencuts` and `eightcuts` and the witnesses `sixteen/bounds/cross.json`, and no package or solver is needed. Assertions must be enabled (do not use `python -O` or `-DNDEBUG`): the
programs stop if a checked statement fails. Each program prints its output; the saved output is the file in
`results/` named in the tables. Every program was run twice with the same output (up to the run-time columns of the
C++ and C# searches). Run times are wall times of one run on a Windows desktop computer.

## Python programs (Python 3.11, standard library only)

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
| `onelist_check.py` | 6 min | `onelist_check.out` | Corollary 30 for all 23 changed lists of man 0 at order four and all 40,319 at order eight |
| `window_base.py` | 1 min | `window_base.out` | the base of Theorem 3 (Appendix B): frequencies, first lower blockers, first moves at n = 2, 4, 8, 16 and the exact base inequalities of Lemma 29 |
| `window_check.py` | 25 min | `window_check.out` | the same numbers at n = 4, 8, 16 from the definitions of admissible and open matchings, Lemma 27 (open count), 2P_n - I_n = R_n and the inequalities of Section 9 at n = 8, 16 |
| `width_check.py` | 1 s | `width_check.out` | the exact arithmetic of Corollary 50 |
| `width16.py` | 1 min | `width16.out` | C(5) = 8, C(6) = 16, C(7) = 27 and the bound 180,481 of Proposition 58 |
| `separated_check.py` | 2 min | `separated_check.out` | random tests of Theorem 73 at orders four and eight |
| `bound/verify.py` | 2.5 min | `bound_verify.out` | Theorem 2: exact rational checks of all finite comparisons of Section 13 for the table `bound/weights.txt` (282 weights; 277,066 parent and 554,132 singleton comparisons, W(infinity) = 43568033752105859/47000000000000000), with the link inequalities of Proposition 67 from `bound/linkcheck.py` (all 21 pairs of output types) |
| `bound/few16.py` | 1 s | `bound_few16.out` | Corollary 71: at sixteen couples at most 192,099 stable matchings with at most 142 stable pairs (129,786 with at most 123; 195,834 at 143) |
| `bound/histories.py` | 1 min | `bound_histories.out` | tests of the lemmas of Section 13 on all histories through four couples, random and Irving-Leather histories (illustration only) |
| `bound/fixed.py` | 8 s | `bound_fixed.out` | the limit 2.5268650 of the conditions of Section 13 with their thresholds (`fixed-rows.txt`) |
| `bound/limit.py` | 6 s | `bound_limit.out` | the limit 2.503894 of the selected conditions (1,288 nonnegative multipliers, `multipliers.txt`) |
| `round_check.py` | 1 s | `round_check.out` | Theorem 38: the window bounds, the period inequalities and I_n - L_n for n <= 256, and the numbers in the proof of Theorem 40 |
| `support.py` | 3 s | `support.out` | Theorem 44 at orders three and four (46,656 and 331,776 cases; illustration only) |
| `check_ends.py` | 1 s | - | `python3 -I code/check_ends.py results/msvc/ends.out`: the saved output of `ends.cpp` gives the seven table bounds of Theorem 76 |

## C++ programs

They use `<bits/stdc++.h>` and GCC built-ins. With g++: `g++ -std=c++20 -O3 code/all.cpp -o all && ./all`.
With Microsoft C++ (Visual Studio 2022 Build Tools): `code\build.bat all`, which compiles with `/FIcompat.h` and the
header `code/bits/stdc++.h` (both only map GCC names to standard ones), then run `code\all.exe`.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `all.cpp` | 7 min | `all_cpp.out` | Algorithm 1 with the rule of Lemma 15: keys, records, transitions and the bound U_t for t = 0, ..., 56 (Lemma 18) |
| `verify.cpp` | 1 min | `verify_cpp.out`, `verify_cpp.log` (standard error) | the same table with the rule of Appendix A |
| `check_layers.cpp` | 3 min | `check_layers.out` | the layer generator of `all.cpp` against all 1,617,728 labeled layers (Lemma 16) |
| `split16.cpp` | 17 min | `split16.out` | Lemma 75 (weighted comparison); last line `weighted bound verified` |
| `ends.cpp` | 1 min | `ends.out` | the table in the proof of Theorem 76 |
| `high.cpp` | 6 min | `high.out` | Theorem 21: from the tables of `split16.cpp` (included), all words of cost 56 with more than 248 ideals: 1,807 words (250: 1,483; 252: 96; 254: 216; 268: 12), of which 87 are genuine (250: 51; 254: 24; 268: 12); last line `high-count classification verified`; the columns `ordinary` and `dominated` give Lemma 165 (an ordinary tree with equality for 27 + 24 + 12 genuine words, and for the other 24 words with 250 ideals a dominating tree whose loss is asserted to be at least 5,040). Run with g++ and with Microsoft C++; the outputs agree |
| `spectrum_check.cpp` | 41 + 51 min | `spectrum_check_0.out`, `spectrum_check_1.out` | Theorem 21, separate check written without the tables of the other programs: `spectrum_check 249 0 2` and `spectrum_check 249 1 2` search the two halves of the 1,134 keys at cost 56 whose bound is at least 249 and find 51 + 24 + 12 genuine words with 250, 254 and 268 ideals. With a fourth argument, the terminal cost: `spectrum_check 248 0 2 55` and `spectrum_check 248 1 2 55` (about 18 min each, outputs `spectrum_check_cost55_0.out`, `spectrum_check_cost55_1.out`) find no genuine history of cost 55 with at least 248 ideals (Corollary 22). It uses Microsoft intrinsics; build with `cl /nologo /std:c++20 /O2 /EHsc spectrum_check.cpp /link /STACK:268435456` |
| `incident.cpp` | 1 s | `incident.out` | built with `code\build.bat incident`: Theorem 43 on all eligible two-sided profiles of order four (728,576 + 606,050 profiles; illustration only) |
| `gap.cpp` | 4 min | `gap.out` | the table in the proof of Theorem 78; `interior positions verified` |

## Upper bounds at fifteen and sixteen couples (Theorems 51 and 55, Corollaries 52 and 56, Appendix E)

The C++ programs read their certificate tables from their own folder (`fifteen/prices` for `verify_fifteen.cpp`), so
they are run from that folder. They use only the standard library and GCC built-ins (mapped by `code/compat.h`) and
were built and run with Microsoft C++ (Visual Studio 2022 Build Tools) on Windows: `code\eightcuts\build.bat`, then
`verify_density.exe 1790 2100 2400 1500 700`, `verify_general.exe 1112` and `verify_swaps.exe 1631` in `code\eightcuts`; `code\fifteen\build.bat`, then `verify_fifteen.exe n` in `code\fifteen`
for n = 8, ..., 16. The build line is
`cl /nologo /std:c++17 /O2 /EHsc /bigobj /FI..\compat.h /I.. verify_density.cpp /link /STACK:268435456`.
The Python programs use exact integer and rational arithmetic: for example `py -3 -I code\sixteen\bounds\strengthen.py`
(each program adds its own folder, and where needed `sixteen/bounds`, to the module path, so `-I` is enough).

| Program | Time | Output | What it gives |
|---|---|---|---|
| `sixteen/bounds/strengthen.py` | 15 s | `sixteen_strengthen.out` (standard error), `sixteen/bounds/caps.csv` (standard output) | the pair and triple caps U_m, V_m at sixteen couples for widths 6, 7, 8 and m = 0, ..., 120 (Sections E.5, E.6: `paircap.py` with `counts.py`, `edge.py` and the cumulative bounds of Lemma 108 in `reserve.py`; `cross.py` with the 44, 45 and 45 witnesses of `cross.json`, and the tail reserves of Lemmas 110 to 112 in `active.py`); the check on four men of Lemma 105 (48 genuine histories of six swaps, function `four_men`); the refined values 317, 283, 288 of Section E.4; maxima (3,118; 29,837), (3,128; 30,069), (3,133; 30,188) at m = 120 |
| `eightcuts/verify_density.cpp` | 5 min | `density.out` | Proposition 142: the five certificates `w700.txt`, `w1500.txt`, `w1790.txt`, `w2100.txt`, `w2400.txt` with the group charges `groups700.txt`, ... (first line 16, 8, 4, A, B, L, 6, lambda); for each, 641 rows and 24,136 inequalities (iii) and the line `verified 16 8 A 10000000 L`; the coverage counts of Appendix E.9 (154,940 five-label words, 913 summaries, 417,241 unions, 87,682,697 words and 197,889,000 split branches at ten labels) |
| `eightcuts/gates.py` | 1 min | `eightcuts_gates.out` | Lemmas 145 and 146: the searches on three and four slots (function `possible`) and the maxima 2, 8 and 20 of the row inequalities (function `price`); the value 2,297 of Lemma 147 |
| `eightcuts/bound.py` | 1 s | `eightcuts_bound.out` | Proposition 151: the bound max(1 + 31z, 1 + 34z - 118) through sibling blocks, at most 1,753 for z <= 55 |
| `sixteen/complete/check.py` | 20 s | `sixteen_complete.out` | Lemma 113: the caps for complete histories with 117 to 120 events, (3,038; 29,300), (3,057; 29,554), (3,078; 29,751), (3,097; 29,876), by the rank-flow certificate `prices.json`, `dual.json` |
| `eightcuts/verify_general.cpp` | 4 min | `eightcuts_general.out` | Proposition 144, first inequality: certificate `w1112.txt` with `groups1112.txt` (last line `1112 verified 16 8 127269807 10000000 264443202`) |
| `eightcuts/verify_swaps.cpp` | 4 min | `eightcuts_swaps.out` | Proposition 144, second inequality (histories of swaps): certificate `w1631.txt` with `groups1631.txt` |
| `eightcuts/combine.py` | 10 s | `eightcuts_combine.out` | the function cut of Proposition 152 (cut(25) = 776, cut(28) = 869, cut(55) = 1,753) with the seven certificates and the caps of Lemma 113, and the bound for every number of events, in exact integer arithmetic: 1 + 120 + 3,097 + 29,876 + 424,930 = 458,024 at m = 120 with the swap certificate (Theorem 51), above the bound 203,329 of Theorem 153; 192,900 for width eight and at most 64 events; at 65 events at least 796 full cuts, 26 gates and 60 events in full cuts (Theorem 55) |
| `covered/check.py` | 1 s | `covered_check.out` | Theorem 153 and Lemmas 154 to 157: the values of the bound at 56 gates by the number of blocks of length one (195,472 to 203,329), the slopes 3,864 and 3,360, and the Irving-Leather history (195,472 ideals) |
| `covered/short_binary.py` | 1 s | `covered_short_binary.out` | the statement S1 used in Lemma 154: three slots carry at most four gates |
| `fifteen/verify_fifteen.cpp` | 6 min for n = 8, ..., 16 | `fifteen_charges.out` | conditions (R1)-(R3) without group charges for the certificates `prices/n8w4.txt`, ..., `n15w7.txt` (the ratios lambda_n of Table 8; the largest search, 86,477,213 words, is at n = 15). The rows for n = 16 (`n16w5.txt` to `n16w8.txt`) are not used in the paper. |
| `fifteen/bounds/counts.py` | 1 min | `fifteen_counts.out` | the caps of Table 8 (line `population caps`: 1, 2, 3, 10, 18, 61, 121, 390, 817, 2,391, 5,402, 14,432, 30,295, 86,901, 189,234), the products of Corollary 52 (line `split products`), the slopes omega and the rates of Appendix E.7; `small.py` enumerates the histories on at most five men. The rows for n = 16 (lines `maxima U,V`, `joint max`, `sixteen widths`) are not used in the paper. |

The C++ outputs in `results/` were produced with Microsoft C++ on Windows; the outputs of `fifteen` were reproduced
with the same output by a second build and run.

## Histories of width at most six (Theorem 53, Appendix E.11)

Folder `sixcuts`. Build with `code\sixcuts\build.bat` (Microsoft C++, same build line as above with
`verify_sixcuts.cpp`), then run `..\verify_sixcuts.exe` inside `code\sixcuts\main`, which holds the tables of the
certificate (`charges.txt`, `groups.txt`, `credits.txt`, `eta.txt`, `gates.txt`, and `stats`, the line printed by
`refined.py`). Python: `py -3 -I ..\refined.py` inside `main`; the others from any folder.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `sixcuts/verify_sixcuts.cpp` | 3 min | `sixcuts_charges.out` | Proposition 117 in the form (51) of Appendix E.11: the charges with credits for antichains contained in an antichain of six events, with the requirement at level four lowered by eta = 270,676,160 (`direct tests passed`, largest charge of a triple after credit 4,672,404,539 <= 4,672,405,032), with the coverage counts of Appendix E.9 |
| `sixcuts/refined.py` | 13 s | `sixcuts_refined.out` | Proposition 131: the prices on gate antichains, combined with Proposition 134; prints the three integers of `main/stats` (999,999,492; -50,721,829,458; 7,698,564,501) |
| `sixcuts/deficits.py` | 1 s | `sixcuts_deficits.out` | Lemma 133 and Proposition 134: the selected pair caps for n = 12 and 10 and the largest ratio 458/41 at (m, g, h) = (66, 16, 50) |
| `sixcuts/small.py` | 1 s | `sixcuts_small.out` | Lemma 124: no three events on three men and no chain of six events on four men |
| `sixcuts/five.py` | 1 s | `sixcuts_five.out` | Lemma 124: at most two doubles (gates that change both marks) on two mark slots and one spare (first line); Lemma 137: no six multiples on six men (the two lines on six men) |
| `sixcuts/two.py` | 1 s | `sixcuts_two.out` | Lemma 124: weight at most six on two mark slots and one spare |
| `sixcuts/local.py` | 3 s | `sixcuts_local.out` | Lemma 129: the two bounds on five tracks |
| `sixcuts/width_six.py` | 15 s | `sixcuts_width_six.out` | the arithmetic of Theorem 53: 262,727 overall, 194,644 with at most 95 events, and the case of width at most five (224,226; 166,135 with at most 95 events), from the caps of `sixteen/bounds` at width six, `main/stats`, `main/credits.txt` and `main/eta.txt` |
| `sixcuts/examples/verify.py` | 7 s | `sixcuts_examples.out` | run inside `sixcuts/examples`: the two histories of width six with 118 and 120 swaps (`full118.word`, `full120.word`), their antichain counts, and all 77,120 and 64,624 stable matchings of the profiles `preferences118.csv`, `preferences120.csv` (each ideal gives a distinct stable matching) |

## Histories of width seven (Theorem 54, Appendix E.12)

Folder `sevencuts`, which holds the tables of the certificate (`charges.txt`, `groups.txt`, `credits.txt`, `gates.txt`,
`lambda.txt`, and `stats`, the line printed by `refined.py`). Build with `code\sevencuts\build.bat`, then run
`verify_sevencuts.exe` and `py -3 -I refined.py` inside `code\sevencuts`.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `sevencuts/verify_sevencuts.cpp` | 3 min | `sevencuts_charges.out` | Proposition 135: the charges with credits at width seven (`direct tests passed`, largest charge of a triple after credit 8,932,367,747 <= 8,932,368,241) |
| `sevencuts/refined.py` | 1 s | `sevencuts_refined.out` | Proposition 139: the prices on gate antichains at width seven; prints the seven integers of `stats` (999,999,491; -492,041,619,157; 8,932,368,241; 0; 23,977,084,109; 0; 0) |
| `sevencuts/width_seven.py` | 15 s | `sevencuts_width_seven.out` | the arithmetic of Theorem 54: 376,413 overall, 194,993 with at most 74 events, and at 75 events at least 1,555 pairs and 61 events in antichains of seven events |

## Ordered omissions and deficits (Theorems 80, 82, Corollary 81, Proposition 57, Appendix D)

These programs are in `code` itself and are built with `code\build.bat <name>` (Microsoft C++, `/std:c++20 /J`).
Their outputs in `results/` are from runs with Microsoft C++ on Windows and agree with outputs of a g++ build;
`squares.out` also contains the progress lines that the program writes to standard error.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `flexend.cpp` | 18 min | `flexend.out` | the bounds by length and number of omitted swaps behind Table 7 (last line `ordered omissions with transfers verified`) |
| `scan_transfer.py` | 1 s | `scan_transfer.out` | `python3 -I code/scan_transfer.py results/flexend.out`: reads every column and computes the rows of the table in Appendix D.4 and the bounds of Table 7 (193,212, 187,452, 187,849, 183,089 and 177,533) |
| `audit_flex.cpp` | 2 min | `audit_flex.out` | the local tables of `flexend.cpp`, recomputed separately (445,506,500 projections) |
| `squares.cpp`, `zero.cpp`, `windows.cpp` | 7, 7 and 17 min | `squares.out`, `zero.out`, `windows.out` | Proposition 93 (one omitted swap) |
| `five_windows.py` | 1 s | `five_windows.out` | Lemma 92 |
| `runs.cpp` | 27 min | `runs.out` | Theorem 82: the bound 187,561 when a comparison is an equality |
| `run_audit.cpp` | 3 min | `run_audit.out` | the local tables of `runs.cpp`, recomputed from the single transfers |
| `two_transfers.py`, `run_example.py` | 1 s | `two_transfers.out`, `run_example.out` | Examples 83 and 84 (928 ideals each) |
| `thin.py` | 1 s | `thin.out` | Proposition 57 for d = 1: y_4 = 6, y_8 = 168, y_16 = 123,072 by enumeration with all maximal antichains, the recurrence up to n = 4096 and the limit interval |
| `deficits.py` | 2 s | `deficits.out` | the histories of Proposition 57 for one choice of the pairings: partners up to n = 128, swaps, ideals and all maximal antichains up to n = 16 |

## The three profiles of Theorem 21

| Program | Time | Output | What it gives |
|---|---|---|---|
| `verify_profiles.py` | 1 s | `spectrum8_profiles.out` | `python3 -I code/verify_profiles.py code/spectrum8_words.txt OUT`: for the three histories in `spectrum8_words.txt` (268, 254, 250), genuineness, the number of ideals, the profile of Proposition 6 and its stable matchings counted over all 8! bijections, with 64 stable pairs each |

## Changes of many lists and recursive histories (Theorems 31, 34, 36, 37, Corollary 35, Appendices F and G)

The C++ programs are in `code` itself and are built with `code\build.bat <name>` (Microsoft C++, `/std:c++20 /J`) or
with g++ (`g++ -std=c++20 -O3 gram.cpp -o gram`). `gram.cpp` and `discount.cpp` use the GCC type `__int128`; with
Microsoft C++ they use the unsigned 128-bit type of `u128.h` instead. They read no input and build the forward tables of
`split16.cpp` themselves. The outputs in `results/` are from runs with Microsoft C++ on Windows. The counters printed in
the backward phases of `gram.cpp` and `discount.cpp` (visits, subdivisions, number of vectors) depend on the iteration
order of hash tables and may differ between compilers; the final lines do not. `gram.cpp` needs about 4 GB of memory.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `gram.cpp` | 15 min | `gram.out` | Lemma 163: the local tests (T1) and (T2) for all genuine histories on eight men, with five to eight free men; last line `tensor bounds verified` |
| `discount.cpp` | 5 min | `discount.out` | Lemma 166: the comparison with the discounted entry at the empty set for blocks of cost 56, and the local test; largest excess `worst 0`; last line `discounted inequalities verified` |
| `spectrum.py` | 1 s | `spectrum.out` | the inequalities (69) of Proposition 167 for all 62,250 pairs (j, k), and the values I_n - D_n, I_n - 0.9 D_n, I_n - 0.7 D_n, I_n of Theorem 37 for n = 8, ..., 64 |
| `third.py` | 1 s | `third.out` | the four-tree values 268, 254, 250, 248 of Lemma 161 at size four; Proposition 168: the history counted at n = 8 and 16 (254 and 191,720) and the value at n = 32 by the formula; imports `second.py` and `profiles.py` (which uses `thin.py` and `deficits.py`) |
| `second.py` | 1 s | `second.out` | the history of Proposition 10 (250 and 190,648) and the XOR history at n = 8 and 16 counted, with the reach condition checked |
| `cell_tests.py`, `blocking.cpp` | 2 s | `cell_tests.out` | `python3 -I code/cell_tests.py ./code/blocking.exe` (path of the compiled `blocking.cpp`): Theorem 31 for all patterns of affected pairs at orders four and eight; Theorem 34 and Corollary 35 for the 16 attaining examples and 60 random edits at order sixteen, with the missing pairs compared with those of the four cells (Lemma 32); the maxima by number of changed cells at orders 16 and 32. These tests illustrate the statements; the proofs do not use them |
| `top_rigidity.py` | 14 s | `top_rigidity.out` | Theorem 36: the cell computation of Appendix F.5 (counts 238 and 232 with their mixed values and holes) |
| `rigid_tests.py` | 5 s | `rigid_tests.out` | `python3 -I code/rigid_tests.py ./code/blocking.exe`: the equality cases of Theorem 36 at orders 8 and 16, counts and missing pairs by direct enumeration (illustration only) |

## Full layers, trees, doubled words, marks and holes (Theorems 42 to 46, Corollary 47, Lemma 172, Appendix H)

| Program | Time | Output | What it gives |
|---|---|---|---|
| `reach8.py` | 5 min | `reach8.out` | Lemma 172: all doubled words on eight wires; every four-wire block omitting at most two optional swaps has end-to-end reach (64, 39,936 and 897,024 words with 0, 1 and 2 omitted) |
| `doubled4.py` | 1 s | `doubled4.out` | Theorem 42 at n = 4: the doubled words, 10 ideals for the full word and at most 8 with an absent optional swap |
| `holes3.py` | 2 s | `holes3.out` | Theorem 45: the walks opposite a fixed XOR side in the short intervals of the proof, and the inversion with four holes |
| `check_profiles10.cpp` | 1 s | `check_profiles10.out` | built with `code\build.bat check_profiles10`: all 331,776 profiles of order four with the men fixed and 728,576 profiles with separated marked values; Theorems 43 to 46 at order four (illustration only) |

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
