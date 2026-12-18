# Programs for "The Cost of a Missing Stable Pair"

Theorem, lemma and section numbers are those of the paper (theorem-like statements share one counter). No data are
read, except the tables of `bound`, the certificate tables of the folders `fifteen`, `sixcuts`, `sevencuts` and `eightcuts`, the witnesses `sixteen/bounds/cross.json`, the multipliers `sixteen/triples/q117.json` to `q120.json`, the words `separation/even.json` and `swaps.json`, and the files that the programs of `halves` and `overlap` write for each other; no package or solver is needed except NumPy for `halves/triples.py`. Assertions must be enabled (do not use `python -O` or `-DNDEBUG`): the
programs stop if a checked statement fails. Each program prints its output; the saved output is the file in
`results/` named in the tables. Every program was run twice with the same output (up to the run-time columns of the
C++ and C# searches); the programs added or changed in version 1.7 (`bound`, `halves`, `overlap`, `separation`,
`sixteen/triples`, `eightcuts/verify_phi.cpp`, `fibers.py`, `basis.py`, `combine.py`) were run once on a copy, with output
identical to the saved output of their source where there is one (`results/bound_times.txt`, `results/v17_times.txt`). Run times are wall times of one run on a Windows desktop computer.

## Python programs (Python 3.11, standard library only; NumPy for `halves/triples.py`)

Run from the top folder, for example `python3 -I code/xor_family.py` (on Windows `py -3 -I code\xor_family.py`).
`sm.py` (stable matchings by backtracking from the definition) and `unilateral.py` are modules used by the others.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `witnesses.py` | 3 s | `witnesses.out` | the Irving-Leather profile at order eight (268 stable matchings, all 64 pairs stable) and the profile of Proposition 10 (248, pairs (6,1) and (7,0) missing), by testing all 40,320 bijections |
| `additional.py` | 4 s | `additional.out` | the same profiles and the one-list example of Section 4: the stable matchings of each changed profile are the old ones without the pair (0,0), respectively (6,1) |
| `ideals.py` | 2 s | `ideals.out` | the counts J(W_k) = 1, 16, 49, 100, 133, 184, 217, 268 (Section 7), the counts for each set of middle swaps (eq. 4) and the 20 ideals lost in Proposition 10 |
| `compare.py`, `check_tables.py` | 1 s | - | the saved tables of `all.cpp` and `verify.cpp` agree at every cost and equal Table 4; maximum 248 through cost 55, 268 at cost 56 |
| `order4.py` | 1 s | `order4.out` | all histories on four men: H_4 = 8, M_4 = 10 (Section 3) |
| `xor_family.py` | 3 min | `xor_family.out` | Lemma 9 (frequencies) and Proposition 10 (I_n - D_n, two missing pairs) at n = 2, 4, 8, 16, from the definition of stability |
| `full250.py` | 3 min | `full250.out` | Section 4.5: the full-support profiles with 250 (n = 8) and 190,648 (n = 16) stable matchings, all pairs stable |
| `onelist_check.py` | 6 min | `onelist_check.out` | Corollary 32 for all 23 changed lists of man 0 at order four and all 40,319 at order eight |
| `window_base.py` | 1 min | `window_base.out` | the base of Theorem 4 (Appendix B): frequencies, first lower blockers, first moves at n = 2, 4, 8, 16 and the exact base inequalities of Lemma 31 |
| `window_check.py` | 25 min | `window_check.out` | the same numbers at n = 4, 8, 16 from the definitions of admissible and open matchings, Lemma 29 (open count), 2P_n - I_n = R_n and the inequalities of Section 9 at n = 8, 16 |
| `width_check.py` | 1 s | `width_check.out` | the exact arithmetic of Corollary 61 |
| `width16.py` | 1 min | `width16.out` | C(5) = 8, C(6) = 16, C(7) = 27 and the bound 180,481 of Proposition 76 |
| `separated_check.py` | 2 min | `separated_check.out` | random tests of Theorem 100 at orders four and eight |
| `bound/verify.py` | 3 to 4 min | `bound_verify.out` | Theorem 2: exact rational checks of all finite comparisons of Section 13 for the tables `weights.txt` (414 weights), `accounts.txt`, `credits.txt`, `five.txt` and `six.txt`, with `account.py`, `envelope.py` and `rank.py`: 598,024 parent and 601,328 singleton comparisons, W(infinity) = 46915551458471431/51750000000000000, exp(W(infinity)) < 2475842407/1000000000; the link inequalities of Proposition 86 (`linkcheck.py`, double edges with two complete layers, 56 one-neighbor and 210 two-neighbor cases); the comparisons of Lemmas 87, 88 and 93 (`checkcash.py`, `chaincheck.py`, `payments.py`); Lemma 91 and the peer cases (`checkplus.py`); the grants (`grants.py`) and the six-label allowances of Lemma 94 (`earn.py`, `exactfee.py`); the five-label transfers of Lemma 90 (`checkfive.py`: 517,320 histories, 51 keys, 8,442 multisets); the six-label transfers of Lemma 95 (`checkdeep.py`: 47,526 proper prefixes, 767,233 first full events, 85,837 later events, 145 keys); last line `All checks passed` |
| `bound/few16.py` | 1 s | `bound_few16.out` | Corollary 98: at sixteen couples at most 193,957 stable matchings with at most 160 stable pairs, and 188,143 with at most 158 (Corollary 72) (100,265 with at most 123; 196,398 at 161) |
| `bound/sixteen/run.py` | 2 to 3 min | `bound_sixteen.out` | the auxiliary table at sixteen couples (N = 295): M_16 <= 451,347, weaker than Theorem 62 |
| `bound/testplus.py`, `testgrants.py`, `testfee.py`, `testtail.py` | 20 s to 1.5 min | `bound_testplus.out`, `bound_testgrants.out`, `bound_testfee.out`, `bound_testtail.out` | tests on actual histories of the shared-swap, double-link, grant, six-label and tail estimates of Section 13 (illustration only) |
| `bound/histories.py` | 2 to 2.5 min | `bound_histories.out` | tests of the lemmas and payments of Section 13 in both directions, on all histories through four couples, random and Irving-Leather histories (illustration only) |
| `bound/special5.py` | 1 to 1.5 min | `bound_special5.out` | tests of the five-label structure of Section 13 (illustration only) |
| `bound/checkshort.py` | 1 min | `bound_checkshort.out` | the structure used in Lemma 93 on all 517,320 normalized five-label histories, 900 with a common strict future (not used by the proof) |
| `bound/dual/dual.py` | 5 to 10 s | `bound_dual.out` | the lower end 2.475842378 of the fixed search (run in `code/bound/dual`) |
| `round_check.py` | 1 s | `round_check.out` | Theorem 48: the window bounds, the period inequalities and I_n - L_n for n <= 256, and the numbers in the proof of Theorem 50 |
| `support.py` | 3 s | `support.out` | Theorem 55 at orders three and four (46,656 and 331,776 cases; illustration only) |
| `check_ends.py` | 1 s | - | `python3 -I code/check_ends.py results/msvc/ends.out`: the saved output of `ends.cpp` gives the seven table bounds of Theorem 103 |

## C++ programs

They use `<bits/stdc++.h>` and GCC built-ins. With g++: `g++ -std=c++20 -O3 code/all.cpp -o all && ./all`.
With Microsoft C++ (Visual Studio 2022 Build Tools): `code\build.bat all`, which compiles with `/FIcompat.h` and the
header `code/bits/stdc++.h` (both only map GCC names to standard ones), then run `code\all.exe`.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `all.cpp` | 7 min | `all_cpp.out` | Algorithm 1 with the rule of Lemma 16: keys, records, transitions and the bound U_t for t = 0, ..., 56 (Lemma 19) |
| `verify.cpp` | 1 min | `verify_cpp.out`, `verify_cpp.log` (standard error) | the same table with the rule of Appendix A |
| `check_layers.cpp` | 3 min | `check_layers.out` | the layer generator of `all.cpp` against all 1,617,728 labeled layers (Lemma 17) |
| `split16.cpp` | 17 min | `split16.out` | Lemma 102 (weighted comparison); last line `weighted bound verified` |
| `ends.cpp` | 1 min | `ends.out` | the table in the proof of Theorem 103 |
| `high.cpp` | 6 min | `high.out` | Theorem 22: from the tables of `split16.cpp` (included), all words of cost 56 with more than 248 ideals: 1,807 words (250: 1,483; 252: 96; 254: 216; 268: 12), of which 87 are genuine (250: 51; 254: 24; 268: 12); last line `high-count classification verified`; the columns `ordinary` and `dominated` give Lemma 198 (an ordinary tree with equality for 27 + 24 + 12 genuine words, and for the other 24 words with 250 ideals a dominating tree whose loss is asserted to be at least 5,040). Run with g++ and with Microsoft C++; the outputs agree |
| `spectrum_check.cpp` | 41 + 51 min | `spectrum_check_0.out`, `spectrum_check_1.out` | Theorem 22, separate check written without the tables of the other programs: `spectrum_check 249 0 2` and `spectrum_check 249 1 2` search the two halves of the 1,134 keys at cost 56 whose bound is at least 249 and find 51 + 24 + 12 genuine words with 250, 254 and 268 ideals. With a fourth argument, the terminal cost: `spectrum_check 248 0 2 55` and `spectrum_check 248 1 2 55` (about 18 min each, outputs `spectrum_check_cost55_0.out`, `spectrum_check_cost55_1.out`) find no genuine history of cost 55 with at least 248 ideals (Corollary 23). It uses Microsoft intrinsics; build with `cl /nologo /std:c++20 /O2 /EHsc spectrum_check.cpp /link /STACK:268435456` |
| `incident.cpp` | 1 s | `incident.out` | built with `code\build.bat incident`: Theorem 54 on all eligible two-sided profiles of order four (728,576 + 606,050 profiles; illustration only) |
| `gap.cpp` | 4 min | `gap.out` | the table in the proof of Theorem 105; `interior positions verified` |

## Upper bounds at fifteen and sixteen couples (Theorems 62 and 66, Corollaries 63 and 67, Appendix E)

The C++ programs read their certificate tables from their own folder (`fifteen/prices` for `verify_fifteen.cpp`), so
they are run from that folder. They use only the standard library and GCC built-ins (mapped by `code/compat.h`) and
were built and run with Microsoft C++ (Visual Studio 2022 Build Tools) on Windows: `code\eightcuts\build.bat`, then
`verify_density.exe 1790 2100 2400 1500 700`, `verify_general.exe 1112`, `verify_swaps.exe 1631`, `verify_exact.exe 1722` and `verify_phi.exe 21` in `code\eightcuts`; `code\fifteen\build.bat`, then `verify_fifteen.exe n` in `code\fifteen`
for n = 8, ..., 16. The build line is
`cl /nologo /std:c++17 /O2 /EHsc /bigobj /FI..\compat.h /I.. verify_density.cpp /link /STACK:268435456`.
The Python programs use exact integer and rational arithmetic: for example `py -3 -I code\sixteen\bounds\strengthen.py`
(each program adds its own folder, and where needed `sixteen/bounds`, to the module path, so `-I` is enough).

| Program | Time | Output | What it gives |
|---|---|---|---|
| `sixteen/bounds/strengthen.py` | 15 s | `sixteen_strengthen.out` (standard error), `sixteen/bounds/caps.csv` (standard output) | the pair and triple caps U_m, V_m at sixteen couples for widths 6, 7, 8 and m = 0, ..., 120 (Sections E.5, E.6: `paircap.py` with `counts.py`, `edge.py` and the cumulative bounds of Lemma 135 in `reserve.py`; `cross.py` with the 44, 45 and 45 witnesses of `cross.json`, and the tail reserves of Lemmas 137 to 139 in `active.py`); the check on four men of Lemma 132 (48 genuine histories of six swaps, function `four_men`); the refined values 317, 283, 288 of Section E.4; maxima (3,118; 29,837), (3,128; 30,069), (3,133; 30,188) at m = 120 |
| `eightcuts/verify_density.cpp` | 5 min | `density.out` | Proposition 172: the five certificates `w700.txt`, `w1500.txt`, `w1790.txt`, `w2100.txt`, `w2400.txt` with the group charges `groups700.txt`, ... (first line 16, 8, 4, A, B, L, 6, lambda); for each, 641 rows and 24,136 inequalities (iii) and the line `verified 16 8 A 10000000 L`; the coverage counts of Appendix E.9 (154,940 five-label words, 913 summaries, 417,241 unions, 87,682,697 words and 197,889,000 split branches at ten labels) |
| `eightcuts/gates.py` | 1 min | `eightcuts_gates.out` | Lemmas 175 and 176: the searches on three and four slots (function `possible`) and the maxima 2, 8 and 20 of the row inequalities (function `price`); the value 2,297 of Lemma 177 |
| `eightcuts/bound.py` | 1 s | `eightcuts_bound.out` | Proposition 181: the bound max(1 + 31z, 1 + 34z - 118) through sibling blocks, at most 1,753 for z <= 55 |
| `sixteen/complete/check.py` | 20 s | `sixteen_complete.out` | Lemma 140: the caps for complete histories with 117 to 120 events, (3,038; 29,300), (3,057; 29,554), (3,078; 29,751), (3,097; 29,876), by the rank-flow certificate `prices.json`, `dual.json` |
| `eightcuts/verify_general.cpp` | 4 min | `eightcuts_general.out` | Proposition 174, first inequality: certificate `w1112.txt` with `groups1112.txt` (last line `1112 verified 16 8 127269807 10000000 264443202`) |
| `eightcuts/verify_swaps.cpp` | 4 min | `eightcuts_swaps.out` | Proposition 174, inequality for histories of swaps: certificate `w1631.txt` with `groups1631.txt` |
| `eightcuts/verify_exact.cpp` | 4 min | `eightcuts_exact.out` | Proposition 174, second inequality for all histories: certificate `w1722.txt` with `groups1722.txt`, 3,604 signatures, 142,115 insertion inequalities, 88 increases covered by a missing pair (last line `1722 verified 16 8 127746416 10000000 250281882`); run `verify_exact.exe 1722` in `code\eightcuts` |
| `sixteen/rooted/past.cpp`, `check.py` | 1 min | `sixteen_rooted.out` | Lemma 141: build `past.cpp` in `code\sixteen\rooted` with `cl /nologo /std:c++17 /O2 /EHsc /bigobj /FI..\..\compat.h /I..\.. past.cpp /Fepast.exe` (Visual Studio 2022 Build Tools), then in an empty folder DIR run `past.exe 7 2 > DIR\cl7 2> e.txt`, `past.exe 9 0 > DIR\meta9 2>> e.txt` (e.txt equals `enumeration.txt`: 327,069 and 56,724 records) and `py -3 -I code\sixteen\rooted\check.py DIR`: the eight reserves (518, 506, 845, 817 at 119 events; 608, 583, 944, 908 at 120) with the prices `119_5_0.json`, ..., `120_6_1.json`, and the pair caps 3,076 and 3,084 |
| `sixteen/windows/check.py` | 20 s | `sixteen_windows.out` | Lemma 142: the triple caps 29,098, 29,251, 29,301 and 29,267 at 117 to 120 events with the multipliers `p117_7.json`, ..., `p120_7.json` |
| `sixteen/triples/verify.py` (with `model.py`, `saturation.py` and `sixteen/windows/check.py`), `samples.py` | 25 s, 2 min | `sixteen_triples.out`, `sixteen_triples_samples.out` | Lemma 143: the triple caps 28,911, 29,036, 29,114 and 28,994 at 117 to 120 events with the multipliers `q117.json`, ..., `q120.json`; `samples.py` evaluates all rows on four Irving-Leather prefixes (test only) |
| `eightcuts/verify_phi.cpp`, `fibers.py`, `basis.py` | 3.5 min, 10 s, 7 s | `eightcuts_phi.out`, `eightcuts_fibers.out`, `eightcuts_basis.out` | Proposition 174, third inequality: certificate `w21.txt` with `groups21.txt` and the signed table `fees21.txt` (3,604 signatures, 34,509,341 insertion comparisons, 490 compensated increases; last line `21 verified 16 8 127102368 10000000 244971557`); `fibers.py`: the sums of the signed table over the independent sets of all hypergraphs on at most eight vertices (1, 1, 2, 5, 13, 36, 112, 354, 1,214 histograms); `basis.py`: the polynomial identities and the Irving-Leather coefficients of Theorem 68 (`fibers.py` is run in `code/eightcuts`, where it reads `fees21.txt`) |
| `eightcuts/combine.py` | 10 s | `eightcuts_combine.out` | the function cut of Proposition 182 (cut(25) = 776, cut(28) = 869, cut(55) = 1,753) with the nine certificates and the caps of Lemmas 140, 141 and 143, and the bound for every number of events, in exact integer arithmetic: 1 + 119 + 3,076 + 29,114 + 412,989 = 445,299 at m = 119 with the certificate `w21.txt` (Theorem 62), above the bound 203,329 of Theorem 183; 441,643, 444,209 and 443,663 at m = 117, 118, 120, at most 443,968 below; 191,003 for width eight and at most 64 events; at 65 events at least 868 full cuts, 28 gates and 64 events in full cuts (Theorem 66) |
| `covered/check.py` | 1 s | `covered_check.out` | Theorem 183 and Lemmas 184 to 187: the values of the bound at 56 gates by the number of blocks of length one (195,472 to 203,329), the slopes 3,864 and 3,360, and the Irving-Leather history (195,472 ideals) |
| `covered/short_binary.py` | 1 s | `covered_short_binary.out` | the statement S1 used in Lemma 184: three slots carry at most four gates |
| `fifteen/verify_fifteen.cpp` | 6 min for n = 8, ..., 16 | `fifteen_charges.out` | conditions (R1)-(R3) without group charges for the certificates `prices/n8w4.txt`, ..., `n15w7.txt` (the ratios lambda_n of Table 8; the largest search, 86,477,213 words, is at n = 15). The rows for n = 16 (`n16w5.txt` to `n16w8.txt`) are not used in the paper. |
| `fifteen/bounds/counts.py` | 1 min | `fifteen_counts.out` | the caps of Table 8 (line `population caps`: 1, 2, 3, 10, 18, 61, 121, 390, 817, 2,391, 5,402, 14,432, 30,295, 86,901, 189,234), the products of Corollary 63 (line `split products`), the slopes omega and the rates of Appendix E.7; `small.py` enumerates the histories on at most five men. The rows for n = 16 (lines `maxima U,V`, `joint max`, `sixteen widths`) are not used in the paper. |

The C++ outputs in `results/` were produced with Microsoft C++ on Windows; the outputs of `fifteen` were reproduced
with the same output by a second build and run.

## Histories of width at most six (Theorem 64, Appendix E.11)

Folder `sixcuts`. Build with `code\sixcuts\build.bat` (Microsoft C++, same build line as above with
`verify_sixcuts.cpp`), then run `..\verify_sixcuts.exe` inside `code\sixcuts\main`, which holds the tables of the
certificate (`charges.txt`, `groups.txt`, `credits.txt`, `eta.txt`, `gates.txt`, and `stats`, the line printed by
`refined.py`). Python: `py -3 -I ..\refined.py` inside `main`; the others from any folder.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `sixcuts/verify_sixcuts.cpp` | 3 min | `sixcuts_charges.out` | Proposition 147 in the form (57) of Appendix E.11: the charges with credits for antichains contained in an antichain of six events, with the requirement at level four lowered by eta = 270,676,160 (`direct tests passed`, largest charge of a triple after credit 4,672,404,539 <= 4,672,405,032), with the coverage counts of Appendix E.9 |
| `sixcuts/refined.py` | 13 s | `sixcuts_refined.out` | Proposition 161: the prices on gate antichains, combined with Proposition 164; prints the three integers of `main/stats` (999,999,492; -50,721,829,458; 7,698,564,501) |
| `sixcuts/deficits.py` | 1 s | `sixcuts_deficits.out` | Lemma 163 and Proposition 164: the selected pair caps for n = 12 and 10 and the largest ratio 458/41 at (m, g, h) = (66, 16, 50) |
| `sixcuts/small.py` | 1 s | `sixcuts_small.out` | Lemma 154: no three events on three men and no chain of six events on four men |
| `sixcuts/five.py` | 1 s | `sixcuts_five.out` | Lemma 154: at most two doubles (gates that change both marks) on two mark slots and one spare (first line); Lemma 167: no six multiples on six men (the two lines on six men) |
| `sixcuts/two.py` | 1 s | `sixcuts_two.out` | Lemma 154: weight at most six on two mark slots and one spare |
| `sixcuts/local.py` | 3 s | `sixcuts_local.out` | Lemma 159: the two bounds on five tracks |
| `sixcuts/width_six.py` | 15 s | `sixcuts_width_six.out` | the arithmetic of Theorem 64: 262,727 overall, 194,644 with at most 95 events, and the case of width at most five (224,226; 166,135 with at most 95 events), from the caps of `sixteen/bounds` at width six, `main/stats`, `main/credits.txt` and `main/eta.txt` |
| `sixcuts/examples/verify.py` | 7 s | `sixcuts_examples.out` | run inside `sixcuts/examples`: the two histories of width six with 118 and 120 swaps (`full118.word`, `full120.word`), their antichain counts, and all 77,120 and 64,624 stable matchings of the profiles `preferences118.csv`, `preferences120.csv` (each ideal gives a distinct stable matching) |

## Histories of width seven (Theorem 65, Appendix E.12)

Folder `sevencuts`, which holds the tables of the certificate (`charges.txt`, `groups.txt`, `credits.txt`, `gates.txt`,
`lambda.txt`, and `stats`, the line printed by `refined.py`). Build with `code\sevencuts\build.bat`, then run
`verify_sevencuts.exe` and `py -3 -I refined.py` inside `code\sevencuts`.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `sevencuts/verify_sevencuts.cpp` | 3 min | `sevencuts_charges.out` | Proposition 165: the charges with credits at width seven (`direct tests passed`, largest charge of a triple after credit 8,932,367,747 <= 8,932,368,241) |
| `sevencuts/refined.py` | 1 s | `sevencuts_refined.out` | Proposition 169: the prices on gate antichains at width seven; prints the seven integers of `stats` (999,999,491; -492,041,619,157; 8,932,368,241; 0; 23,977,084,109; 0; 0) |
| `sevencuts/width_seven.py` | 15 s | `sevencuts_width_seven.out` | the arithmetic of Theorem 65: 376,413 overall, 194,993 with at most 74 events, and at 75 events at least 1,555 pairs and 61 events in antichains of seven events |

## Ordered omissions and deficits (Theorems 107, 109, Corollary 108, Proposition 75, Appendix D)

These programs are in `code` itself and are built with `code\build.bat <name>` (Microsoft C++, `/std:c++20 /J`).
Their outputs in `results/` are from runs with Microsoft C++ on Windows and agree with outputs of a g++ build;
`squares.out` also contains the progress lines that the program writes to standard error.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `flexend.cpp` | 18 min | `flexend.out` | the bounds by length and number of omitted swaps behind Table 7 (last line `ordered omissions with transfers verified`) |
| `scan_transfer.py` | 1 s | `scan_transfer.out` | `python3 -I code/scan_transfer.py results/flexend.out`: reads every column and computes the rows of the table in Appendix D.4 and the bounds of Table 7 (193,212, 187,452, 187,849, 183,089 and 177,533) |
| `audit_flex.cpp` | 2 min | `audit_flex.out` | the local tables of `flexend.cpp`, recomputed separately (445,506,500 projections) |
| `squares.cpp`, `zero.cpp`, `windows.cpp` | 7, 7 and 17 min | `squares.out`, `zero.out`, `windows.out` | Proposition 120 (one omitted swap) |
| `five_windows.py` | 1 s | `five_windows.out` | Lemma 119 |
| `runs.cpp` | 27 min | `runs.out` | Theorem 109: the bound 187,561 when a comparison is an equality |
| `run_audit.cpp` | 3 min | `run_audit.out` | the local tables of `runs.cpp`, recomputed from the single transfers |
| `two_transfers.py`, `run_example.py` | 1 s | `two_transfers.out`, `run_example.out` | Examples 110 and 111 (928 ideals each) |
| `thin.py` | 1 s | `thin.out` | Proposition 75 for d = 1: y_4 = 6, y_8 = 168, y_16 = 123,072 by enumeration with all maximal antichains, the recurrence up to n = 4096 and the limit interval |
| `deficits.py` | 2 s | `deficits.out` | the histories of Proposition 75 for one choice of the pairings: partners up to n = 128, swaps, ideals and all maximal antichains up to n = 16 |

## The three profiles of Theorem 22

| Program | Time | Output | What it gives |
|---|---|---|---|
| `verify_profiles.py` | 1 s | `spectrum8_profiles.out` | `python3 -I code/verify_profiles.py code/spectrum8_words.txt OUT`: for the three histories in `spectrum8_words.txt` (268, 254, 250), genuineness, the number of ideals, the profile of Proposition 7 and its stable matchings counted over all 8! bijections, with 64 stable pairs each |

## Changes of many lists and recursive histories (Theorems 33, 37, 41, 42, Corollary 38, Appendices H and J)

The C++ programs are in `code` itself and are built with `code\build.bat <name>` (Microsoft C++, `/std:c++20 /J`) or
with g++ (`g++ -std=c++20 -O3 gram.cpp -o gram`). `gram.cpp` and `discount.cpp` use the GCC type `__int128`; with
Microsoft C++ they use the unsigned 128-bit type of `u128.h` instead. They read no input and build the forward tables of
`split16.cpp` themselves. The outputs in `results/` are from runs with Microsoft C++ on Windows. The counters printed in
the backward phases of `gram.cpp` and `discount.cpp` (visits, subdivisions, number of vectors) depend on the iteration
order of hash tables and may differ between compilers; the final lines do not. `gram.cpp` needs about 4 GB of memory.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `gram.cpp` | 15 min | `gram.out` | Lemma 195: the local tests (T1) and (T2) for all genuine histories on eight men, with five to eight free men; last line `tensor bounds verified` |
| `discount.cpp` | 5 min | `discount.out` | Lemma 199: the comparison with the discounted entry at the empty set for blocks of cost 56, and the local test; largest excess `worst 0`; last line `discounted inequalities verified` |
| `spectrum.py` | 1 s | `spectrum.out` | the inequalities (75) of Proposition 200 for all 62,250 pairs (j, k), and the values I_n - D_n, I_n - 0.9 D_n, I_n - 0.7 D_n, I_n of Theorem 42 for n = 8, ..., 64 |
| `third.py` | 1 s | `third.out` | the four-tree values 268, 254, 250, 248 of Lemma 193 at size four; Proposition 201: the history counted at n = 8 and 16 (254 and 191,720) and the value at n = 32 by the formula; imports `second.py` and `profiles.py` (which uses `thin.py` and `deficits.py`) |
| `second.py` | 1 s | `second.out` | the history of Proposition 11 (250 and 190,648) and the XOR history at n = 8 and 16 counted, with the reach condition checked |
| `cell_tests.py`, `blocking.cpp` | 2 s | `cell_tests.out` | `python3 -I code/cell_tests.py ./code/blocking.exe` (path of the compiled `blocking.cpp`): Theorem 33 for all patterns of affected pairs at orders four and eight; Theorem 37 and Corollary 38 for the 16 attaining examples and 60 random edits at order sixteen, with the missing pairs compared with those of the four cells (Lemma 34); the maxima by number of changed cells at orders 16 and 32. These tests illustrate the statements; the proofs do not use them |
| `top_rigidity.py` | 14 s | `top_rigidity.out` | Theorem 41: the cell computation of Appendix H.5 (counts 238 and 232 with their mixed values and holes) |
| `rigid_tests.py` | 5 s | `rigid_tests.out` | `python3 -I code/rigid_tests.py ./code/blocking.exe`: the equality cases of Theorem 41 at orders 8 and 16, counts and missing pairs by direct enumeration (illustration only) |

## Full layers, trees, doubled words, marks and holes (Theorems 52 and 54 to 57, Corollary 58, Lemma 216, Appendix M)

| Program | Time | Output | What it gives |
|---|---|---|---|
| `reach8.py` | 5 min | `reach8.out` | Lemma 216: all doubled words on eight wires; every four-wire block omitting at most two optional swaps has end-to-end reach (64, 39,936 and 897,024 words with 0, 1 and 2 omitted) |
| `doubled4.py` | 1 s | `doubled4.out` | Theorem 52 at n = 4: the doubled words, 10 ideals for the full word and at most 8 with an absent optional swap |
| `holes3.py` | 2 s | `holes3.out` | Theorem 56: the walks opposite a fixed XOR side in the short intervals of the proof, and the inversion with four holes |
| `check_profiles10.cpp` | 1 s | `check_profiles10.out` | built with `code\build.bat check_profiles10`: all 331,776 profiles of order four with the men fixed and 728,576 profiles with separated marked values; Theorems 54 to 57 at order four (illustration only) |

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

## Order eight catalogue and balanced splits (Theorems 24 and 73, Proposition 74, Appendix N)

The programs are in `code/census`. The C++ programs are built with Microsoft C++ from `code` as
`code\build.bat census\catalogue` (and so on), which compiles with `/FIcompat.h` and the header `code/bits/stdc++.h`;
the outputs in `results/` are from these builds (run twice, with identical outputs). The data files are
`profiles.txt` (the catalogue: for each of the 4,920 classes its number, its number of stable matchings, the eight
men's lists and the eight women's lists, 0-based, best first), `catalogue.csv` (one row per class: counts, stable pairs,
class sizes) and `sixteen.txt` (five profiles with sixteen couples). Commands are given from the folder that contains
`code` and `results`.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `catalogue.cpp` | 50 s | `census_catalogue.out` | `code\census\catalogue.exe code\census\profiles.txt code\census\catalogue.csv`: for the 4,920 profiles of the catalogue, the stable matchings counted from the definition, the stable pairs, canonical forms under separate relabeling of men and women (all distinct) and class sizes, compared with `catalogue.csv`; classes 6, 32, 34, 4,848 with 268, 254, 250, 248 (64 + 4,784 by number of stable pairs), normalized and labeled totals; last line `catalogue verified` |
| `perfect8.cpp` | 40 s | `census_perfect8.out` | `code\census\perfect8.exe`: all 2,580,480 genuine histories of seven rounds of four disjoint swaps from the identity, by number of ideals (268: 40,320; 254: 322,560; 250: 262,080; 248: 483,840; next 240) |
| `layers.cpp` | 2.5 min | `census_layers.out` (and `paths.txt` in the current folder) | `code\census\layers.exe`: all words of genuine histories on eight men with at least 248 ideals at costs 54, 55 and 56 (2,637 paths) |
| `replay.cpp` | 2 s | `census_replay.out` | `code\census\replay.exe < paths.txt`: recounts the ideals of each path and decides genuineness; table of paths and genuine paths by value, cost and whether all rounds consist of four swaps (248 at cost 54: 36 genuine; cost 55: none; cost 56: 72 + 18; 250: 51; 254: 24; 268: 12; 252: none) |
| `structure.py` | 1 s | `census_structure.out` | `python -I code/census/structure.py results/census_replay.out`: the shapes of the genuine paths; at cost 54 the round with three swaps is the first or the last and adding the missing swap gives 268 ideals; four-cycles only in rounds 2, 4, 6, with ten antichains through them; deletions and fusions of the 268 histories give 248 |
| `orbits8.py` | 7 min | `census_orbits8.out` | `python -I code/census/orbits8.py code/census/profiles.txt`: orbits of the deletions of a swap of round 1 or 7 (8 orbits, 161,280 histories each) and of the four-cycles in rounds 2, 4, 6 (4 orbits, 80,640 each) of the six histories with 268 ideals |
| `completions.cpp` | 2.5 min | `census_completions.out` | `code\census\completions.exe code\census\profiles.txt`: for one history of each of the 16 orbits of deletions, the 8^4 insertions of the missing partners; 575 kept each (248 stable matchings, exactly the 62 pairs), 299 classes per orbit, 4,784 classes, equal to the catalogue classes with 62 stable pairs; last line `completions verified` |
| `blocks72.py` | 4 s | `census_blocks72.out` | `python -I code/census/blocks72.py code/census/profiles.txt`: the 72 histories with more than 248 ideals: antichains by size, splits, multiplicities of the crossing pairings (count 232 + 2 sum 2^c), ordinary trees with equal boundary counts in both orientations; every such history splits, and for 268 the equality tree is the tree of the split |
| `split16_bounds.py` | 12 s | `census_split16_bounds.out` | `python -I code/census/split16_bounds.py code/census/profiles.txt`: the largest Z(H, Z) = 43,632 over the 48 deletions next to the transfer and all 315 trees (bound 186,016); for the 9^4 choices of four trees with a common top split, N_u >= L - 190,112 whenever L > 190,112, with equality only for four equal trees (N_u = 5,360) |
| `fourcycle16.py` | 1 s | `census_fourcycle16.out` | `python -I code/census/fourcycle16.py code/census/sixteen.txt`: the aligned history at sixteen men (195,472 ideals, 5,360 antichains through one transfer swap) and the history with a four-cycle in the transfer (190,112 ideals, all 256 pairs), compared with the fourth profile of `sixteen.txt` |
| `count16.cpp` | 1 s | `census_count16.out` | `code\census\count16.exe < code\census\sixteen.txt`: stable matchings and stable pairs of the five profiles at sixteen couples: 195,472, 191,720, 190,648, 190,112 with 256 pairs, 190,112 with 254 pairs |
| `ranks.py` | 1 s | `census_ranks.out` | `python -I code/census/ranks.py code/census/profiles.txt`: the rank test and the recurrence of Proposition 74 for the 48 end-swap deletions of the six histories with 268 ideals and for the XOR history and its dual at n = 4, ..., 128; n + n^2/4 and (n + n^2/4)^2 - 1 (63, 575, 6,399, ...) |

## Four-person groups, width five and few swaps (Theorems 39, 40, 70, 71, Appendices I and G)

Python programs: `py -3 -I code\groups\verify.py` and so on. The two C++ programs use only the standard library and
are built like the others, for example
`cl /nologo /std:c++17 /O2 /EHsc /bigobj /FI..\compat.h /I.. score8.cpp /link /STACK:268435456` in `code\widthfive`.
`widthfive/score12.py` reads `dual12.txt` from its folder and `swaps/check.py` reads `multipliers.json` from its folder;
both multiplier files were found by linear programming (`score12.py --generate` needs NumPy and SciPy), and only their
exact checks are used.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `groups/verify.py` | 1 s | `groups_verify.out` | the local XOR cells and the modified cell, the cycle inequalities for 2 <= a <= 100, and 10^m X_m(1.68) = I_{4m} and the values D_{4m} |
| `groups/direct.py` | 16 s | `groups_direct.out` | direct counts: 10 and 8 at order 4, 268 and 248 at order 8, 195,472 and 190,112 at order 16; group cycles attaining C_a for a = 2, 3, 4; 30 further group profiles with random internal orders |
| `widthfive/four.py` | 1 s | `widthfive_four.out` | Theorem 70: all histories on four men with all partitions into two chains: 1,859 words, 18,781 colorings, maxima 5, 3, 8 |
| `widthfive/score8.cpp` | 41 s | `widthfive_score8.out` | Theorem 70: the score on eight men is at most 18 (23,785,544 visits) |
| `widthfive/score12.py` | 1 s | `widthfive_score12.out` | Theorem 70: the dual solution `dual12.txt` (284 entries) has value 3660/11 < 333; the bounds 189,900 and 188,163 |
| `swaps/local_score.cpp` | 12 s | `swaps_local_score.out` | Theorem 71: the score on ten men is at most 36 (25,501,176 visits) |
| `swaps/check.py` | 3 s | `swaps_check.out` | Theorem 71: the exact certificate with `multipliers.json`; at most 189,426 ideals, worst case 13 swaps and 67 long events |

## Opposite half orders, equality and doubling (Theorems 3, 197, 207, 208, 53, Appendix K)

C++ programs in `code/halves`, built with `code\halves\build.bat` (Microsoft C++, `/std:c++20 /O2 /EHsc /FI..\compat.h`) and
run in that folder in this order (the later ones read the files `w8` and `pending.txt` written by the earlier ones).
`weighted.cpp` computes one printed ratio column with `_mul128`/`_div128` instead of `__int128`, so it builds with Microsoft C++ only (the source form with `__int128` builds with g++); the arithmetic is the same.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `halves/seven.cpp` | 5.5 min | `halves_seven.out` | Proposition 202: the seven short suffixes; last line `all suffix bounds verified` |
| `halves/low.py` | 20 s | `halves_low.out` | `python -I low.py seven.txt` (the output of `seven.exe`): Proposition 203, the bound 2167303/30 |
| `halves/prefix.cpp` | 4 min | `halves_prefix.out` | the prefix envelopes `w8` (381,647 records) |
| `halves/small.cpp` | 8 min | `halves_small.out` | Proposition 205: reductions to cost at most 15 |
| `halves/kernels.cpp` | 10 min | `halves_kernels.out` | the kernel tests (74,231,872 records, 163,209 forwarded to `pending.txt`, checked against `pending.sha256`; with Microsoft C++ the file has CRLF line ends, and the hash is that of the file with CR removed) |
| `halves/compare_kernel_scores.cpp` | 30 s | `halves_compare.out` | `compare_kernel_scores.exe w8 pending.txt`: second computation of the 163,209 forwarded scores |
| `halves/lift.cpp` | 2 min | `halves_lift.out` | `lift.exe < pending.txt`: the graph refinement, 0 unresolved cases |
| `halves/operators.py`, `count_layers.py` | 1 s | `halves_operators.out`, `halves_layer_counts.out` | the operator table and an independent count of the kernel words |
| `halves/triples.py` | 25 s | `halves_triples.out` | the table of rows (u, s, t) in the proof of Proposition 202, over all 7^8 maps (needs NumPy) |
| `halves/shapes.cpp` (includes `split16.cpp`) | 5 min | `halves_shapes.out` | Theorem 197: the order-eight paths at costs 54, 55, 56; last line `classification passed` |
| `halves/gaps.cpp`, `weighted.cpp` | 14 min, 1 min | `halves_gaps.out`, `halves_weighted.out` | Theorems 207 and 208: the comparisons for connected omissions |
| `halves/tails.cpp` | 9 min | `halves_tails.out` | the order-eight tail bounds 268, 267, 239, 125, 25 |
| `halves/iterate.py` | 1 s | `halves_iterate.out` | the constants 0.2289 and 0.3135 in the proof of Theorem 53 |

## Families near an aligned family (Theorems 43, 44, 45, 47, Appendix L)

Built with `code\overlap\build.bat`; run in `code/overlap`: `export.exe > export.log` (writes `ranks.txt`; the order of its
lines depends on the compiler), `upper.exe > upper.txt 2> words.txt`, `python -I overlap.py` (writes `forced.txt`),
`beyond.exe < forced.txt > beyond.txt 2> exceptions.txt`, `python -I exceptions.py`, `python -I gap.py`.

| Program | Time | Output | What it gives |
|---|---|---|---|
| `overlap/export.cpp` | 10 min | `overlap_export.out` | the sorted upper vectors of the weighted comparison (2,129 deficient order-eight rows) |
| `overlap/upper.cpp` (includes `split16.cpp`) | 6 min | `overlap_upper.out` | the records with 239 to 247 ideals at costs 54 and 55 |
| `overlap/overlap.py` | 1 min | `overlap_overlap.out` | the exposures at orders eight and sixteen, the 315 tree tables, the sorted linear tests (316 unresolved records) |
| `overlap/beyond.cpp` | 1 min | `overlap_beyond.out`, `overlap_exceptions.out` | the routings of the 316 records: 24 exceptional records |
| `overlap/exceptions.py` | 1 s | `overlap_exposures.out` | the 24 exceptional records: 187,968, exposures 4,288 and 1,608, connected cover graph |
| `overlap/gap.py` | 1 s | `overlap_gap.out` | Lemma 210 at orders 4, 8, 16 (least positive counts 1, 4, 400) |

## Separation (Theorem 69, Appendix F.1)

| Program | Time | Output | What it gives |
|---|---|---|---|
| `separation/check20.py` | 2 s | `separation_check20.out` | the vector test at ten and nine full layers, the two witnesses (2,628 and 39,416 ideals) and the interspersed example with correction y^2 + 2y^3 + y^4 |
| `separation/check.py` | 2 s | `separation_check.out` | the vector test and the two words with covering blocks (`even.json`, `swaps.json`; 4,068 and 41,649 ideals, correction y^2) |

## C# program

`csharp/UpperBound.cs` (with `UpperBound.csproj`, .NET 9) computes the order-eight table by a separate method: all
labeled layers, one representative per multiset of group histograms, the rule of Lemma 16. In `code/csharp`:
`dotnet run -c Release -- 8 0` (about 5 min); output `results/upperbound_cs.out`. The option `no342` omits the special
three-man test and gives the same bounds.

## Notes

- The numbers of records and transitions depend on the order in which records are compared; only the bounds are
  compared between programs.
- `all.cpp` and `verify.cpp` share the reduction, the local tests and the cut identity of the paper; the C# program
  shares the reduction. The direct counts in the Python programs use none of these.
- `results/replay_transcript.txt` is a transcript of an earlier complete run of the order-eight programs with g++ on Linux.
