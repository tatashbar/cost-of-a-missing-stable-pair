# The Cost of a Missing Stable Pair

Tohid Atashbar. Version 1.2, 17 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25308639 (all versions). Version 1.2: https://doi.org/10.5281/zenodo.25316560 - Version 1.1: https://doi.org/10.5281/zenodo.25314494 - Version 1.0: https://doi.org/10.5281/zenodo.25308640

**248 Stable Matchings at Order Eight, and Fewer than 2.586559^n in General**

## What this is

A paper (`paper/cost_of_a_missing_stable_pair.pdf`, with its LaTeX source), the programs behind its computer-assisted
results and checks (`code/`), and their saved outputs (`results/`).

## Summary

A pair (man, woman) is stable if the two are partners in at least one stable matching. How many stable matchings can a
market with complete strict preferences have if at least one pair is not stable?

- **Order eight (Theorem 1, computer-assisted).** The maximum is 248, attained by a profile with exactly 62 stable pairs.
  The unrestricted maximum is 268 (Johnson 2026; Abdul-Hadi 2026), and the bound known before for a missing pair was 262
  (Abdul-Hadi 2026). A missing stable pair lowers the maximum by 20.
- **All counts above 248 at order eight (Theorem 21, computer-assisted).** The only numbers of stable matchings above
  248 are 250, 254 and 268, and then every pair is stable; so the second largest number at order eight is 254. The
  count 252 is excluded only because no man returns to an earlier partner. 250 and 254 occur already in work of
  N. Abdul-Hadi (2026), with classifications in restricted classes.
- **Powers of two (Theorem 3, computer-assisted base).** Changing one preference list of the Irving-Leather profile with
  I_n stable matchings leaves at most I_n - D_n, where D_n is the product of the counts at the smaller powers of two;
  exactly n - 1 changes of a given list attain it. A profile with two missing pairs and I_n - D_n stable matchings exists
  at every power of two.
- **Many changed lists (Theorems 30 and 33, Corollary 34).** If any lists on both sides of the Irving-Leather profile
  interchange their first two entries, the largest number of stable matchings is given exactly, with the extremal
  patterns (proved by hand). If every person permutes the first eight entries of the list, every changed profile has a
  missing pair and at most I_n - D_n stable matchings, with the exact maximum for each pattern of changed cells
  (computer-assisted through the split theorem at order sixteen).
- **Recursive histories (Theorem 35, computer-assisted).** For histories built recursively from blocks of eight men by
  layers of swaps between halves (with a reach condition on inner blocks from n = 32 on), the only counts above
  I_n - D_n are I_n, I_n - 0.7 D_n and I_n - 0.9 D_n, all with every pair stable; at n = 16 these are 195,472, 191,720
  and 190,648. The family and the bound I_n for its histories of full cost are due to N. Abdul-Hadi (2026).
- **Conjecture.** I_n - D_n is the maximum with a missing pair at every power of two. It is proved here for the changes of lists above, for recursive histories,
  for histories of width at most n/6, and at order sixteen for split histories, histories with incomplete outer layers, histories with
  one missed swap and histories with ordered omissions of swaps under the comparison condition of Theorem 70 (computer-assisted). For every
  power of two n and 1 <= d <= n/4 there are histories with exactly 2d missing pairs and n/2 - d swaps in every maximal
  antichain whose counts keep the growth rate of I_n when d = o(n) (Proposition 45, proved by hand).
- **Fifteen and sixteen couples (Theorem 39, computer-assisted).** Every market with sixteen men and sixteen women has
  at most 489,284 stable matchings, and with fifteen at most 189,234; bounds for 9 to 14 couples are given as well. At
  sixteen couples a profile whose graph of stable pairs is not connected has at most 189,234 stable matchings
  (Corollary 40). If a history of the profile (Proposition 5) has width at most six, the bound is 263,953, and 194,644 with at
  most 95 rotations (Theorem 41); at width seven it is 377,546, and 194,993 with at most 74 rotations (Theorem 42); at width
  eight it is 194,901 with at most 63 rotations (Theorem 43). So reaching 195,472 needs at least 96, 75 and 64 rotations at
  these widths, and at least 64 rotations in all cases (Corollary 44). Hence 190,112 <= H_16 <= M_16 <= 489,284 and
  195,472 <= M_16.
- **General bound (Theorem 2).** Every market with n men and n women has fewer than 2.586559^n stable matchings;
  at order sixteen at most 192,545 with at most 123 stable pairs. This refines the method of N. Abdul-Hadi (2026), who
  proved 2.614^n and, at order sixteen, 1,032,648.
- **Growth.** If the conjecture held at infinitely many powers of two, the growth rate of the maximum number of stable
  matchings would equal that of the Irving-Leather construction.

## Limits

The computer-assisted proofs have not been formalized in a proof assistant. The conjecture is open from order sixteen on.
Whether 248 is attained with exactly 63 stable pairs is not determined, and which counts at most 248 occur at order
eight is not known; nothing is claimed about the second largest count at sixteen couples or above, except for recursive histories. A general
profile need not have a history with a layer of swaps that splits the men into halves, and the results at powers of two
do not bound such profiles by I_n - D_n. The upper bounds at fifteen and sixteen couples
are far above the known lower bounds, hold at these orders only and give no bound on the growth rate; the theorems
for widths six, seven and eight exclude only histories with few rotations. The deficit histories are far from extremal for a given number of
missing pairs.

## Changes from version 1.1

- New Section 9.7 with Theorem 30 (interchanges of the first two entries of any lists: exact maximum), Lemmas 31 and 32
  (splitting a market into four cells; Latin arrays), Theorem 33 and Corollary 34 (permutations of the first eight
  entries: missing pair, at most I_n - D_n, exact maxima by changed cells) and Theorem 35 (recursive histories: the three
  counts above I_n - D_n), with proofs in the new Appendices F and G and programs `code/cell_tests.py`, `blocking.cpp`,
  `gram.cpp`, `discount.cpp` (with `u128.h` for Microsoft C++), `spectrum.py`, `third.py`, `second.py`, `profiles.py`.
  The programs appendix is now Appendix H. New reference: Abdul-Hadi (2026l).
- Theorem 39: at most 489,284 stable matchings at sixteen couples (was 558,441). The pair and triple caps use a cap of
  five events below a single maximum on four men, a lemma on labels with two men (Lemma 97) and cumulative bounds up to
  threshold 16 (Lemma 98), with more witnesses (`code/sixteen/bounds/strengthen.py`, `caps.csv`); the charges at sixteen
  couples carry a term for antichains of eight events, which are bounded through the order of gates (Appendix E.13,
  programs in `code/eightcuts`, replacing `code/sixteen/verify_sixteen.cpp`, `prices` and `results.py`).
- Theorem 41 (width at most six): 263,953, and 194,644 with at most 95 rotations (was 268,205 and 195,341 with at most
  94), by a new certificate and a bound for the antichains that lie in no antichain of six events (Proposition 120,
  `code/sixcuts/deficits.py`).
- New Theorem 42 (width seven, Appendix E.12, `code/sevencuts`), Theorem 43 (width eight) and Corollary 44: a profile on
  sixteen couples with at least 195,472 stable matchings has at least 64 rotations.
- The bounds for 9 to 15 couples are unchanged.
- Numbering against version 1.1: statements 30 to 35 are now 36 to 41; from 36 on the numbers rose by nine, and the
  lemmas of Appendix E from 91 on by ten.

## Changes from version 1.0

- New Theorem 39 and Corollary 40: at most 558,441 stable matchings at sixteen couples and 189,234 at fifteen, bounds
  for 9 to 14 couples, and the bound for profiles whose graph of stable pairs is not connected, with the complete proof
  as Appendix E and the programs in `code/sixteen` and `code/fifteen`. The value 905,426 is now given only as what the
  general method yields at n = 16.
- New Theorem 41 on histories of width at most six at sixteen couples, with proof in Appendix E.11 and programs in
  `code/sixcuts`.
- New Theorems 70 and 72 with Corollary 71 (ordered omissions with transfers at sixteen couples) and Proposition 45
  (histories with a deficit in every maximal antichain), with proofs in Appendix D and their programs.
- New Theorem 21 (Section 8.1): at order eight the only counts above 248 are 250, 254 and 268, all with every pair
  stable; programs `code/high.cpp`, `code/spectrum_check.cpp` and `code/verify_profiles.py`.
- Introduction: the value that is not the second largest count is I_n - D_n (version 1.0 wrote I_n by mistake).
- Table 5 lists the best public lower bounds known for 9 to 11 and 13 to 15 couples (1,883 at eleven couples, above the 1,854 of
  the earlier instance paper); five of them were recounted with `code/count_stable.py`.
- Relation to earlier work: further results of N. Abdul-Hadi at order eight (254 and 268 among complementary-rank
  profiles), on components (195,024 at sixteen couples with components of at most eleven men), finite degree bounds
  at 9 to 11 couples, and a bound for missing pairs under an interval condition, are now cited; the description of
  maximal-antichain covers is credited to Jakubik (1991).
- Abstract, introduction, limits, status of the claims and the list of programs updated.

This is work in progress; the latest version is kept at https://github.com/tatashbar/cost-of-a-missing-stable-pair and on Zenodo.

## How to run

See `code/README.md`: Python programs with `python3 -I code/<name>.py` (the second check of the general bound: `python3 -I code/bound/conditions.py code/bound`, needs mpmath); C++ programs with g++ or with Microsoft C++
(`code\build.bat <name>`; the programs in `code/fifteen`, `code/sixcuts`, `code/sevencuts` and `code/eightcuts` with the `build.bat` in their folder); the C# program with `dotnet run -c Release -- 8 0` in `code/csharp`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the AI systems were used to derive and check the proofs, to write the programs, to run the computations and to draft the text. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

## Licence

Paper and saved outputs: CC BY 4.0. Programs: MIT. See `LICENSE`.
