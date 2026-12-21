# The Cost of a Missing Stable Pair

Tohid Atashbar. Version 1.7, 17 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25308639 (all versions). Version 1.7: https://doi.org/10.5281/zenodo.25362882 - Version 1.6: https://doi.org/10.5281/zenodo.25339927 - Version 1.5: https://doi.org/10.5281/zenodo.25337763 - Version 1.4: https://doi.org/10.5281/zenodo.25335038 - Version 1.3: https://doi.org/10.5281/zenodo.25317374 - Version 1.2: https://doi.org/10.5281/zenodo.25316560 - Version 1.1: https://doi.org/10.5281/zenodo.25314494 - Version 1.0: https://doi.org/10.5281/zenodo.25308640

**248 Stable Matchings at Order Eight, and Fewer than 2.475842407^n in General**

## What this is

A paper (`paper/cost_of_a_missing_stable_pair.pdf`, with its LaTeX source), the programs behind its computer-assisted
results and checks (`code/`), and their saved outputs (`results/`).

## Summary

A pair (man, woman) is stable if the two are partners in at least one stable matching. How many stable matchings can a
market with complete strict preferences have if at least one pair is not stable?

- **Order eight (Theorem 1, computer-assisted).** The maximum is 248, attained by a profile with exactly 62 stable pairs.
  The unrestricted maximum is 268 (Johnson 2026; Abdul-Hadi 2026), and the bound known before for a missing pair was 262
  (Abdul-Hadi 2026). A missing stable pair lowers the maximum by 20. With exactly 63 stable pairs there are at most
  247 stable matchings (Corollary 23, computer-assisted, `spectrum_check.cpp`); whether 247 occurs is open.
- **All counts above 248 at order eight (Theorem 22, computer-assisted).** The only numbers of stable matchings above
  248 are 250, 254 and 268, and then every pair is stable; so the second largest number at order eight is 254. The
  count 252 is excluded only because no man returns to an earlier partner. 250 and 254 occur already in work of
  N. Abdul-Hadi (2026), with classifications in restricted classes.
- **The profiles with at least 248 stable matchings at order eight (Theorem 24, computer-assisted).** Up to
  relabeling there are 4,920 classes: 6, 32, 34 and 4,848 with 268, 254, 250 and 248 stable matchings, listed in
  `code/census/catalogue.csv`. Above 248 all 64 pairs are stable and the rotations form seven rounds of four disjoint
  swaps, so the ranks are complementary (the 6 and 32 classes were found by N. Abdul-Hadi (2026) under complementary
  ranks). A profile with 248 has all 64 pairs stable (64 classes) or exactly 62 (4,784 classes).
- **Powers of two (Theorem 4, computer-assisted base).** Changing one preference list of the Irving-Leather profile with
  I_n stable matchings leaves at most I_n - D_n, where D_n is the product of the counts at the smaller powers of two;
  exactly n - 1 changes of a given list attain it. A profile with two missing pairs and I_n - D_n stable matchings exists
  at every power of two.
- **Many changed lists (Theorems 33 and 37, Corollary 38).** If any lists on both sides of the Irving-Leather profile
  interchange their first two entries, the largest number of stable matchings is given exactly, with the extremal
  patterns (proved by hand). If every person permutes the first eight entries of the list, every changed profile has a
  missing pair and at most I_n - D_n stable matchings, with the exact maximum for each pattern of changed cells
  (computer-assisted through the split theorem at order sixteen). The profiles of this family that attain I_n - D_n or the
  next value I_n - 1.5 D_n are described exactly (Theorem 41, computer-assisted).
- **Four-person blocks (Theorems 39 and 40, proved by hand).** If every person of the XOR
  profile on n = 2^k >= 8 couples permutes the entries in each aligned block of four positions of the list, independently,
  there are at most I_n stable matchings, and every family of stable matchings missing a pair has at most I_n - D_n
  members; both bounds are attained. This follows from an exact formula for the largest number of stable matchings of
  any market of four-person groups. The weighting of antichains used in the proof is that of N. Abdul-Hadi (2026).
- **Necessary conditions at sixteen couples (Theorems 70 and 71, Corollary
  72, computer-assisted).** A profile on sixteen couples with a missing pair and more than 190,112
  stable matchings has at least 159 stable pairs, every history of it has width at least six and at least fourteen swaps,
  and it is not obtained from the XOR profile by permuting the entries inside aligned blocks of four. Histories of width at most five have
  at most 189,900 ideals, histories with at most thirteen swaps at most 189,426.
- **Full layers, trees, doubled words, marks and holes (Section 9.8, Theorems 48 to 57).**
  Words with full layers that satisfy the reach hypotheses have at most X_n(t) ideals at every length t from n/2 to n,
  attained by prefixes of the XOR word, and at most I_n - L_n if they are shorter than n (Theorem 48, proved by hand,
  arithmetic checked by `round_check.py`). For words on a balanced binary tree, the count is at most the geometric mean
  of the counts of the blocks at every depth (Theorem 50, proved by hand, by reflection as in the chessboard
  estimate), with arbitrary bijections between children (Corollary 51). Doubled words (two wires in every slot)
  have at most I_n ideals, and at most I_n - D_n if an optional swap is absent (computer-assisted through Theorem 196,
  with `reach8.py`). Changes of lists on both sides in which marked pairs that share a person never have consecutive
  values leave at most I_n - D_n stable matchings (Theorem 54, computer-assisted through Theorem 52). For fixed
  men's lists, a prescribed set of stable pairs is realizable exactly when two tests pass, and the largest count is then the
  ideal count of one word (Theorem 55, proved by hand). If one side keeps its Irving-Leather lists and at most
  three pairs are missing, the stable matchings are the Irving-Leather matchings that avoid them, so there are at most
  I_n - D_n, with the equality cases identified (computer-assisted, `holes3.py`); prescribed separated holes are realized
  exactly by explicit lists, and a single missing pair is counted exactly.
- **Recursive histories (Theorem 42, computer-assisted).** For histories built recursively from blocks of eight men by
  layers of swaps between halves (with a reach condition on inner blocks from n = 32 on), the only counts above
  I_n - D_n are I_n, I_n - 0.7 D_n and I_n - 0.9 D_n, all with every pair stable; at n = 16 these are 195,472, 191,720
  and 190,648. The family and the bound I_n for its histories of full cost are due to N. Abdul-Hadi (2026).
- **Conjecture.** I_n - D_n is the maximum with a missing pair at every power of two. It is proved here for the changes of lists above, for recursive histories, doubled words and separated marks,
  for histories of width at most n/6, and at order sixteen for split histories, histories with incomplete outer layers, histories with
  one missed swap and histories with ordered omissions of swaps under the comparison condition of Theorem 107 (computer-assisted). For every
  power of two n and 1 <= d <= n/4 there are histories with exactly 2d missing pairs and n/2 - d swaps in every maximal
  antichain whose counts keep the growth rate of I_n when d = o(n) (Proposition 75, proved by hand).
- **Opposite half orders at sixteen couples (Theorem 3, computer-assisted).** If the sixteen men and the
  sixteen women are split into two classes of eight, every man ranks the women of his own class first and every woman the
  men of the other class first (arbitrary preferences inside the classes), there are at most 195,472 stable matchings, and
  at most 190,112 if some pair is missing; both bounds are attained, and at 190,112 exactly two pairs are missing and the
  event order is that of the Irving-Leather history with one outer swap removed. The same bounds hold for every profile with one
  maximal chain whose partners change class once (Corollary 35). At order eight the corresponding statement and
  the completion on visited partners are due to N. Abdul-Hadi (2026).
- **Families near the Irving-Leather family (Theorems 43, 44, 45 and
  47, Corollary 46).** A stable family that shares more than I_n - D_n matchings with an aligned family
  equals it; one with a missing pair that shares more than I_n - 1.5 D_n matchings lies in an outer deletion family and
  is that family or has at most I_n - D_n - D_{n/2}^2 members (190,112 and 189,712 at sixteen), both sharp (proved by hand).
  At sixteen couples the same holds if more than 187,432 stable matchings are stable in one market with opposite half
  orders (computer-assisted), and subfamilies of such markets that omit a pair have at most 190,112 members.
- **Equality in recursive histories (Theorem 197, computer-assisted).** A recursive history with
  I_n ideals has the event order of the Irving-Leather history; one with deficient cost and I_n - D_n ideals is that
  order with one outer swap removed, with exactly two missing pairs.
- **Doubling with omissions (Theorems 207, 208 and 53).** Doubling any genuine
  history on eight slots, with arbitrary transfers and omitted swaps under a condition on their components, or repeated
  doubling of a seed that passes the record test with arbitrary omissions at every scale, gives at most I_n ideals and at
  most I_n - D_n with a missing pair.
- **Fifteen and sixteen couples (Theorem 62, computer-assisted).** Every market with sixteen men and sixteen women has
  at most 445,299 stable matchings, and with fifteen at most 189,234; bounds for 9 to 14 couples are given as well. At
  sixteen couples a profile whose graph of stable pairs is not connected has at most 189,234 stable matchings
  (Corollary 63). If a history of the profile (Proposition 6) has width at most six, the bound is 262,727, and 194,644 with at
  most 95 rotations (Theorem 64); at width seven it is 376,413, and 194,993 with at most 74 rotations (Theorem 65); at width
  eight it is 191,003 with at most 64 rotations (Theorem 66). So reaching 195,472 needs at least 96, 75 and 65 rotations at
  these widths, and at least 65 rotations in all cases (Corollary 67). Hence 190,112 <= H_16 <= M_16 <= 445,299 and
  195,472 <= M_16 (version 1.6 had 450,681; the author's unpublished drafts "Stable matchings at sixteen couples", version 21, obtain
  442,016 by a longer route that this paper does not contain and does not check).
- **Antichains at sixteen couples (Theorems 68 and 69, proved by hand).** For every order
  extending the event order of a history on n men, the numbers v_k of antichains of k events have a nonnegative integer
  expansion in fixed polynomials; at sixteen this gives v_7 >= 8 v_8, v_6 >= 5 v_7 - 20 v_8 and
  v_5 >= 2 v_6 - 5 v_7 + 15 v_8. Ten full layers (nine if three end layers are swaps) separate the events before and after
  them, and with nine full layers the error in the additive formula for the antichain polynomial is at most
  y^2(1+y)^2; with covering blocks the thresholds are eleven and ten; all thresholds are sharp.
- **General bound (Theorem 2).** Every market with n men and n women has fewer than 2.475842407^n stable matchings
  (proved by hand from tables of weights and further amounts whose finite comparisons are checked in exact rational
  arithmetic by `bound/verify.py`). The best bound by others is 2.575^n of N. Abdul-Hadi (17 December 2026), after 2.614^n
  by the same author; the proof uses Abdul-Hadi's branching on linked initial swaps (versions 1.0 to 1.3 proved 2.586559^n, version 1.4
  2.5268651^n, version 1.5 2.504227622^n, version 1.6 2.479088514^n). At order sixteen a profile with at most 160 stable
  pairs has at most 193,957 stable matchings, so a profile with more than 195,472 stable matchings, if one exists, has at
  least 161 stable pairs
  (Corollary 98, computer-assisted, `bound/few16.py`).
- **Companion paper.** "Stable Partners and the Growth of Stable Matching Counts" (https://doi.org/10.5281/zenodo.25332119,
  https://github.com/tatashbar/stable-partners-growth-stable-matching-counts) shows that a budget of B_n stable pairs keeps
  the exponential growth rate of the largest number of stable matchings exactly when B_n/n tends to infinity, and that a
  fixed cap on the number of stable partners of each person, even on one side only, strictly lowers it.
- **Balanced splits at sixteen couples (Theorem 73, computer-assisted).** For histories that split the men
  into two fixed groups of eight with one transfer layer between them (cycles of any length), the four largest counts
  are 195,472, 191,720, 190,648 and 190,112; above 190,112 every pair is stable, and the profiles attaining the
  missing-pair bound 190,112 are determined.
- **Completions (Proposition 74, proved by hand).** Deleting an end swap of the aligned Irving-Leather
  history on n = 2^k men leaves exactly (n + n^2/4)^2 - 1 completions with the prescribed stable pairs (63, 575 and
  6,399 at n = 4, 8, 16).
- **Growth.** If the conjecture held at infinitely many powers of two, the growth rate of the maximum number of stable
  matchings would equal that of the Irving-Leather construction.

## Limits

The computer-assisted proofs have not been formalized in a proof assistant. The conjecture is open from order sixteen on.
With exactly 63 stable pairs at most 247 stable matchings are possible; whether 247 is attained, and which counts below
248 occur at order eight, is not known; nothing is claimed about the second largest count at sixteen couples or above, except for recursive histories and balanced splits. A general
profile need not have a history with a layer of swaps that splits the men into halves, and the results at powers of two
do not bound such profiles by I_n - D_n. With more than three missing pairs opposite a fixed Irving-Leather side the
stable matchings need not be Irving-Leather matchings. The upper bounds at fifteen and sixteen couples
are far above the known lower bounds, hold at these orders only and give no bound on the growth rate; the theorems
for widths six, seven and eight exclude only histories with few rotations. The deficit histories are far from extremal for a given number of
missing pairs. The general bound rests on a fixed set of conditions; for the fixed numerical search that produced its tables the base
cannot go below 2.475842378; this is a limit of that calculation, not of the growth rate. The results at sixteen couples
on opposite half orders, on families near an aligned family and on separation concern restricted classes of histories or
profiles; none of them bounds a general profile at sixteen couples by 190,112.

## Changes from version 1.6

- Theorem 2: fewer than 2.475842407^n stable matchings (was 2.479088514^n). Section 13 has a revised proof with new
  ingredients: two complete layers on a double link, shared swaps, the allowance of Lemma 91, extra payments
  to parents (Section 13, grants), allowances on six labels (Lemma 94), meeting deductions by change number,
  and new tables (414 weights). Programs in `code/bound` replaced (new: `checkplus.py`, `grants.py`, `earn.py`,
  `exactfee.py`, `sixteen/run.py`, `testplus.py`, `testgrants.py`, `testfee.py`, `testtail.py`; `shortverify.py` is no
  longer used). At sixteen couples a profile with at most 160 stable pairs has at most 193,957 stable matchings (was 195,116
  with at most 159); a counterexample with a missing pair needs at least 159 stable pairs (was 158). Limit of the fixed
  search: 2.475842378 (was 2.479088455).
- Theorem 62: at most 445,299 stable matchings at sixteen couples (was 450,681), computer-assisted, with a
  fourth certificate in Proposition 174 (`code/eightcuts/verify_phi.cpp`, `fibers.py`, `w21.txt`) and
  triple caps 28,911, 29,036, 29,114 and 28,994 at 117 to 120 events (Lemma 143, `code/sixteen/triples`);
  the assembly is recomputed by `code/eightcuts/combine.py`. Width eight: at most 191,003 with at most 64 rotations (was
  192,255); with exactly 65 rotations at least 868 antichains of eight events and 64 events in them (were 817 and 62).
- New: Theorem 3 (opposite half orders at sixteen) with Corollary 35, Theorem
  197 (equality in recursive histories), Theorems 207, 208 and
  53 (doubling with omissions), Appendix K and `code/halves`; Theorems 43,
  44, 45, 47 and Corollary 46 (families near an aligned family),
  Appendix L and `code/overlap`; Theorems 68 and 69 (antichain expansion and
  separation), Appendix F and `code/separation`; a remark on further computer-assisted results of the author's unpublished
  drafts "Stable matchings at sixteen couples" (not proved here). Numbering: statement numbers from Theorem 3 on have changed.
- Not used by version 1.7 and not in this package: `shortverify.py` of version 1.6 and the files of the older forms of
  Section 13 named below as kept in versions 1.4 and 1.5 (`chain_histories.py`, `primal.py`, `fixed.py`, `limit.py` and
  their tables and outputs); to run them, use release 1.6, 1.5 or 1.4.

## Changes from version 1.5

- Theorem 2: fewer than 2.479088514^n stable matchings (was 2.504227622^n). Section 13 has a revised proof: stopped
  links (Lemma 75), payments through a fourth label (Lemma 78), a common strict future on five
  labels (Lemma 82), transfers on six labels (Lemma 83, computer-assisted) and a joint reverse credit for
  a child and its parent (Section 13.12), with new tables (295 weights). Programs in `code/bound` replaced (new: `checkdeep.py`,
  `checkcash.py`, `chaincheck.py`, `shortverify.py`, `payments.py`, `rank.py`, `checkshort.py`, `histories.py`, `special5.py`;
  `primal.py` and `chain_histories.py` are no longer used). At sixteen couples a profile with at most 159 stable pairs has at most
  195,116 stable matchings (was 192,718 with at most 148). Limit of the fixed search: 2.479088455 (was 2.504227590).
- Theorem 54: at most 450,681 stable matchings at sixteen couples (was 458,024), computer-assisted. New: Lemma
  129 (reserves and pair caps 3,076 and 3,084 at 119 and 120 events from the whole inclusive pasts of early
  events, `code/sixteen/rooted`), Lemma 130 (triple caps 29,098, 29,251, 29,301 and 29,267 at 117 to 120 events
  from the distribution of window sizes, `code/sixteen/windows`) and a third certificate in Proposition 161 with
  the exact number of two-element antichains for rotations of any length (`code/eightcuts/verify_exact.cpp`, `w1722.txt`).
  The largest value is now at 119 events. Width eight: at most 192,255 with at most 64 rotations (was 192,900); with exactly
  65 rotations at least 817 antichains of eight events and 62 events in them (were 796 and 60). Widths six and seven and the
  threshold of 65 rotations are unchanged.
- New: Theorems 37 and 38 on four-person blocks and groups (Appendix H,
  `code/groups`), Theorems 60 and 61 with Corollary 62 at sixteen couples
  (Appendix F, `code/widthfive`, `code/swaps`); `bound/few16.py` also prints the bound 189,225 for at most
  157 stable pairs. Numbering: statement numbers have changed.
- Kept from versions 1.4 and 1.5 and not used here: `chain_histories.py`, `primal.py`, `dual/mew_5sign.dat`, `fixed.py`, `limit.py`,
  `multipliers.txt` and `fixed-rows.txt` in `code/bound`, and `bound_primal.out`, `bound_fixed.out` and `bound_limit.out` in `results`.
  They belong to the older forms of Section 13; to run them, use release 1.4 or 1.5. The present `histories.py` is a new program, not the file of that name in version 1.4.

## Changes from version 1.4

- Theorem 2: fewer than 2.504227622^n stable matchings (was 2.5268651^n). Section 13 has a new proof with
  further payments (reduced gaps, children at second support four, support five, transfers within five labels)
  and new tables; programs in `code/bound` replaced. The bound at order sixteen with few stable pairs is recomputed
  with the new tables: at most 192,718 with at most 148 stable pairs (version 1.4: 192,099 with at most 142, which rested
  on the old table). Limit of the fixed search: 2.504227590. Version 1.4 contains the old Section 13.
- New Theorem 23 (Section 8.2): all profiles with at least 248 stable matchings at order eight, 4,920 classes,
  with the catalogue as a data file (`code/census`).
- New Theorem 58 and Proposition 59: balanced splits at sixteen couples and the completion count.
- New Appendix I with the proofs; programs and outputs in `code/census` and `results/census_*.out`.
- Numbering: statement numbers from Theorem 23 on have changed.
- Kept from version 1.4 and not used here: `histories.py`, `fixed.py`, `limit.py`, `multipliers.txt` and `fixed-rows.txt` in
  `code/bound`, and `bound_fixed.out` and `bound_limit.out` in `results`. They belong to the old Section 13 and its weights; to run
  them, use release 1.4.

## Changes from version 1.3

- Theorem 2: fewer than 2.5268651^n stable matchings (was 2.586559^n), below the bound 2.575^n of Abdul-Hadi
  (2026p, new reference). Section 13 is new: branching on linked initial swaps, a donor lemma, accounting for both
  time directions, and an induction criterion checked for a table of 282 weights; programs `code/bound/verify.py`,
  `linkcheck.py`, `weights.txt`, `histories.py`, `fixed.py`, `limit.py`, `few16.py`, which replace `verify.py`,
  `conditions.py`, `independent.py`, `check_four.py`, `universal.txt` and `sixteen.txt` (mpmath is no longer needed).
  The two limits of the conditions (2.5268650 and 2.503894) are stated in Section 14. The second statement of
  Theorem 2 and Corollary 71 are recomputed with the new table: at most 192,099 stable matchings with at most
  142 stable pairs at order sixteen (was 192,545 with at most 123). Version 1.3 contains the old Section 13.
- Theorem 51: at most 458,024 stable matchings at sixteen couples (was 476,139), by caps for complete histories
  (Lemma 113, `code/sixteen/complete/check.py`), a budget for skipped participants (Proposition 143) and two
  certificates with retained links (Proposition 144, `code/eightcuts/verify_general.cpp`, `verify_swaps.cpp`);
  `combine.py` checks the arithmetic exactly. Width eight: at most 192,900 with at most 64 rotations (was 191,956 with
  at most 63); at least 65 rotations are needed for 195,472 (was 64), Corollary 56.
- Section 9.8: new Theorem 38 (full layers, `round_check.py`), Theorem 40 (reflection along a tree)
  with Corollary 41, which replace the corollary on cube walks; Theorem 43 now asks only that marked pairs
  sharing a person never have consecutive values (`incident.cpp`); new Theorem 44 (prescribed support with one
  side fixed, `support.py`). New references: Abdul-Hadi (2026n, 2026o).
- New Corollary 22: with exactly 63 stable pairs at order eight at most 247 stable matchings
  (`spectrum_check.cpp` at cost 55, outputs `results/spectrum_check_cost55_0.out` and `_1.out`).
- The companion paper "Stable Partners and the Growth of Stable Matching Counts" is cited in the abstract, the
  introduction, Section 12 and the limits.
- Numbering: see the theorem list above; statement numbers from Section 9.8 on have changed.

## Changes from version 1.2

- Theorem 47: at most 476,139 stable matchings at sixteen couples (was 489,284). New Lemmas 108 to 110 bound the
  triples of complete swap histories with many events (the triple caps at 120 events are now 29,837, 30,069 and
  30,188 at widths six, seven and eight, with 44, 45 and 45 witnesses); the certificate at sixteen couples now carries
  a density entry for antichains of eight events (Lemmas 137, 138, Proposition 139, five certificates checked by
  `code/eightcuts/verify_density.cpp`, which replaces `verify_eightcuts.cpp` with `w8.txt` and `groups8.txt`); cuts
  through sibling blocks give at most 1,753 antichains of eight events with at most 55 gates (Lemma 145, Propositions
  146 and 147, `bound.py`); histories with 56 gates have at most 203,329 stable matchings (Theorem 148, Lemmas 149 to
  152, `code/covered`). The lemma on short gate sequences of version 1.2 is no longer needed.
- Widths six, seven and eight: 262,727, 376,413 and 191,956 with at most 63 rotations (were 263,953, 377,546 and
  194,901); at 64 rotations at least 785 antichains of eight events and 60 events in them (were 693 and 56). The
  numbers of rotations needed for 195,472 (96, 75 and 64) are unchanged.
- New Theorem 35 (rigidity of the first eight entries, `code/top_rigidity.py`, tests `rigid_tests.py`) with its proof
  in Appendix F.5.
- New Section 9.8 with Theorems 37 and 39 to 42 and Corollaries 38 and 43 (words on a cube, cube walks, doubled words,
  spacing, at most three holes, separated holes, one missing pair), with proofs and the participation estimate
  (Theorem 164, Lemmas 165 to 168) in the new Appendix H; programs `code/reach8.py`, `doubled4.py`, `holes3.py`,
  `check_profiles10.cpp`. New references: Abdul-Hadi (2026m) and Biskup (2009). The programs appendix is now
  Appendix I.
- Numbering against version 1.2: statement 35 is now 36, statements 36 to 99 are now 44 to 107, 100 to 125 are now
  111 to 136, 126 to 131 are now 139 to 144, 133 is now 147 and 134 to 144 are now 153 to 163; Lemma 132 of version
  1.2 is removed.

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

See `code/README.md`: Python programs with `python3 -I code/<name>.py`; C++ programs with g++ or with Microsoft C++
(`code\build.bat <name>`; the programs in `code/fifteen`, `code/sixcuts`, `code/sevencuts`, `code/eightcuts`, `code/halves` and `code/overlap` with the `build.bat` in their folder); `code/halves/triples.py` needs NumPy; the C# program with `dotnet run -c Release -- 8 0` in `code/csharp`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the AI systems were used to derive and check the proofs, to write the programs, to run the computations and to draft the text. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

## Licence

Paper and saved outputs: CC BY 4.0. Programs: MIT. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *The Cost of a Missing Stable Pair. 248 Stable Matchings at Order Eight, and Fewer than 2.475842407^n in General.* Version 1.7, 17 December 2026. https://doi.org/10.5281/zenodo.25308639 (all versions); https://github.com/tatashbar/cost-of-a-missing-stable-pair. See `CITATION.cff`.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
