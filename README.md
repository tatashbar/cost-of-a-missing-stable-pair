# The Cost of a Missing Stable Pair

Tohid Atashbar. Version 1.0, 16 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25308639 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25308640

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
- **Powers of two (Theorem 3, computer-assisted base).** Changing one preference list of the Irving-Leather profile with
  I_n stable matchings leaves at most I_n - D_n, where D_n is the product of the counts at the smaller powers of two;
  exactly n - 1 changes of a given list attain it. A profile with two missing pairs and I_n - D_n stable matchings exists
  at every power of two.
- **Conjecture.** I_n - D_n is the maximum with a missing pair at every power of two. It is proved here for histories of
  width at most n/6, and at order sixteen for split histories, histories with incomplete outer layers and histories with
  one missed swap (computer-assisted). At order sixteen, 190,112 <= H_16 <= M_16 <= 905,426.
- **General bound (Theorem 2).** Every market with n men and n women has fewer than 2.586559^n stable matchings;
  at order sixteen at most 905,426, and at most 192,545 with at most 123 stable pairs. This refines the method of
  N. Abdul-Hadi (2026), who proved 2.614^n and 1,032,648.
- **Growth.** If the conjecture held at infinitely many powers of two, the growth rate of the maximum number of stable
  matchings would equal that of the Irving-Leather construction.

## Limits

The computer-assisted proofs have not been formalized in a proof assistant. The conjecture is open from order sixteen on.
Whether 248 is attained with exactly 63 stable pairs is not determined.

This is work in progress; the latest version is kept at https://github.com/tatashbar/cost-of-a-missing-stable-pair and on Zenodo.

## How to run

See `code/README.md`: Python programs with `python3 -I code/<name>.py` (the second check of the general bound: `python3 -I code/bound/conditions.py code/bound`, needs mpmath); C++ programs with g++ or with Microsoft C++
(`code\build.bat <name>`); the C# program with `dotnet run -c Release -- 8 0` in `code/csharp`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the AI systems were used to derive and check the proofs, to write the programs, to run the computations and to draft the text. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

## Licence

Paper and saved outputs: CC BY 4.0. Programs: MIT. See `LICENSE`.
