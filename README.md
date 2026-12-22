# The Limits of Nash Equilibrium: Stable Prediction, Sharp Thresholds, and Public Signals

**Work in progress.** This text is still being revised. The latest version is always in this repository: check here for updates.

Tohid Atashbar. Version 1.1, 22 December 2026. Not yet peer reviewed.
DOI (all versions): [10.5281/zenodo.25531531](https://doi.org/10.5281/zenodo.25531531). Version 1.0: [10.5281/zenodo.25531532](https://doi.org/10.5281/zenodo.25531532). Version 1.1: [10.5281/zenodo.25532024](https://doi.org/10.5281/zenodo.25532024).

## What this is

The text (`paper/limits_of_nash_equilibrium.pdf`, with its LaTeX source in the same folder: one file, with the figure drawn inside and the reference list inside), the programs that check its finite parts and numbers (`code/`), the script `run_all.py` that runs all checks, the expected output `test-results.txt`, and `CLAIMS.md`, which lists the claims with their statement numbers and limits.

## The question

A prediction can be an equilibrium at each payoff table and still change abruptly when payoffs move. We ask which combinations of regret, welfare loss and stability are achievable by a single forecasting rule. On the full $2\times k$ payoff cube, $k\ge2$, a continuous independent forecast exists exactly when the regret budget exceeds $1/8$. The lower bound uses a path announced by Neyman (2026a) and treated in Atashbar (2026a). With two actions per player and any even number $n$ of players we find the sharp regret threshold; at every strictly larger budget the smallest worst welfare loss is $1-2^{1-n}$ (computer-assisted for small populations). We also determine the simultaneous regret and welfare optima at every finite Lipschitz bound for the binary bimatrix cube (computer-assisted). A public draw permits arbitrarily small losses. On the $2\times2$ cube the regret threshold for two signals is asymptotic to $(1-2\tau)^3/54$ as the welfare budget $\tau$ increases to $1/2$. Close to $\tau=1/2$ the transition is exact and algebraic, on a one-sided neighborhood whose width the proof does not determine. For arbitrary lists the general-sum signal requirement at high accuracy has the order of the number of pure outcomes, for fixed active player count at least two. There is a limit to general formulas. When a family of games is part of the input, even deciding whether three or four signals are needed can be undecidable. We give reductions for welfare loss, regret and public randomness, including fixed-format convex polytopes. We distinguish this problem from the open full-cube classification by action counts. The results have not yet been peer reviewed.

## What the text shows, in plain words

A forecaster must name an equilibrium, or a nearly optimal profile, for every game in a family, and the forecast should not jump when payoffs change a little. The text measures what this stability costs.

1. **Independent play.** On the full family of two-player games with two actions each, a stable forecast of independent play exists exactly when players may lose more than 1/8 by not best responding; at any larger tolerance the best welfare loss is 1/2 (Theorems 8.1 and 8.2; the Lipschitz version is computer-assisted). The cutoff 1/8 holds for two rows and any number of columns (Theorem 8.9). For any even number of players with two actions each, the exact cutoff and the best loss $1-2^{1-n}$ are given (Theorems 8.6 and 8.7; computer-assisted for small populations). For odd numbers of players only bounds are given.
2. **Public draws.** If all players see a common random draw, the forecast can be stable with arbitrarily small regret and welfare loss (Theorems 3.1 and 7.1). The text counts how many draw outcomes are needed: sharp counts at high accuracy for two rows (Theorem 12.3), the order of the number of pure outcomes for general lists (Theorem 12.9), and, for two-by-two games, a cubic law $(1-2\tau)^3/54$ for the border between two and three outcomes (Theorem 12.6). Near welfare loss 1/2 the border is exact and algebraic (Theorem 12.7), but only on an interval whose width the proof does not determine.
3. **Five tests for public randomization.** Five simple tests determine exactly which outcome laws a public draw over approximate equilibria can produce (Theorem 11.2), with a measure of how far these laws are from independent play (Proposition 11.4).
4. **General formulas fail for given families.** When the family of games is itself part of the input, no single algorithm can compute these optima, even under promised gaps; deciding whether three or four draw outcomes are needed is undecidable (Section 13). This rests on a known undecidable problem: whether a map into the two-sphere extends (Čadek et al., 2014).

**Limits.** Payoffs are scaled to [0,1]; regret is measured after the draw is seen; welfare loss is measured before the draw, against the best Nash equilibrium. The results concern continuous choice across games; at a single game an efficient Nash profile always exists. Open: the cutoff for odd numbers of binary players, the full welfare frontier for two rows and more than two columns without the anchor assumptions, the whole two-versus-three curve, and formulas for full payoff cubes indexed by action counts (Section 13 says nothing about these). The width of the interval in Theorem 12.7 is not determined. The proofs have not been formally verified. `CLAIMS.md` and Appendix B of the text give the full list.

## What is known and is used as such

The lower bound 1/8 comes from a path announced in a seminar abstract by Neyman (2026a) and treated, with its Lipschitz formula, in the author's earlier text [Nash's Early Papers Revisited](https://github.com/tatashbar/nash-early-papers-revisited) (Atashbar, 2026a, Section 11). That public correlation amounts to lotteries over Nash equilibria is taken from Kline and Tamer (2024) and Lovo and Tomala (2015). The undecidability results use the theorem of Čadek, Krčál, Matoušek, Vokřínek and Wagner (2014). The title is close to that of the author's earlier text [The Predictive Limits of Nash Equilibrium](https://github.com/tatashbar/predictive-limits-of-nash-equilibrium) (Atashbar, 2026b), which asks how well an observer of early play can predict the selected equilibrium on coordination networks; this text asks how well one rule can choose an equilibrium forecast across all games of a payoff domain. Appendix A of the text compares the results with these and other sources.

## How to check

From the repository root, with Python 3.10 or later and SymPy 1.14.0 (`requirements.txt`; the other programs use only the standard library), no network needed:

    sha256sum -c SHA256SUMS
    python3 -B run_all.py

On Windows use `python -X utf8 -B run_all.py`. Keep assertions enabled (never `-O`). The run takes about two minutes. It runs seventeen programs in turn; the last one, `code/lab/check_lab.py`, rebuilds the four finite game tables in temporary storage and compares them with the stored tables in `code/lab/tables/`. The last line of a complete run is `All checks passed.` The expected output is in `test-results.txt`; the order of entries within the printed histograms can vary.

One change was made to the programs for version 1.0 (none since): `code/lab/exact_lab.py` now writes `summary.json` with Unix line endings (`newline='\n'`), so that the byte comparison in `code/lab/check_lab.py` also passes on Windows. No other program changed.

| Program | Task |
|---|---|
| code/thresholds.py | Encloses population regret cutoffs, tests signal regions and compares 60 contact calculations with the explicit bounds. |
| code/check_mixed.py | Certifies the mixed constraints in Theorem 8.7 and Corollary 8.8 by rational interval subdivision. |
| code/check_anchors.py | Certifies the two-row anchor inequality of Proposition 8.12 on 1,225 boxes. |
| code/check_twothree.py | Tests 500 boundary rectangles and 7,842 edge projections for the cubic law. |
| code/check_contact.py | Checks the symbolic contact, threshold, winding and convexity identities in Theorem 12.7. |
| code/check_reductions.py | Checks the matching gap algebra, 1,170 rational cylinder inputs and diagonal constants (Section 13). |
| code/check_fixed.py | Tests eight parameter settings, 88 switch examples and 208 auxiliary-game comparisons from Theorem 13.8. |
| code/check.py | Verifies all 19 initial polynomial boxes for Theorem 8.2; certifies denominator signs and Bernstein coefficients by integer arithmetic. |
| code/binary_frontier.py | Evaluates Theorems 8.1 and 8.2 by exact radicals and tests the joint feasibility of given budgets. |
| code/check_revision.py | Tests two-label averaging, the public versus private law, majority overlaps, square and triple identities, and payoff tables for unequal action lists. |
| code/check_binarysignals.py | Tests the two-row equilibrium lists, rank, gate constants, sign patterns and welfare ties (Theorem 12.3). |
| code/frontier.py | Recomputes the finite optimum by vertex enumeration and the segment optimum by scalar formulas (Section 4). |
| code/check_global.py | Checks exact critical laws, rational square-root forecasts, unilateral improvements, modular supports and clone lifts. |
| code/check_joint.py | Evaluates the matrices of Section 4 directly under all relevant relabelings. |
| code/check_repair.py | Tests all binary deviation maps, implementation after each public signal, the TV slope and the jump in Figure 1. |
| code/check_unanimity.py | Tests rational instances of binary unanimity for populations through 40. |
| code/lab/check_lab.py | Rebuilds the finite game tables, checks equilibrium cells and values, and the finite slope test (Appendix B.1). |

The programs also have optional command-line modes (for example `python3 -B code/thresholds.py --players 10` or `python3 -B code/binary_frontier.py --L 1 --eps 1/5 --tau 13/25`); these were not rerun for versions 1.0 and 1.1. Run alone without `--out`, `code/lab/exact_lab.py` writes into its own `tables` folder and overwrites the stored tables; `run_all.py` does not do this.

## What has no program behind it

The programs test finite parts, constants, identities, certificates and examples. Four proofs use finite arithmetic certificates: Theorems 8.2 and 8.7, Corollary 8.8 and Proposition 8.12. The following rest on the written proofs alone: Theorems 2.2, 2.5 and 2.6, Corollary 2.7, Propositions 3.2 and 3.3, Theorem 7.1 (apart from the finite grid example), Propositions 7.2 and 7.3, Theorem 8.9, Propositions 8.3, 8.4 and 8.10, Theorems 9.1 to 9.4, Corollary 9.5, Proposition 10.1, Theorem 10.2, Theorem 11.2 (only Lemma 11.1 and one example are tested), Proposition 11.4, Theorem 12.8, and the undecidability parts of Theorems 13.3, 13.5, 13.6 and 13.8 (only their finite algebra is tested). No program can establish the continuous or undecidability statements themselves.

To rebuild the PDF: `pdflatex` three times on `paper/limits_of_nash_equilibrium.tex` (standard packages, including TikZ).

## How this work was carried out

The modeling work in this text was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI) and Claude Fable 5.2 (Anthropic), along with his own AI modeling tool, Economic Modeling Studio ("The Studio"), https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The author chose the problem, directed the work at each stage, decided which results to pursue and set the standards of verification. Under that direction the results, their proofs, the programs and the first version of the text were obtained with Astra, building in part on the author's earlier text (Atashbar, 2026a, Section 11). Separate checks were then made with Claude Fable 5.2: separate readings of the proofs, one for each part of the text; a rerun from a copy of every check of `run_all.py`; and a comparison of the cited results with their sources. These led to the corrections listed in Section 14 of the text. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments in separate readings and corrected them where needed. The author is responsible for the content and for any errors. The results have not yet been peer reviewed.

See the section of that name in the text.

The views expressed in this text are those of the author and do not necessarily represent the views of the IMF, its Executive Board, or IMF management.

## Licence

Text, tables and saved outputs: CC BY 4.0. Programs: MIT. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *The Limits of Nash Equilibrium. Stable Prediction, Sharp Thresholds, and Public Signals.* Version 1.1, 22 December 2026. https://doi.org/10.5281/zenodo.25531531 (all versions); https://github.com/tatashbar/limits-of-nash-equilibrium. See `CITATION.cff`.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
