# The Limits of Nash Equilibrium: Stable Prediction, Sharp Thresholds, and Public Signals

## Claims and limits (version 1.0, 22 December 2026)

The results below are claims of the text `paper/limits_of_nash_equilibrium.pdf`. The proofs and the checks by program have not been formally verified in a proof assistant. The text has not yet been peer reviewed. Statement numbers refer to version 1.0.

| Research question | Answer and scope | Location |
|---|---|---|
| Joint regret and welfare | Exact simultaneous optima on the full two-by-two cube for each Lipschitz bound (computer-assisted). With continuity only the cutoff 1/8 is strict and every larger tolerance has optimal loss 1/2. | Theorems 8.1 and 8.2 |
| Even binary populations | Exact regret cutoff and optimal loss at every feasible continuous budget (the loss is computer-assisted for small populations). Sharp log-odds slope formula. Explicit ordinary slope bounds. | Section 8 (Theorems 8.6 and 8.7) |
| Odd binary populations | Cutoff bracketed by adjacent even populations. Optimal loss above the next even cutoff for at least five players. | Section 8 (Corollary 8.8) |
| Two rows and rectangles | Strict 1/8 cutoff for all 2 by k. Sharp high-budget plateau and a matching intermediate value with two welfare anchors and symmetry. | Section 8 (Theorems 8.9 and 8.11, Proposition 8.12) |
| Arbitrary budgets | Exact limits of finite optimization tests at fixed modulus, including signal counts. A common modulus code handles continuity alone. Finite brackets for Lipschitz rules and one sequence for the whole closed region of approachable budgets. | Theorems 9.1 to 9.3 |
| Strict feasibility | Semialgebraic witnesses on compact semialgebraic domains. Signal counts on positive tolerance rays have only finitely many changes. | Theorem 9.4 and Corollary 9.5 |
| Vanishing regret | Limit tests on compact domains. Finite branch selection, and a power rate on compact semialgebraic domains with finite Nash sets (the rate is claimed only there). | Proposition 10.1 and Theorem 10.2 |
| Replacement | Five tests determine the whole public law correspondence. Each test is independent for tolerance below one. At exact Nash all accepted laws are independent precisely when at most one marginal varies. | Theorem 11.2 and Corollary 11.3 |
| Quantitative recovery | Pairwise marginal diameters govern the distance to independence. Positive tolerance yields a nonproduct law whenever at least two players are active. | Proposition 11.4 |
| Public randomness | Sharp high-accuracy counts for two rows. General signal order for unequal lists. | Theorems 12.3 and 12.9 |
| Intermediate accuracy | Explicit two-versus-three regions and a sharp cubic law. The transition is exact and algebraic, including the endpoint, only near loss 1/2, on a one-sided neighborhood whose width the proof does not determine. | Theorems 12.6 and 12.7 |
| Arbitrary specified families | A uniformly computable formula is impossible for continuous selection. Three versus four signals at fixed positive budgets and the entropy gap are undecidable. The undecidability is imported from the extension problem for maps into the two-sphere (Čadek et al., 2014). | Section 13 |
| Convex families | Undecidability on full-dimensional convex rational polytopes with fixed action lists. The two budgets in the public problem depend on the input. | Theorem 13.8 |
| Open issues | Sharp formulas on all full cubes, including the odd binary regret cutoff, the entire intermediate two-row welfare frontier without the anchor assumption, and the entire two-versus-three curve. No explicit neighborhood width is claimed. The results of Section 13 say nothing about the full payoff cubes indexed by action counts. | Sections 8, 12, 13 and Appendix B |

## Further results and their status

| Status | Result or remaining problem | Location |
|---|---|---|
| PROVED | Exact finite-orbit joint frontier for every slope, symmetry and regret budget. A family of nondegenerate potential games and a 2 by 3 extension with stated slope conditions. | Section 4 (Theorems 4.1 and 4.2) |
| PROVED | An entire open ball of normalized general-sum games suffers a lower bound. At radius 1/25000 the worst loss on the four balls is between 0.20572375 and 0.206819 (the upper value is checked by `code/check_joint.py`; the lower value rests on the proof, with its arithmetic checked by hand). | Section 4.1 |
| PROVED | Global continuous welfare infimum, necessary and sufficient attainment criterion, algebraic test and optimal orders of the slope penalty. Welfare alone extends to general-sum games. | Section 2 |
| PROVED | Exact continuity cost subject to an efficiency cap along a nondegenerate path. General support-branch limit on connected compact nondegenerate bimatrix sets. | Sections 4.4 and 7.2 |
| KNOWN | Anti-coordination, perturbation, majority path, solvable games and zero-sum controls. | Sections 1 and 7, Appendix A |
| PARTIAL | The full binary theorem gives the matching path infimum. The segment result in Neyman's seminar abstract (Neyman, 2026a) is not verified here. No priority is claimed for the path constant. | Appendix A |
| PROVED | Sharp limiting projected Hausdorff defect on all near expansions of the stated reduced path. The rule is upper hemicontinuous at fixed format and exact under clone projection. | Section 6 |
| DISPROVED | Under the simultaneous caps of Theorem 6.1, every base and approximate expansion can be matched with vanishing uniform defect. | Theorem 6.1 |
| UNRESOLVED | General characterization for arbitrary reduced games and tolerance levels. | Appendix B |
| PROVED | At high accuracy, the minimum public signal count on every common-payoff cube is the product of all counts except the largest. This holds for any positive conditional tolerance. | Section 3 |
| PROVED | All-player binary unanimity correlation cost and the exact two-player path threshold. Public and private values agree in the stated cases. | Sections 5.1 to 5.3 |
| PROVED | Lipschitz public forecast on the general-sum cube with conditional regret and welfare loss both of inverse-linear order. | Theorem 7.1 |
| DISPROVED | Zero conditional regret can be imposed on a continuous outcome law on every nontrivial full game cube. | Section 3 |
| PARTIAL | Comparison with the literature: priority remains provisional. | Appendix A |

## Main checks against failure

- The global lower bound allows asymmetric rules and uses only continuity. A small-game symmetry counterexample could not prove that statement.
- A best Nash outcome can disappear at a tie. The public mesh construction maximizes over a ball that always includes the game being predicted.
- The clone proof selects a perturbation keeping a lifted efficient equilibrium strict. This protects the comparison payoff.
- The private-regret lower bound allows every recommendation-dependent deviation. The public upper construction is checked at each realized signal.
- The finite tables retain unions of equilibrium cells. A value at one selected equilibrium cannot stand in for best Nash welfare.
- The finite Lipschitz test explicitly shows where grid feasibility gives a false continuum prediction.
