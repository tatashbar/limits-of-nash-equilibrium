# Exact small-game laboratory

The calculations are finite diagnostics. They do not establish new impossibility results for continuous domains.

## Reproduction

Use Python 3.10 or later with its standard library. The recorded run used Python 3.12.16. From this folder, run

```sh
python3 -B check_lab.py
```

This regenerates all data in a temporary directory, compares the uncompressed tables with the included files, runs the independent checks described below, and verifies the finite Lipschitz calibration. On the reference machine the full test took about ten seconds. Leave Python assertions enabled. To generate new tables separately or run the finite test on its own, use

```sh
python3 -B exact_lab.py --out fresh
python3 -B finite_lipschitz.py
```

## Coverage

| Family | Payoff alphabet | Labeled games | Orbits | Orbits with a continuum | Largest finite Nash count |
|---|---|---:|---:|---:|---:|
| 2 by 2 | quarters including endpoints | 390,625 | 49,225 | 22,795 | 3 |
| 2 by 3 | 0 and 1 | 4,096 | 430 | 391 | 3 |
| 3 by 3 | 0 and 1 | 262,144 | 4,172 | 3,993 | 7 |
| Three symmetric players with binary actions | halves including endpoints | 729 | 378 | 180 | 9 |

Every bimatrix game in each alphabet is included. Orbits use independent row and column permutations and, for square games, exchanging the players with transposition. Each representative is the lexicographically first concatenated pair of payoff arrays. Burnside's formula gives a second count by summing the alphabet size to the power of the number of cycles on the two arrays, over all relabelings, then dividing by the group size. The anonymous family uses common action names and payoff functions of own action and number of opponents playing 1. Its orbits use player permutations and simultaneous reversal of the binary action names. This is a specified subgroup, since independent name changes need not preserve anonymity. Reversal pairs a six-digit string with its reverse, giving (729 + 27)/2 orbits.

## Table format

The files under `tables/` are gzip-compressed ASCII CSV with headers. Preserve the strings in `a` and `b`, including leading zeros. Read each digit as an integer divided by `den`. In bimatrix games both arrays are row-major in the same orientation. In anonymous games `a` records action 0 and `b` records action 1, each indexed by the number of opponents choosing 1, from 0 through 2. Each row gives one representative, its orbit size and its complete equilibrium set. The count `inf` means a continuum. The summary file gives both weighted and unweighted histograms.

- `R_max` is maximum unilateral regret over **all** independent profiles. For any fixed pure deviation, the gain is multiaffine in the original mixed strategies, so it attains a maximum at a pure profile. Maximizing over deviations gives the largest own-action payoff range at fixed opponents.
- `R_uniform` and `W_uniform` are evaluated at independent uniform strategies. Welfare is the mean across players.
- `W_star` is the highest Nash welfare. `E_uniform` is the positive part of its excess over uniform welfare. `B_uniform` is the positive part of the best common payoff increment over the uniform profile at any Nash equilibrium.
- The `cells` column lists a union of closed sets separated by semicolons. Overlap is intentional. For bimatrix games, `I/J=X|Y` gives zero-based allowed support indices followed by two vertex lists. The cell is the Cartesian product of their convex hulls. Commas separate vertices. Periods separate integer coordinates of a single vertex. Divide the coordinates by their sum. For example, `01/01=1.1|1.1` gives uniform mixing by each player. For anonymous games a cell gives three probabilities of action 1, including all permutations. A standalone asterisk represents the whole unit interval and expressions such as `1/4+1/4*sqrt(5)` are exact algebraic numbers.

## Why the bimatrix computation is exhaustive

For each nonempty pair of action sets I,J, take X to be the probability vectors supported inside I that make all columns in J best replies. Define Y analogously. Every profile in X times Y is Nash. Every equilibrium occurs for its actual supports. Permitting zero probabilities on listed actions ensures that closed cells include their boundaries.

For an opponent vector with k allowed entries there is one normalization equation. A vertex is pinned down by k-1 further independent tight homogeneous constraints, selected from equality of supported best replies, weak comparisons to outsiders and nonnegativity. For k at most three, use a unit vector, a perpendicular or a cross product, normalize to sum one and check every constraint. Every nonempty such polytope has a vertex. A polytope with two distinct vertices gives a continuum if the other factor is nonempty. When all cells are points, count their union after removing repeats.

On each cell, the row payoff is the payoff to a fixed action of I against Y alone. The column payoff depends on X alone. Their maxima can be attained together at a vertex pair. That pair maximizes both welfare and the smaller of the two gains over any fixed reference profile within this cell. The best values over the union give the two reported benchmarks.

## Why the anonymous computation is exhaustive

Write d = b - a in integer grid units. Against opponents choosing 1 with probabilities x,y, the payoff difference for choosing 1 over 0 is

```text
F(x,y) = A + H(x+y) + Cxy,
A = d[0], H = d[1]-d[0], C = d[0]-2d[1]+d[2].
```

The conditions for playing 0, mixing in the interior, and playing 1 are respectively F ≤ 0, F = 0 and F ≥ 0. Enumerate the number of interior mixers and then take the closures of the accepted boxes. All formulas include player permutations.

1. With no mixers and k ones, check d[k-1] ≥ 0 if k > 0 and d[k] ≤ 0 if k < 3.
2. With one mixer and k pure ones, d[k] = 0. Existing pure ones require d[k-1] ≥ 0 and existing pure zeros require d[k+1] ≤ 0. These tests follow by canceling the positive probability of one of the mixer's actions. The mixer can then use any probability.
3. With two mixers and pure opponent s, each mixing probability t must solve (1-t)d[s] + t d[s+1] = 0. Opposite signs force one common value, followed by the pure player's sign test. If both coefficients vanish, the pure player's difference is d[2]xy for s = 0 or d[0](1-x)(1-y) for s = 1. The sign condition either admits the entire square or precludes its interior. Boundary points are covered by previous cases.
4. With three mixers, all three pairwise differences F vanish. Equal probabilities solve one quadratic. If x and y differ, subtracting F(x,z) and F(y,z) forces H + Cz = 0. For C nonzero this gives z = -H/C and A C = H squared. The equation F(x,y) = C(x-z)(y-z) = 0 forces a second copy of z and allows the remaining coordinate to vary freely. For C zero the unequal case requires H = A = 0. When d vanishes identically the entire cube qualifies.

The roots and comparisons are exact. An irrational quantity is stored as a rational plus a rational times the square root of a nonnegative integer. Signs reduce to comparisons of rational squares after checking signs of the two terms. The code checks compatibility of nonrational fields at every operation. Within a game the symmetric roots use one discriminant. The only other potential irrational candidates, below, occur when two free mixers rule out irrational symmetric roots.

Welfare is multiaffine on each box, so its maximum occurs at a vertex. For the common improvement benchmark, symmetry gives equal uniform reference payoffs. It remains to maximize the minimum payoff on each box.

- A single free coordinate gives a lower envelope of three affine functions. Test endpoints and pairwise intersections.
- Two free coordinates x,y and one fixed s give the two free players' payoffs g(y), g(x) for one affine g. If g is constant, maximize the remaining bilinear payoff at a corner. Otherwise complement both coordinates if needed to make g increasing and impose x ≤ y by symmetry. At each x the smaller of the free payoffs is g(x), and the fixed player's payoff is affine in y. It suffices to test y = x and y = 1. On each edge or diagonal, maximize the smaller of g(x) and a polynomial of degree at most two. Include endpoints, intersections and any stationary point of that polynomial.
- When all coordinates are free, each player's payoff is the same symmetric bilinear polynomial h evaluated at the other two probabilities. The maximum minimum payoff equals the diagonal maximum of h(t,t). To see the upper bound, write h(x,y) = D + E(x+y) + Kxy. If K ≥ 0 then h(x,y) ≤ (h(x,x)+h(y,y))/2. If K < 0 and the vertex t = -E/K is outside the interval, h is monotone in each coordinate with the same direction. Otherwise two of the three probabilities lie on the same side of t. Their payoff expression h(x,y) = h(t,t) + K(x-t)(y-t) is at most h(t,t). Diagonal play attains the bound.

## Independent checks and their limits

The test directly evaluates every recorded bimatrix vertex pair, checks every unilateral pure deviation, and recomputes best welfare and common improvement. On the full 2 by 2 grid it also constructs a separate sign partition of each strategy coordinate using the other player's indifference point. The breakpoint denominators are at most eight. In units of 1/1680 all breakpoints and interval midpoints are integers. The test verifies that every recorded interval endpoint is a breakpoint or simplex endpoint and that the rectangle union agrees with direct best responses on every partition face and open cell.

For anonymous games the test checks every profile whose probabilities are multiples of a quarter against the stored union. It also checks the welfare and common improvement bounds at these profiles. The proof of completeness, including for off-grid probabilities and irrational roots, is the support analysis above. The larger bimatrix grids use the support proof and vertex checks without an independent enumeration of all cells.

## Finite Lipschitz calibration

Take two players with binary actions. Each receives 1/2 + t from action 1 and 1/2 - t from action 0 independently of the other player. Use all 33 values t = j/32 for integers j from -16 through 16. Payoff distance is |s-t| and strategy distance is the maximum absolute difference of action-1 probabilities. For each player an allowed regret gives an interval [l(t),u(t)] of admissible probabilities. The script checks l(s) ≤ u(t) + L|s-t| for every ordered pair. These inequalities are sufficient because the maximum over s of l(s) - L|s-t| defines an L-Lipschitz admissible choice.

At each pair ±t with t positive the sum of the two regrets of either player is at least 2t(1-2Lt). Thus the optimal worst regret equals the maximum of t-2Lt² over nonnegative grid points. Both players choosing 1 with probability 1/2 + Lt clipped to [0,1] attain the bound. At L = 2 the exact cost is 1/16, witnessed by ±1/8. At L = 16 the grid cost is zero, although the full interval cost is 1/128 by using the same pair argument and construction with t = 1/64. This illustrates why finite feasibility cannot certify feasibility on an interval. The calibration is separate from any novelty claim.
