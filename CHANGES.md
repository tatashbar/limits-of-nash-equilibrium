# Changes

## Version 1.1 (22 December 2026)

- **Text.** Layout only: plain page style as in the author's other texts, with no running heads, no footer line and no colour; the table of main results is now at the end of the introduction. No statement, proof, number or reference changed. Section 14 gains a short paragraph on these changes.
- **Programs.** Unchanged.

## Version 1.0 (22 December 2026)

First public version of "The Limits of Nash Equilibrium: Stable Prediction, Sharp Thresholds, and Public Signals". Not yet peer reviewed.

- **Text.** Sections 1 to 13, Appendices A and B, and Section 14 ("How this work was carried out", with the account of the checks, the corrections they led to, and what rests on programs and what does not). The figure is drawn inside the LaTeX source, and the reference list is inside the same file.
- **Programs.** `code/` (sixteen Python programs and the finite game laboratory `code/lab/` with its stored tables), run by `run_all.py`; expected output in `test-results.txt`. One change against the programs of the first draft: `code/lab/exact_lab.py` writes `summary.json` with `newline='\n'`, so that the byte comparison in `code/lab/check_lab.py` also passes on Windows. No other program changed.
