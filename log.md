# Work log: PC-256 (2026-12-12)

All work was done by an AI agent (Claude Code, model Claude Opus 5.5) at the direction of the
submitter, in the same session that produced the PC-203 submission (issue #674).

## Selection
1. Re-listed the 675 physics-commons issues. 46 main-collection problems with a checker and
   status open or partially resolved still had no solution issue (PC-203 excluded).
2. Extracted each task's record and scoring paragraph. Shortlisted the "precision" milestones
   (PC-053, 059, 166, 170, 171, 256). Picked PC-256: the record comes from the crude free trial
   state, so any accurate ground state should beat it, and the computation is small exact
   diagonalization.

## Computation
3. Downloaded the PC-000256 package, excluding `solution/` (never downloaded or opened). Read
   `task.md` and `check.py` for the format and the certification route. The checker bounds the
   trace distance by residual / (certified second level − trial energy) and adds Audenaert's
   continuity bound.
4. Wrote `solve_pc256.py` from the task statement.
   - First run: `eigsh(tol=0, k=4)` did not finish in 5 min; stopped it.
   - Second run (`tol=1e-12, k=6, ncv=80`, 3 inverse-iteration steps): E₀ = −13.435278540182,
     gap 1.8878, residual 3.1e-14. This took 6 min because BLAS used all cores.
   - Final run with 4 threads: 2 min, same numbers.
   - Checks: one-spin two-particle ground level −6.828427 = −4 − 2√2; U=0 total −13.656854,
     consistent with the two filled momenta (±π/4, 0) per spin.
5. Trial vector: round(ψ · 2¹⁰⁰), at most 95-bit integers, 407 kB JSON.
6. Official checker: valid, L3, objective 1 (units of 1e-9 nats), versus the record
   3,664,107,992. The free baseline `{"trial":"free"}` gives L2 with objective 3,664,107,992 and
   undetermined signs.
7. Independent cross-check (`crosscheck_entropy.py`):
   - Free state: numeric entropies equal Peschel's analytic values 1.350867183310 (2×1) and
     1.888566314909 (2×2).
   - Interacting: 1.349998260856 and 1.888901553339.
   - Differences −0.000868922453 and +0.000335238430, inside the certified intervals.

## Sources opened
* arXiv:cond-mat/0212631 (abstract): the free-fermion reduced-density-matrix method cited by the
  task.
* arXiv:quant-ph/0610146 (abstract): the sharp Fannes-type inequality that defines the record.
