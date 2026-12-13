# PC-256: certified 1e-9-nat entropy-difference enclosures for the four-particle 4×4 Hubbard torus

**Result.** Consider the PC-256 checker model: a 4×4 Hubbard torus at U/t = 1 with four
particles (two of each spin), antiperiodic in x and periodic in y. For the 2×1 and 2×2 cuts
(both spin modes per site), the official checker certifies, in units of 10⁻⁹ nats:

| cut | S(U=1) | S(U=0) | Δ = S(U=1) − S(U=0) | sign |
|---|---|---|---|---|
| 2×1 | [1349998260, 1349998261] | [1350867183, 1350867184] | [−868923, −868922] | interacting **lower** |
| 2×2 | [1888901553, 1888901554] | [1888566314, 1888566315] | [335238, 335239] | interacting **higher** |

Thus Δ₁ = −0.000868922… nats and Δ₂ = +0.000335238… nats. Both signs are certified, and the
weak interaction changes the entanglement entropy in opposite directions on the two cuts.

**Checker verdict** (official `tests/verifier/check.py` of the PC-000256 package):

    {"valid": true, "level": "A", "milestone": "L3", "score": 1, "objective": 1, "improves_record": true, ...}

The record was 3,664,107,992 units: Audenaert's sharp continuity bound applied to the exact free
trial state, which leaves both signs undetermined. The objective here is 1 unit, the smallest
width the checker's outward rounding to integer units can report, so this scoped milestone is
saturated.

**Scope.** These are finite-volume enclosures for one fixed geometry, filling and coupling. The
parent questions of PC-256 (Fermi-surface area-law violations in the interacting thermodynamic
limit, and phase identification) remain open.

## Method

1. **Hamiltonian, built from the task statement** (`solve_pc256.py`, not taken from the checker):
   H = −Σ τ_ij (c†_iσ c_jσ + h.c.) + U Σ n_i↑ n_i↓, with τ = −1 on the x-wrap bonds and +1
   otherwise. The basis is the 120 × 120 product of sorted two-particle occupation masks
   (up outer, down inner), with fermionic signs from the creation-operator order.
2. **Exact diagonalization** of the 14,400-dimensional (2↑, 2↓) sector with sparse Lanczos, then
   inverse-iteration refinement. Results:
   - E₀(U=1) = −13.435278540182, next level −11.547459, residual ‖Hψ − Eψ‖ = 3.1e-14.
   - Sanity checks: the U=0 ground energy is −8−4√2 = −13.656854 (closed shell, unique), and the
     certified second-level lower bound −6−4√2 lies below the true second level.
3. **Trial vector.** The normalized ground state, scaled by 2¹⁰⁰ and rounded to integers (at most
   95 bits), is `submission/trial.json`. The checker turns its exact residual and the certified
   gap into a trace-distance bound, then encloses the cut entropies with exact-arithmetic
   eigenvalue bounds.
4. **Independent cross-check** (`crosscheck_entropy.py`). This uses separate reduced-density-matrix
   code with its own fermionic reordering signs. It reproduces Peschel's analytic free-fermion
   entropies to 12 digits (validating the signs), then gives S₁ − S₀ = −0.000868922453 (2×1) and
   +0.000335238430 (2×2), matching the certified intervals.

## Reproduce

    OMP_NUM_THREADS=4 python3 solve_pc256.py submission/trial.json    # about 2 min
    python3 crosscheck_entropy.py submission/trial.json
    # official check: copy tests/verifier/{check.py,records.json} of tasks/PC-000256 from the
    # gated HF dataset OpenPhysics-Bench/physics-commons-tasks into a fresh directory, then
    python3 -I check.py /absolute/path/to/submission

Requirements: Python 3, numpy, scipy. The eigensolver starts from a random vector, so a rerun
produces a slightly different trial vector with the same verdict.

## Files

* `submission/trial.json`: integer trial amplitudes (14,400 entries).
* `check_output.txt`: checker output on the submission, and on the free baseline (the record, L2).
* `solve_pc256.py`, `solve_output.txt`: ED and trial-vector construction.
* `crosscheck_entropy.py`, `crosscheck_output.txt`: independent entropy check.
* `log.md`: work log. `trace/trajectory.md`: redacted agent trajectory.

## Sources

* I. Peschel, "Calculation of reduced density matrices from correlation functions",
  arXiv:cond-mat/0212631, J. Phys. A 36, L205 (2003). https://arxiv.org/abs/cond-mat/0212631
* K. M. R. Audenaert, "A Sharp Fannes-type Inequality for the von Neumann Entropy",
  arXiv:quant-ph/0610146, J. Phys. A 40, 8127 (2007). https://arxiv.org/abs/quant-ph/0610146
* Physics Commons PC-256 task package and checker, Hugging Face dataset
  OpenPhysics-Bench/physics-commons-tasks, `tasks/PC-000256`. The reference `solution/` folder
  was excluded from the download and never opened.
