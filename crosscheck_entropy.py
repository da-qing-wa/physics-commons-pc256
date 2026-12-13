"""Independent floating-point cross-check of the PC-256 cut entropies.

Fermion modes are ordered (up 0..15, down 0..15) in the ket convention of the task. For a
cut A we reorder modes as (A modes in original order, then the rest). The sign of each basis
ket is the parity of that permutation restricted to its occupied modes. Then rho_A = Psi Psi^T,
and S = -sum p log p. Validated against the analytic free-fermion value (Peschel's formula).
"""
import json
import sys

import numpy as np
from scipy.sparse.linalg import eigsh

from solve_pc256 import MASKS, hamiltonian


def h(x):
    return -x * np.log(x) - (1 - x) * np.log(1 - x)


def cut_entropy(vec, height):
    A = [x + 4 * y for y in range(height) for x in range(2)]
    a_modes = [(0, i) for i in A] + [(1, i) for i in A]
    psi = {}
    for ui, u in enumerate(MASKS):
        for di, d in enumerate(MASKS):
            amp = vec[ui * len(MASKS) + di]
            if amp == 0:
                continue
            occ = [(0, i) for i in range(16) if u >> i & 1] + [(1, i) for i in range(16) if d >> i & 1]
            # moving A modes to the front: count (B mode before A mode) pairs among occupied
            inv = sum(1 for p in range(len(occ)) for q in range(p + 1, len(occ))
                      if occ[p] not in a_modes and occ[q] in a_modes)
            key_a = tuple(m for m in occ if m in a_modes)
            key_b = tuple(m for m in occ if m not in a_modes)
            psi.setdefault(key_a, {})[key_b] = psi.get(key_a, {}).get(key_b, 0) + (-1) ** inv * amp
    rows = sorted(psi)
    cols = sorted({b for r in psi.values() for b in r})
    ci = {b: k for k, b in enumerate(cols)}
    M = np.zeros((len(rows), len(cols)))
    for r, k in enumerate(rows):
        for b, val in psi[k].items():
            M[r, ci[b]] = val
    M /= np.linalg.norm(M)
    p = np.linalg.eigvalsh(M @ M.T)
    p = p[p > 1e-300]
    return float(-(p * np.log(p)).sum())


def main(trial_path):
    v1 = np.array(json.load(open(trial_path))["amplitudes"], dtype=float)
    v1 /= np.linalg.norm(v1)
    _, v0 = eigsh(hamiltonian(0.0), k=1, which="SA", tol=1e-13, ncv=60)
    v0 = v0[:, 0]
    for m in (1, 2):
        lam = (m / 8) * (1 + np.array([1, -1]) * np.sqrt(2) / 2)
        analytic = 2 * (h(lam[0]) + h(lam[1]))
        s0, s1 = cut_entropy(v0, m), cut_entropy(v1, m)
        print(f"2x{m}: S0 analytic {analytic:.12f}  S0 numeric {s0:.12f}  "
              f"S1 {s1:.12f}  Delta {s1 - s0:+.12f}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "submission/trial.json")
