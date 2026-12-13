"""PC-256: ground state of the four-particle 4x4 Hubbard torus at U/t = 1
(antiperiodic x, periodic y), written as an integer trial vector for the checker.

The Hamiltonian is built here directly from the task statement (not from the checker):
    H = - sum_{<ij>,s} tau_ij (c+_is c_js + h.c.) + U sum_i n_iu n_id,
tau = -1 on the horizontal bonds between x=3 and x=0, +1 otherwise.
Basis: two up and two down particles. Each spin is a 16-bit occupation mask (site i = x + 4y);
the 120 masks per spin are sorted increasingly; up is the outer index and down the inner index.
Kets are c+_{up sites ascending} c+_{down sites ascending} |0>. Down-spin hops pass over
two up operators (an even number), so they need no extra sign.
"""
import json
import sys
from itertools import combinations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh, splu

L = 4
N = L * L
MASKS = sorted((1 << i) | (1 << j) for i, j in combinations(range(N), 2))
POS = {m: k for k, m in enumerate(MASKS)}
D = len(MASKS)  # 120


def bonds():
    out = []
    for y in range(L):
        for x in range(L):
            i = x + L * y
            out.append((i, (x + 1) % L + L * y, -1.0 if x == L - 1 else 1.0))  # horizontal
            out.append((i, x + L * ((y + 1) % L), 1.0))                       # vertical
    return out


def one_spin_hopping():
    """Matrix of -sum tau (c+_i c_j + c+_j c_i) on the 120 two-particle masks."""
    rows, cols, vals = [], [], []
    for mask in MASKS:
        for i, j, tau in bonds():
            for a, b in ((i, j), (j, i)):        # c+_a c_b
                if not (mask >> b) & 1 or (mask >> a) & 1:
                    continue
                # c_b: sign = (-1)^(occupied modes before b); then c+_a: (-1)^(occupied before a)
                m1 = mask & ~(1 << b)
                sign = (-1) ** bin(mask & ((1 << b) - 1)).count("1")
                sign *= (-1) ** bin(m1 & ((1 << a) - 1)).count("1")
                new = m1 | (1 << a)
                rows.append(POS[new]); cols.append(POS[mask]); vals.append(-tau * sign)
    return sp.csr_matrix((vals, (rows, cols)), shape=(D, D))


def hamiltonian(U):
    h = one_spin_hopping()
    I = sp.identity(D, format="csr")
    diag = np.array([bin(u & d).count("1") for u in MASKS for d in MASKS], dtype=float)
    return (sp.kron(h, I) + sp.kron(I, h) + U * sp.diags(diag)).tocsr()


def main(out_path, scale_bits=100):
    h = one_spin_hopping()
    assert abs(h - h.T).max() == 0
    e1 = np.sort(np.linalg.eigvalsh(h.toarray()))
    print("one-spin (2 particles) lowest levels:", np.round(e1[:4], 12))
    H0, H1 = hamiltonian(0.0), hamiltonian(1.0)
    for name, H in (("U=0", H0), ("U=1", H1)):
        vals = eigsh(H, k=6, which="SA", tol=1e-12, ncv=80, return_eigenvectors=False)
        print(f"{name}: lowest Sz=0 (2 up, 2 down) levels:", np.round(np.sort(vals), 12))
    print("free check: 2 * (2 * (-2 - sqrt2)) =", -8 - 4 * np.sqrt(2))

    vals, vecs = eigsh(H1, k=6, which="SA", tol=1e-12, ncv=80)
    order = np.argsort(vals)
    E0, v = vals[order[0]], vecs[:, order[0]]
    # inverse-iteration refinement in double precision
    lu = splu((H1 - (E0 - 1e-3) * sp.identity(H1.shape[0])).tocsc())
    for _ in range(3):
        v = lu.solve(v)
        v /= np.linalg.norm(v)
    E = v @ (H1 @ v)
    res = np.linalg.norm(H1 @ v - E * v)
    print(f"E0(U=1) = {E:.15f}, gap to second level = {vals[order[1]] - E0:.6f}, residual = {res:.2e}")
    if v[np.argmax(np.abs(v))] < 0:
        v = -v
    ints = [int(x) for x in np.rint(v * 2.0 ** scale_bits)]
    with open(out_path, "w") as f:
        json.dump({"amplitudes": ints}, f, separators=(",", ":"))
    print("wrote", out_path, "max |amplitude| bits:", max(abs(a) for a in ints).bit_length())


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "submission/trial.json")
