#!/usr/bin/env python3
"""Exact certificate for the Kronecker trace model of the next syzygy.

All ranks and identities use rational arithmetic.  No files are written
unless --output is supplied.  The witness proves a nonempty open condition
in the rank-two incidence, not a uniform assertion over its whole surface
and not Koszulity of the ambient algebra.
"""
import argparse
import json
from pathlib import Path
import sympy as sp


def columns(vectors, rows):
    return sp.Matrix.hstack(*vectors) if vectors else sp.zeros(rows, 0)


def basis_kernel(matrix):
    return columns(matrix.nullspace(), matrix.cols)


def basis_image(matrix):
    return columns(matrix.columnspace(), matrix.rows)


def coordinates(basis, vectors):
    """Coordinates of vectors in an injective column matrix."""
    pivot_rows = list(basis.T.rref()[1])
    square = basis[pivot_rows, :]
    result = square.inv() * vectors[pivot_rows, :]
    assert basis * result == vectors
    return result


def tensor_witness():
    # z=(0,0,0,0,0,1), x=(1,0,0), K_z=<e_2,e_3,e_4>.
    return [sp.Matrix(rows) for rows in (
        ((-2,2,0,0,-1),(-1,-1,1,-1,-2),(0,2,1,-1,-2),
         (0,1,1,1,2),(2,1,-2,0,1),(0,0,0,0,0)),
        ((-2,-2,-1,-2,0),(2,-1,0,1,0),(0,1,1,0,-1),
         (-2,2,-2,-1,2),(0,-1,1,1,2),(1,0,0,0,0)),
        ((-2,-2,1,1,1),(2,-2,1,-1,2),(2,2,0,-1,0),
         (-1,0,1,2,0),(-1,-1,-2,-1,-1),(0,1,0,0,0)),
    )]


def certificate():
    a, b, c, d = 3, 5, 6, 3
    old = tensor_witness()
    assert old[0].rank() == b
    # M=(B,C), N=(U,H), with explicit inclusions U -> B and H -> C.
    inc_u = sp.eye(b)[:, 2:]
    inc_h = sp.eye(c)[:, :5]
    sub = [mat[:5, 2:] for mat in old]
    for aa in range(a):
        assert old[aa] * inc_u == inc_h * sub[aa]
    nmap = sp.Matrix(5, d*a, lambda k, t: sub[t % a][k, t // a])
    assert nmap.rank() == 5
    R = basis_kernel(nmap)
    r = R.cols
    assert r == 4
    # nu : R tensor A* -> U; tau(N)=(S,R).
    nu = sp.Matrix(d, r*a, lambda u, t: R[u*a + t % a, t // a])
    assert nu.rank() == d
    S = basis_kernel(nu)
    ss = S.cols
    tau = [sp.Matrix(r, ss, lambda rr, j: S[rr*a+aa, j])
           for aa in range(a)]
    assert sp.Matrix.hstack(*tau).rank() == r
    assert ss == 9

    # alpha : R tensor C* -> U tensor B*. Its image is the trace-zero Q.
    alpha = sp.Matrix(d*b, r*c, lambda ij, kl: sum(
        R[(ij // b)*a+aa, kl // c] * old[aa][kl % c, ij % b]
        for aa in range(a)))
    ev = sp.Matrix(1, d*b, lambda _, ij: inc_u[ij % b, ij // b])
    assert ev * alpha == sp.zeros(1, r*c)
    assert alpha.rank() == d*b-1 == 14
    Q = basis_kernel(ev)
    P = basis_kernel(alpha)
    p = P.cols
    assert p == 10

    # Every p in ker(alpha) is a unique morphism M -> tau(N).
    src_maps = []
    tgt_maps = []
    for j in range(p):
        g = sp.Matrix(r, c, lambda rr, k: P[rr*c+k, j])
        f_ambient = sp.Matrix(r*a, b, lambda t, bb:
            sum(g[t // a, k] * old[t % a][k, bb] for k in range(c)))
        assert nu * f_ambient == sp.zeros(d, b)
        f = coordinates(S, f_ambient)
        for aa in range(a):
            assert tau[aa] * f == g * old[aa]
        src_maps.append(f)
        tgt_maps.append(g)
    eval_source = sp.Matrix.hstack(*src_maps)
    eval_target = sp.Matrix.hstack(*tgt_maps)
    assert eval_source.rank() == ss
    assert eval_target.rank() == r

    # The inverse of the explicit correspondence is just the target map.
    morphism_rows = []
    unknowns = ss*b + r*c
    for aa in range(a):
        for rr in range(r):
            for bb in range(b):
                row = [sp.S.Zero] * unknowns
                for sidx in range(ss):
                    row[sidx*b+bb] = tau[aa][rr, sidx]
                for k in range(c):
                    row[ss*b+rr*c+k] = -old[aa][k, bb]
                morphism_rows.append(row)
    hom_matrix = sp.Matrix(morphism_rows)
    assert unknowns-hom_matrix.rank() == p

    # Exact three-syzygy return: K = ker(P tensor M -> tau(N)).
    next_u = basis_kernel(eval_source)
    next_h = basis_kernel(eval_target)
    next_maps = []
    for aa in range(a):
        ambient = sp.kronecker_product(sp.eye(p), old[aa]) * next_u
        assert eval_target * ambient == sp.zeros(r, next_u.cols)
        next_maps.append(coordinates(next_h, ambient))
    assert (next_u.cols, next_h.cols, p) == (41, 56, 10)
    # These products are exactly those induced by the inclusion K -> P M.
    for aa in range(a):
        assert next_h * next_maps[aa] == (
            sp.kronecker_product(sp.eye(p), old[aa]) * next_u)

    return {
        'status': 'PASS',
        'arithmetic': 'exact rational arithmetic',
        'tensor_slices_C_by_B': [mat.tolist() for mat in old],
        'z': [0, 0, 0, 0, 0, 1],
        'x': [1, 0, 0],
        'K_z_B_basis_columns': inc_u.tolist(),
        'N_dimension_vector': [3, 5],
        'F_N_homogeneous_dimensions': [3, 5, 1],
        'first_shifted_syzygy_L_dimensions': [4, 14, 3],
        'tau_N_dimension_vector': [9, 4],
        'Hom_M_tau_N_dimension': p,
        'trace_evaluation_ranks_source_target': [ss, r],
        'second_shifted_syzygy_dimensions': [10, 9, 4],
        'third_shifted_syzygy_dimensions': [41, 56, 10],
        'verified_equalities': [
            'im(alpha)=ker(evaluation)',
            'ker(alpha)=Hom(M,tau(N)) via explicit inverse maps',
            'kernel multiplication equals source and target evaluation',
            'Omega^3 F(f)(3)=F(ker(Hom(M,tau(N))*M -> tau(N)))',
        ],
        'scope': [
            'Certifies one exact tensor-point witness for the next linear presentation.',
            'Together with openness and irreducibility this proves the generic-point statement in the TeX proof.',
            'Does not certify uniform trace-surjectivity over every surface point.',
            'Does not assert that the third shifted syzygy is generated in degree one.',
            'Does not assert an all-degree linear resolution or ambient Koszulity.',
        ],
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = certificate()
    data = json.dumps(result, indent=2, default=int) + '\n'
    if args.output:
        args.output.write_text(data)
    print(data, end='')


if __name__ == '__main__':
    main()
