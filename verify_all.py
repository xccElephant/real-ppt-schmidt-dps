#!/usr/bin/env python3
"""
Zero-Float Exact Rational & Symbolic Verifier for:

  "Real-vs-Complex Schmidt-Number Separation on 4x4 PPT Bound-Entangled States
   and Exact Collapse of Low-Level Ancilla-DPS Relaxations"
  Author: Chucheng Xiang <xcc2020@mail.ustc.edu.cn> (ORCID: 0009-0000-3310-5528)

This self-contained script uses ONLY Python standard library (`fractions`, `time`)
and `sympy` exact rational / algebraic arithmetic (ZERO floating-point operations
in any verification step, ZERO external solver calls, and ZERO `assert`-only proof
checks so `python3 -I` and `python3 -O` enforce every check identically) to verify
the exact symbolic and rational claims in the manuscript:

  - Theorem 1 (Real vs. Complex PPT Schmidt-Number Separation on R^4 x R^4):
      (1a) Exact PPT (non-IPT) and birank (7, 7) of rho_exact = (1/64) R_64 via pure-Fraction LDL^T,
           isospectrality charpoly(R_64) == charpoly(R_64^{T_B}), and non-IPT check.
      (1b) Exact 8-vector Gaussian-integer SR=2 decomposition (SN_C <= 2) and exact
           realignment trace norm ||R(rho_exact)||_1 = 9/8 > 1 (SN_C = 2).
      (1c) Exact 8-vector real SR<=3 decomposition (SN_R <= 3).
      (1d) Explicit SO(2) x SO(2)-invariant witness W_ex, W_tilde = W_ex + (1/3) I_16,
           explicit linear map Phi_{W_ex}, expectations Tr(W_ex rho) = -1/2 and
           Tr(W_tilde rho) = -1/6 < 0 (certifying indecomposability over C).
      (1e) Complete zero-float symbolic bridge from <M|W_tilde|M> on real rank-<=2
           matrices M to the derived 242-term integer polynomial P_target(r1,s1,y,b,p,q),
           including all 4 Sylvester leading principal minors of H_0 and the
           topological density witness det(B) * v_2 = 1 != 0.
      (1f) Exact pure-Fraction LDL^T certification of all 8 strictly positive-definite
           double-facial SOS Gram blocks (44 basis polynomials) AND direct SymPy
           symbolic expansion sum_k p_k^T G_k p_k - P_target == 0.
      (1g) Exact complex SR=2 non-2-positivity witness achieving -4/3 on W_ex and -1
           on W_tilde; and exact real SR=2 violators for Breuer-Hall and Robertson maps.

  - Theorem 2 (Exact Collapse of Low-Level Ancilla-DPS & Real Biquadratic SOS):
      (2a) Level-1 PPT collapse (all k >= 1): exact symbolic verification of
           sigma = (1/k) rho_{AB} x I_{A'B'} on a general symbolic 2x2 matrix for k = 2, 3.
      (2b) Real degree-4 biquadratic SOS: exact counterexample at k = 1
           (W = sigma_y x sigma_y on rho = (1/4)(I_4 - sigma_y x sigma_y)), AND exact
           IPT extension proof for all k >= 2 via A_k = I_{A'B'} - (1/k) F_{A'B'}
           verified symbolically for k = 2, 3 and explicitly on non-IPT rho_exact (64x64 at k = 2).
      (2c) Level-2 (T_{BB'}-only) collapse at k = 2: exact SymPy U(2) Clebsch-Gordan
           derivation of contraction weights (0, 3, sqrt(3), sqrt(3), 1), exact T_{B'}
           spin transformation matrix, exact T_{BB'} invariance under X_{32} = X_{12,SS},
           and exact verification of the explicit feasible solution on a general symbolic
           2x2 matrix rho2.

  - Section 5 / Proposition 3 (Holomorphic Gr(2, 4) Rank-3 Local Projection Criterion):
      (3a) Exact Hilbert function dimensions dim H^0(Gr(2,4), O(4)) = 105 and
           dim H^0(Gr(2,4), O(5)) = 196 via normal forms modulo the Plucker quadric.
      (3b) Exact Plucker homogeneity degree-4 identity det(G x I_4) = (det G)^4.
      (3c) Exact admissible product vector for the symmetric exception rho_exact
           (|00> - |11> in V_1 cap V_2) and exact coordinate-subspace codimension-drop
           example (6-dim V_1 containing |0> x C^4 => rank M_1(|0>, v) <= 4 <= 7).
      Note: Floating-point numerical diagnostics reported in Remark 3(2)-(3) and
      exploratory seesaw searches in Section 6(1) are NOT replayed by this script.
"""

from fractions import Fraction
import time
import sympy as sp
from sympy import Matrix, Rational, QQ, I as spI, sqrt as spsqrt


class VerificationError(RuntimeError):
    """Raised unconditionally when an exact verification check fails."""


def require(condition, message):
    """Unconditional proof-check guard (never stripped by python -O)."""
    if not condition:
        raise VerificationError(message)


# =============================================================================
# Pure-Fraction Exact Linear Algebra Utilities (Zero Floats)
# =============================================================================

def exact_fraction_ldlt_psd(M_frac):
    """
    Exact pure-Fraction LDL^T factorization with complete diagonal pivoting.
    Returns (is_psd: bool, rank: int, pivots: list[Fraction]).
    """
    n = len(M_frac)
    if n == 0 or any(len(row) != n for row in M_frac):
        return False, 0, []
    A = [[M_frac[i][j] for j in range(n)] for i in range(n)]
    # Verify exact symmetry first
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False, 0, []
    pivots = []
    for k in range(n):
        best_i = k
        best_val = A[k][k]
        for i in range(k + 1, n):
            if A[i][i] > best_val:
                best_val = A[i][i]
                best_i = i
        if best_val < 0:
            return False, len(pivots), pivots + [best_val]
        if best_val == 0:
            for i in range(k, n):
                for j in range(k, n):
                    if A[i][j] != 0:
                        return False, len(pivots), pivots
            break
        if best_i != k:
            A[k], A[best_i] = A[best_i], A[k]
            for row in A:
                row[k], row[best_i] = row[best_i], row[k]
        piv = A[k][k]
        pivots.append(piv)
        for i in range(k + 1, n):
            aik = A[i][k]
            if aik == 0:
                continue
            factor = aik / piv
            for j in range(i, n):
                val = A[i][j] - factor * A[k][j]
                A[i][j] = val
                A[j][i] = val
    return True, len(pivots), pivots


def partial_transpose_B_sym(M, dA, dB):
    """Exact partial transpose on subsystem B for a (dA*dB) x (dA*dB) SymPy Matrix."""
    N = dA * dB
    R = Matrix.zeros(N, N)
    for i in range(dA):
        for k in range(dB):
            for j in range(dA):
                for l in range(dB):
                    R[i * dB + k, j * dB + l] = M[i * dB + l, j * dB + k]
    return R


def to_fraction_matrix(M_sym):
    """Convert an exact rational SymPy Matrix to a nested list of Fraction."""
    out = []
    for i in range(M_sym.rows):
        row = []
        for j in range(M_sym.cols):
            val = Rational(M_sym[i, j])
            row.append(Fraction(int(val.p), int(val.q)))
        out.append(row)
    return out


# =============================================================================
# Embedded Exact Rational 8-Block Double-Facial SOS Certificate (Theorem 1)
# =============================================================================

SOS_CERTIFICATE_BLOCKS = [
    {
        "name": "oddA_(0, 0, 1)",
        "basis_polys": [
            "b**4*y - b**3*p*r1 - b**3*q*s1 - b**2*p**2*y - b**2*q**2*y + b*p**3*r1 + b*p**2*q*s1 + b*p*q**2*r1 + b*q**3*s1",
            "-b**2*r1**2*y + b*p*r1**3 + b*p*r1*y**2 + b*q*r1**2*s1 - p**2*r1**2*y - p*q*r1*s1*y",
            "-b**2*s1**2*y + b*p*r1*s1**2 + b*q*s1**3 + b*q*s1*y**2 - p*q*r1*s1*y - q**2*s1**2*y",
            "b**2*y**3 - 2*b*p*r1*y**2 - 2*b*q*s1*y**2 + p**2*r1**2*y + 2*p*q*r1*s1*y + q**2*s1**2*y",
            "-b*p*r1*s1**2 + b*q*r1**2*s1 + p**2*s1**2*y - p*q*r1*s1*y",
            "-b*p*r1*s1**2 + b*q*r1**2*s1 + p*q*r1*s1*y - q**2*r1**2*y",
        ],
        "G_rat": [
            ["13", "599/400", "-8041/2000", "4021/1000", "1709/400", "-7489/2000"],
            ["599/400", "2", "-49/100", "489/1000", "9/20", "-44/125"],
            ["-8041/2000", "-49/100", "2", "-1313/1000", "-349/250", "1223/1000"],
            ["4021/1000", "489/1000", "-1313/1000", "2", "2789/2000", "-489/400"],
            ["1709/400", "9/20", "-349/250", "2789/2000", "1953/250", "-3423/1000"],
            ["-7489/2000", "-44/125", "1223/1000", "-489/400", "-3423/1000", "553/125"],
        ],
    },
    {
        "name": "oddA_(0, 1, 0)",
        "basis_polys": [
            "b**3*q*y - b**2*p*q*r1 - b**2*q**2*s1 - b*p**2*q*y - b*q**3*y + p**3*q*r1 + p**2*q**2*s1 + p*q**3*r1 + q**4*s1",
            "b**2*p**2*s1 - b**2*p*q*r1 - p**4*s1 + p**3*q*r1 - p**2*q**2*s1 + p*q**3*r1",
            "-b**2*s1*y**2 + b*p*r1*s1*y + b*q*s1**2*y + b*q*y**3 - p*q*r1*y**2 - q**2*s1*y**2",
            "b*p*r1*s1*y - b*q*r1**2*y - p**2*r1**2*s1 + p*q*r1**3 - p*q*r1*s1**2 + q**2*r1**2*s1",
            "b**2*s1*y**2 - 2*b*p*r1*s1*y - 2*b*q*s1**2*y + p**2*r1**2*s1 + 2*p*q*r1*s1**2 + q**2*s1**3",
            "-b*p*r1*s1*y + b*q*r1**2*y + p**2*s1*y**2 - p*q*r1*y**2",
            "p**2*s1**3 - 2*p*q*r1*s1**2 + q**2*r1**2*s1",
        ],
        "G_rat": [
            ["1", "-4/25", "3911/2000", "151/1000", "-48/25", "-343/200", "-1409/1000"],
            ["-4/25", "1", "-493/500", "-343/2000", "199/200", "259/200", "2789/2000"],
            ["3911/2000", "-493/500", "14", "1443/1000", "-10687/1000", "-2293/200", "-8781/1000"],
            ["151/1000", "-343/2000", "1443/1000", "2129/500", "-169/500", "-123/125", "-39/100"],
            ["-48/25", "199/200", "-10687/1000", "-169/500", "14", "9641/1000", "4333/500"],
            ["-343/200", "259/200", "-2293/200", "-123/125", "9641/1000", "14", "5047/500"],
            ["-1409/1000", "2789/2000", "-8781/1000", "-39/100", "4333/500", "5047/500", "14"],
        ],
    },
    {
        "name": "oddA_(1, 0, 0)",
        "basis_polys": [
            "b**3*p*y - b**2*p**2*r1 - b**2*p*q*s1 - b*p**3*y - b*p*q**2*y + p**4*r1 + p**3*q*s1 + p**2*q**2*r1 + p*q**3*s1",
            "b**2*p*q*s1 - b**2*q**2*r1 - p**3*q*s1 + p**2*q**2*r1 - p*q**3*s1 + q**4*r1",
            "-b**2*r1*y**2 + b*p*r1**2*y + b*p*y**3 + b*q*r1*s1*y - p**2*r1*y**2 - p*q*s1*y**2",
            "b*p*s1**2*y - b*q*r1*s1*y - p**2*r1*s1**2 + p*q*r1**2*s1 - p*q*s1**3 + q**2*r1*s1**2",
            "b**2*r1*y**2 - 2*b*p*r1**2*y - 2*b*q*r1*s1*y + p**2*r1**3 + 2*p*q*r1**2*s1 + q**2*r1*s1**2",
            "-b*p*s1**2*y + b*q*r1*s1*y + p*q*s1*y**2 - q**2*r1*y**2",
            "p**2*r1*s1**2 - 2*p*q*r1**2*s1 + q**2*r1**3",
        ],
        "G_rat": [
            ["1", "4/25", "583/2000", "197/1000", "-37/250", "-9/500", "-121/1000"],
            ["4/25", "1", "81/500", "-277/500", "-22/125", "277/2000", "-7/50"],
            ["583/2000", "81/500", "2", "143/500", "-489/1000", "-107/200", "-149/1000"],
            ["197/1000", "-277/500", "143/500", "2667/250", "169/500", "-21/40", "39/100"],
            ["-37/250", "-22/125", "-489/1000", "169/500", "2", "31/250", "-129/1000"],
            ["-9/500", "277/2000", "-107/200", "-21/40", "31/250", "2", "53/250"],
            ["-121/1000", "-7/50", "-149/1000", "39/100", "-129/1000", "53/250", "2"],
        ],
    },
    {
        "name": "oddA_(1, 1, 1)",
        "basis_polys": [
            "b**3*p*s1 - b**3*q*r1 - b*p**3*s1 + b*p**2*q*r1 - b*p*q**2*s1 + b*q**3*r1",
            "-b**2*r1*s1*y + b*p*r1**2*s1 + b*p*s1*y**2 + b*q*r1*s1**2 - p**2*r1*s1*y - p*q*s1**2*y",
            "-b**2*r1*s1*y + b*p*r1**2*s1 + b*q*r1*s1**2 + b*q*r1*y**2 - p*q*r1**2*y - q**2*r1*s1*y",
            "-b*p*r1**2*s1 + b*q*r1**3 + p**2*r1*s1*y - p*q*r1**2*y",
            "-b*p*s1**3 + b*q*r1*s1**2 + p*q*s1**2*y - q**2*r1*s1*y",
        ],
        "G_rat": [
            ["13", "1197/250", "-5401/1000", "4189/2000", "-1661/500"],
            ["1197/250", "7357/1000", "-4533/1000", "683/1000", "-649/500"],
            ["-5401/1000", "-4533/1000", "6689/1000", "-781/1000", "1471/1000"],
            ["4189/2000", "683/1000", "-781/1000", "2", "-139/200"],
            ["-1661/500", "-649/500", "1471/1000", "-139/200", "2"],
        ],
    },
    {
        "name": "evenA_(0, 0, 1)",
        "basis_polys": [
            "b**3*y**2 - b**2*p*r1*y - b**2*q*s1*y - b*p**2*y**2 - b*q**2*y**2 + p**3*r1*y + p**2*q*s1*y + p*q**2*r1*y + q**3*s1*y",
            "-b**2*p*r1*y + b*p**2*r1**2 + b*p**2*y**2 + b*p*q*r1*s1 - p**3*r1*y - p**2*q*s1*y",
            "-b**2*q*s1*y + b*p*q*r1*s1 + b*q**2*s1**2 + b*q**2*y**2 - p*q**2*r1*y - q**3*s1*y",
            "-b*p*q*r1*s1 + b*q**2*r1**2 + p**2*q*s1*y - p*q**2*r1*y",
            "-b*p**2*s1**2 + b*p*q*r1*s1 + p**2*q*s1*y - p*q**2*r1*y",
        ],
        "G_rat": [
            ["9479/500", "18041/1000", "8213/1000", "2911/500", "-27/200"],
            ["18041/1000", "20707/1000", "811/100", "9407/2000", "-61/2000"],
            ["8213/1000", "811/100", "4379/1000", "2617/1000", "-3/50"],
            ["2911/500", "9407/2000", "2617/1000", "2727/200", "-999/400"],
            ["-27/200", "-61/2000", "-3/50", "-999/400", "399/200"],
        ],
    },
    {
        "name": "evenA_(0, 1, 0)",
        "basis_polys": [
            "b**3*s1*y - b**2*p*r1*s1 - b**2*q*s1**2 - b*p**2*s1*y - b*q**2*s1*y + p**3*r1*s1 + p**2*q*s1**2 + p*q**2*r1*s1 + q**3*s1**2",
            "-b**3*s1*y + b**2*p*r1*s1 + b**2*q*s1**2 + b**2*q*y**2 - b*p*q*r1*y - b*q**2*s1*y",
            "b*p**2*s1*y - b*p*q*r1*y - p**3*r1*s1 + p**2*q*r1**2 - p**2*q*s1**2 + p*q**2*r1*s1",
            "b**2*p*r1*s1 - b**2*q*r1**2 - p**3*r1*s1 + p**2*q*r1**2 - p*q**2*r1*s1 + q**3*r1**2",
            "-b**2*p*r1*s1 + b**2*q*r1**2 + b*p**2*s1*y - b*p*q*r1*y",
        ],
        "G_rat": [
            ["171/25", "-4249/1000", "166/125", "-261/1000", "67/250"],
            ["-4249/1000", "3621/1000", "-917/1000", "9/50", "-37/200"],
            ["166/125", "-917/1000", "571/200", "-37/50", "-387/250"],
            ["-261/1000", "9/50", "-37/50", "82/25", "1807/250"],
            ["67/250", "-37/200", "-387/250", "1807/250", "8473/200"],
        ],
    },
    {
        "name": "evenA_(1, 0, 0)",
        "basis_polys": [
            "b**3*r1*y - b**2*p*r1**2 - b**2*q*r1*s1 - b*p**2*r1*y - b*q**2*r1*y + p**3*r1**2 + p**2*q*r1*s1 + p*q**2*r1**2 + q**3*r1*s1",
            "-b**3*r1*y + b**2*p*r1**2 + b**2*p*y**2 + b**2*q*r1*s1 - b*p**2*r1*y - b*p*q*s1*y",
            "b*p*q*s1*y - b*q**2*r1*y - p**2*q*r1*s1 + p*q**2*r1**2 - p*q**2*s1**2 + q**3*r1*s1",
            "b**2*p*s1**2 - b**2*q*r1*s1 - p**3*s1**2 + p**2*q*r1*s1 - p*q**2*s1**2 + q**3*r1*s1",
            "-b**2*p*s1**2 + b**2*q*r1*s1 + b*p*q*s1*y - b*q**2*r1*y",
        ],
        "G_rat": [
            ["412/125", "4297/1000", "-329/500", "49/250", "71/500"],
            ["4297/1000", "35293/1000", "67/25", "-29/250", "639/1000"],
            ["-329/500", "67/25", "571/200", "-259/1000", "-767/1000"],
            ["49/250", "-29/250", "-259/1000", "5789/1000", "-4281/1000"],
            ["71/500", "639/1000", "-767/1000", "-4281/1000", "1201/200"],
        ],
    },
    {
        "name": "evenA_(1, 1, 1)",
        "basis_polys": [
            "-b**2*q*r1*y + b*p*q*r1**2 + b*p*q*y**2 + b*q**2*r1*s1 - p**2*q*r1*y - p*q**2*s1*y",
            "-b**2*p*s1*y + b*p**2*r1*s1 + b*p*q*s1**2 + b*p*q*y**2 - p**2*q*r1*y - p*q**2*s1*y",
            "b**2*p*s1*y - b**2*q*r1*y - p**3*s1*y + p**2*q*r1*y - p*q**2*s1*y + q**3*r1*y",
            "-b*p**2*r1*s1 + b*p*q*r1**2 + p**3*s1*y - p**2*q*r1*y",
        ],
        "G_rat": [
            ["9879/1000", "-257/125", "257/500", "-349/1000"],
            ["-257/125", "3099/1000", "-1087/1000", "-1767/1000"],
            ["257/500", "-1087/1000", "3277/1000", "4161/1000"],
            ["-349/1000", "-1767/1000", "4161/1000", "2127/200"],
        ],
    },
]


# =============================================================================
# THEOREM 1 VERIFICATION
# =============================================================================

def build_R64_and_Wex():
    idx_d = [0, 5, 10, 15]
    idx_1 = [2, 7, 8, 13]
    idx_2 = [3, 6, 12, 9]
    R64 = Matrix.zeros(16, 16)
    B_d = [[6, 0, 3, 3], [0, 6, 3, 3], [3, 3, 6, 0], [3, 3, 0, 6]]
    B_1 = [[5, -4, -3, 0], [-4, 5, 0, -3], [-3, 0, 5, 4], [0, -3, 4, 5]]
    B_2 = [[5, 4, -3, 0], [4, 5, 0, -3], [-3, 0, 5, -4], [0, -3, -4, 5]]

    W_ex = Matrix.zeros(16, 16)
    Wd = [[1, -1, -1, -1], [-1, 1, -1, -1], [-1, -1, 1, -1], [-1, -1, -1, 1]]
    W1 = [[2, 2, 2, 0], [2, 2, 0, 2], [2, 0, 2, -2], [0, 2, -2, 2]]
    W2 = [[2, -2, 2, 0], [-2, 2, 0, 2], [2, 0, 2, 2], [0, 2, 2, 2]]

    for a in range(4):
        for b in range(4):
            R64[idx_d[a], idx_d[b]] = Rational(B_d[a][b])
            R64[idx_1[a], idx_1[b]] = Rational(B_1[a][b])
            R64[idx_2[a], idx_2[b]] = Rational(B_2[a][b])
            W_ex[idx_d[a], idx_d[b]] = Rational(Wd[a][b])
            W_ex[idx_1[a], idx_1[b]] = Rational(W1[a][b])
            W_ex[idx_2[a], idx_2[b]] = Rational(W2[a][b])
    for idx in [1, 4, 11, 14]:
        W_ex[idx, idx] = Rational(2)
    return R64, W_ex


def verify_theorem1():
    print("===========================================================================")
    print("  THEOREM 1: SN_C(rho_exact) = 2 < 3 = SN_R(rho_exact) ON 4x4 PPT STATE")
    print("===========================================================================")

    R64, W_ex = build_R64_and_Wex()
    R64_TB = partial_transpose_B_sym(R64, 4, 4)

    # 1a. Trace, PPT, birank (7,7), isospectrality, non-IPT
    require(R64 == R64.T and R64_TB == R64_TB.T, "R64 and R64^{T_B} must be symmetric")
    require(R64.trace() == 64, f"Expected Tr(R64) == 64, got {R64.trace()}")
    require(R64 != R64_TB, "R64 must be non-IPT")
    psd1, rk1, _ = exact_fraction_ldlt_psd(to_fraction_matrix(R64))
    psd2, rk2, _ = exact_fraction_ldlt_psd(to_fraction_matrix(R64_TB))
    require(psd1 and psd2 and rk1 == 7 and rk2 == 7, f"Expected PPT birank (7,7), got psd=({psd1},{psd2}), rk=({rk1},{rk2})")

    lam = sp.Symbol("lam")
    expected_cp = lam**9 * (lam - 6)**2 * (lam - 10)**4 * (lam - 12)
    require(sp.factor(R64.charpoly(lam).as_expr()) == expected_cp, "Unexpected charpoly(R64)")
    require(sp.factor(R64_TB.charpoly(lam).as_expr()) == expected_cp, "Unexpected charpoly(R64^{T_B})")
    print("[PASS 1a] R64 certified PPT (non-IPT) by pure-Fraction LDL^T: birank=(7,7), Tr=64,")
    print("          isospectral (12/64, (10/64)^4, (6/64)^2, 0^9).")

    # 1b. SN_C(rho_exact) = 2
    def ket(i):
        v = Matrix.zeros(4, 1)
        v[i] = 1
        return v

    def kron(u, v):
        res = Matrix.zeros(16, 1)
        for i in range(4):
            for j in range(4):
                res[4 * i + j] = u[i] * v[j]
        return res

    e = [ket(i) for i in range(4)]
    a_p, a_m = e[0] + spI * e[1], e[0] - spI * e[1]
    b_p, b_m = e[2] + spI * e[3], e[2] - spI * e[3]
    real_sr2 = [kron(e[i], e[i]) + kron(e[j], e[j]) for i in (0, 1) for j in (2, 3)]
    cplx_sr2 = [
        3 * kron(a_p, b_p) - kron(b_p, a_p),
        3 * kron(a_m, b_m) - kron(b_m, a_m),
        kron(a_p, b_m) - 3 * kron(b_m, a_p),
        kron(a_m, b_p) - 3 * kron(b_p, a_m),
    ]
    for v in real_sr2 + cplx_sr2:
        require(Matrix(4, 4, lambda i, j: v[4 * i + j]).rank() == 2, "Complex decomposition vector must have exact Schmidt rank 2")
    rec256 = (
        sum((12 * (v * v.H) for v in real_sr2), Matrix.zeros(16, 16))
        + sum((v * v.H for v in cplx_sr2), Matrix.zeros(16, 16))
    )
    require(sp.simplify(rec256 - 4 * R64) == Matrix.zeros(16, 16), "Complex SR=2 decomposition does not reconstruct 4*R64")

    R_re = Matrix(16, 16, lambda a, b: R64[(a // 4) * 4 + (b // 4), (a % 4) * 4 + (b % 4)])
    eigs_re = (R_re.T * R_re).eigenvals()
    require(eigs_re == {256: 1, 64: 2, 36: 6, 16: 1, 0: 6}, f"Unexpected realignment spectrum: {eigs_re}")
    realign_norm = sp.simplify(sum(spsqrt(ev) * mult for ev, mult in eigs_re.items()) / 64)
    require(realign_norm == Rational(9, 8), f"Expected realignment norm 9/8, got {realign_norm}")
    print("[PASS 1b] Exact 8-vector Gaussian-integer SR=2 decomposition (0 error) AND")
    print("          exact realignment norm ||R(rho_exact)||_1 = 9/8 > 1 => SN_C = 2.")

    # 1c. SN_R(rho_exact) <= 3
    u_sr3 = [
        5 * kron(e[0], e[2]) - 4 * kron(e[1], e[3]) - 3 * kron(e[2], e[0]),
        5 * kron(e[3], e[1]) - 3 * kron(e[1], e[3]) + 4 * kron(e[2], e[0]),
        5 * kron(e[0], e[3]) + 4 * kron(e[1], e[2]) - 3 * kron(e[3], e[0]),
        5 * kron(e[2], e[1]) - 3 * kron(e[1], e[2]) - 4 * kron(e[3], e[0]),
    ]
    for v in u_sr3:
        require(Matrix(4, 4, lambda i, j: v[4 * i + j]).rank() == 3, "Real decomposition vector must have exact Schmidt rank 3")
    rec_r = (
        sum((3 * (v * v.T) for v in real_sr2), Matrix.zeros(16, 16))
        + Rational(1, 5) * sum((v * v.T for v in u_sr3), Matrix.zeros(16, 16))
    )
    require(rec_r == R64, "Real SR<=3 decomposition does not reconstruct R64")
    print("[PASS 1c] Exact 8-vector real SR<=3 decomposition verified (0 error) => SN_R <= 3.")

    # 1d. Witness W_ex, W_tilde, explicit linear map Phi_{W_ex}, and indecomposability
    require(W_ex == W_ex.T, "W_ex must be symmetric")
    W_tilde = W_ex + Rational(1, 3) * Matrix.eye(16)
    tr_Wex = (W_ex * R64).trace() / 64
    tr_Wtilde = (W_tilde * R64).trace() / 64
    require(tr_Wex == Rational(-1, 2) and tr_Wtilde == Rational(-1, 6), f"Unexpected witness expectations: {tr_Wex}, {tr_Wtilde}")

    def phi_Wex(X):
        A, B, C, D = X[:2, :2], X[:2, 2:], X[2:, :2], X[2:, 2:]
        skew_blk = sp.BlockMatrix([[D.T - D, C.T], [B.T, A - A.T]]).as_explicit()
        return 2 * X.trace() * Matrix.eye(4) - X + 2 * skew_blk

    C_phi = Matrix.zeros(16, 16)
    for i in range(4):
        for j in range(4):
            Eij = Matrix.zeros(4, 4)
            Eij[i, j] = 1
            blk = phi_Wex(Eij)
            for a in range(4):
                for b in range(4):
                    C_phi[4 * i + a, 4 * j + b] = blk[a, b]
    require(C_phi == W_ex, "Choi matrix of Phi_{W_ex} does not match W_ex")
    print("[PASS 1d] Exact Choi map Phi_{W_ex} verified on all 16 basis elements;")
    print("          Tr(W_ex rho_exact) = -1/2, Tr(W_tilde rho_exact) = -1/6 < 0 (indecomposable).")

    # 1e. Complete zero-float symbolic bridge <M|W_tilde|M> -> derived P_target
    m_syms = sp.symbols("m0:16", real=True)
    M_gen = Matrix(4, 4, lambda i, j: m_syms[4 * i + j])
    m_vec = Matrix(16, 1, lambda idx, _: m_syms[idx])
    A_g, B_g, C_g, D_g = M_gen[:2, :2], M_gen[:2, 2:], M_gen[2:, :2], M_gen[2:, 2:]
    Q_from_W = sp.expand((m_vec.T * W_ex * m_vec)[0, 0])
    Q_block = sp.expand(
        2 * sum(m_syms[k] ** 2 for k in range(16))
        - M_gen.trace() ** 2
        + 4 * (B_g * C_g).trace()
        + 4 * (B_g.det() - C_g.det())
    )
    require(sp.expand(Q_from_W - Q_block) == 0, "Block quadratic form identity Q(M) failed")

    # Exact SO(2) x SO(2) invariance via rational stereographic parametrization
    t1, t2 = sp.symbols("t1 t2", real=True)
    c1, s1_r = (1 - t1**2) / (1 + t1**2), 2 * t1 / (1 + t1**2)
    c2, s2_r = (1 - t2**2) / (1 + t2**2), 2 * t2 / (1 + t2**2)
    R_so = Matrix.diag(Matrix([[c1, -s1_r], [s1_r, c1]]), Matrix([[c2, -s2_r], [s2_r, c2]]))
    M_rot = R_so * M_gen * R_so.T
    A_r, B_r, C_r, D_r = M_rot[:2, :2], M_rot[:2, 2:], M_rot[2:, :2], M_rot[2:, 2:]
    Q_rot = (
        2 * (M_rot.T * M_rot).trace()
        - M_rot.trace() ** 2
        + 4 * (B_r * C_r).trace()
        + 4 * (B_r.det() - C_r.det())
    )
    require(sp.simplify(Q_rot - Q_block) == 0, "SO(2) x SO(2) invariance of Q(M) failed")

    U2 = Matrix([[1, 1], [spI, -spI]]) / spsqrt(2)
    U4 = Matrix.diag(U2, U2)
    require(sp.simplify(U4.H * U4 - Matrix.eye(4)) == Matrix.zeros(4, 4), "U4 must be unitary")
    G_t = sp.simplify(U4.H * R_so * U4)
    require(G_t.is_diagonal(), "G_t must be diagonal in unitary block basis")
    require(sp.simplify(G_t[0, 0] * G_t[1, 1] - 1) == 0, "First SO(2) phase pair product must equal 1")
    require(sp.simplify(G_t[2, 2] * G_t[3, 3] - 1) == 0, "Second SO(2) phase pair product must equal 1")
    require(Matrix([[-2, 0], [-1, 1]]).det() == -2, "Gauge-fixing exponent matrix determinant must equal -2")

    # Schur parametrization on {det(B) != 0}
    r1, s1, y, b, p, q = sp.symbols("r1 s1 y b p q", real=True)
    x0r, x0i, x1r, x1i = sp.symbols("x0r x0i x1r x1i", real=True)
    xvars = [x0r, x0i, x1r, x1i]

    A_t = Matrix([[r1 + spI * s1, y], [y, r1 - spI * s1]])
    B_t = Matrix([[b, p + spI * q], [p - spI * q, b]])
    X_t = Matrix([[x0r + spI * x0i, x1r + spI * x1i], [x1r - spI * x1i, x0r - spI * x0i]])
    adjB = Matrix([[b, -(p + spI * q)], [-(p - spI * q), b]])
    detB = sp.expand(B_t.det())
    D_sub = detB * X_t
    C_sub = sp.expand(X_t * adjB * A_t)
    M_t_sub = Matrix.vstack(Matrix.hstack(A_t, B_t), Matrix.hstack(C_sub, D_sub))
    M_real_sub = sp.simplify(U4 * M_t_sub * U4.H)
    for i in range(4):
        for j in range(4):
            require(sp.expand(sp.im(M_real_sub[i, j])) == 0, f"M_real_sub[{i},{j}] must be purely real")
    require(
        sp.simplify(Matrix.vstack(Matrix.eye(2), X_t * adjB) * Matrix.hstack(A_t, B_t) - M_t_sub)
        == Matrix.zeros(4, 4),
        "Rank-<=2 Schur factorization identity failed",
    )

    u_w = (r1 - spI * s1) * b - y * (p - spI * q)
    v_w = (r1 - spI * s1) * (p + spI * q) - y * b
    require(
        sp.simplify(adjB * A_t - Matrix([[sp.conjugate(u_w), -v_w], [-sp.conjugate(v_w), u_w]]))
        == Matrix.zeros(2, 2),
        "adj(B_t) * A_t identity failed",
    )

    vr = sp.expand(sp.re(v_w))
    vi = sp.expand(sp.im(v_w))
    v2 = sp.expand(vr**2 + vi**2)
    D_val = sp.expand(p**2 + q**2 - b**2)  # = -det(B_t)

    def frob2(Z):
        return sp.expand(sum(sp.re(Z[i, j]) ** 2 + sp.im(Z[i, j]) ** 2 for i in range(2) for j in range(2)))

    frob2_AB = sp.expand(frob2(A_t) + frob2(B_t))
    frob2_CD = sp.expand(frob2(C_sub) + frob2(D_sub))
    Q_0 = sp.expand(
        2 * (frob2_AB + frob2_CD)
        - sp.re(A_t.trace() + D_sub.trace()) ** 2
        + 4 * sp.re((B_t * C_sub).trace())
        + 4 * (sp.re(B_t.det()) - sp.re(C_sub.det()))
    )
    m_sub_vec = Matrix(16, 1, lambda idx, _: sp.expand(M_real_sub[idx // 4, idx % 4]))
    require(sp.expand((m_sub_vec.T * W_ex * m_sub_vec)[0, 0] - Q_0) == 0, "Gauge-fixed Q_0 mismatch with W_ex")

    H0 = Matrix(4, 4, lambda i, j: Rational(1, 2) * sp.diff(Q_0, xvars[i], xvars[j]))
    g0 = Matrix(4, 1, lambda i, _: Rational(1, 2) * sp.diff(Q_0, xvars[i]).subs({xv: 0 for xv in xvars}))
    f0 = sp.expand(Q_0.subs({xv: 0 for xv in xvars}))

    ur_s, ui_s, vr_s, vi_s, Dv_s = sp.symbols("ur ui vr vi Dv", real=True)
    N_sym = Matrix([[ur_s - spI * ui_s, -(vr_s + spI * vi_s)], [-(vr_s - spI * vi_s), ur_s + spI * ui_s]])
    D_sym = -Dv_s * X_t
    C_sym = sp.expand(X_t * N_sym)
    quad_sym = sp.expand(2 * frob2(C_sym) - 4 * sp.re(C_sym.det()) + 2 * frob2(D_sym) - sp.re(D_sym.trace()) ** 2)
    H0_sym = Matrix(4, 4, lambda i, j: Rational(1, 2) * sp.diff(quad_sym, xvars[i], xvars[j]))
    subs_uv = {ur_s: sp.expand(sp.re(u_w)), ui_s: sp.expand(sp.im(u_w)), vr_s: vr, vi_s: vi, Dv_s: D_val}
    require(sp.simplify(H0_sym.subs(subs_uv) - H0) == Matrix.zeros(4, 4), "Symbolic Hessian H0_sym mismatch with H0")

    v2_s = vr_s**2 + vi_s**2
    u2_s = ur_s**2 + ui_s**2
    Aden_s = 2 * v2_s + 2 * u2_s + Dv_s**2
    minors_exp = [
        8 * v2_s,
        32 * v2_s * (Dv_s**2 + 2 * v2_s),
        128 * Dv_s**2 * (v2_s * (Dv_s**2 + 2 * v2_s) + 2 * (ui_s * vr_s - ur_s * vi_s) ** 2),
        512 * Dv_s**4 * v2_s * Aden_s,
    ]
    for k, m_exp in enumerate(minors_exp, start=1):
        require(sp.expand(H0_sym[:k, :k].det() - m_exp) == 0, f"Sylvester minor M_{k} of H_0 mismatch")

    adj_H0_sub = H0_sym.adjugate().subs(subs_uv)
    det_H0_sub = minors_exp[3].subs(subs_uv)
    Ag = [sp.expand(sum(adj_H0_sub[i, j] * g0[j, 0] for j in range(4))) for i in range(4)]
    gAg = sp.expand(sum(g0[i, 0] * Ag[i] for i in range(4)))
    LHS_exact = sp.expand(det_H0_sub * (f0 + Rational(1, 3) * frob2_AB) - gAg)

    P_target_expr, rem = sp.div(LHS_exact, sp.expand(Rational(1024, 3) * D_val**4), r1, s1, y, b, p, q, domain=QQ)
    require(rem == 0, "Nonzero remainder dividing LHS_exact by (1024/3)*D_v^4")
    P_target_expr = sp.expand(P_target_expr)
    P_target_poly = sp.Poly(P_target_expr, r1, s1, y, b, p, q)
    require(all(c.is_Integer for _, c in P_target_poly.terms()), "P_target must have integer coefficients")
    require(len(P_target_poly.terms()) == 242, f"Expected 242 terms in P_target, got {len(P_target_poly.terms())}")

    # Density witness (A = diag(1,-1), B = I_2 -> y=1, b=1, others=0)
    require((detB * v2).subs({r1: 0, s1: 0, y: 1, b: 1, p: 0, q: 0}) == 1, "Density witness det(B)*v_2 == 1 failed")
    print(f"[PASS 1e] Complete symbolic bridge verified (0 residual): derived P_target has {len(P_target_poly.terms())} integer terms,")
    print("          all 4 Sylvester minors of H_0 strictly > 0 on {det(B)!=0, v_2>0}, density witness det(B)*v_2 = 1.")

    # 1f. Verify all 8 SOS Gram blocks by pure-Fraction LDL^T and exact polynomial expansion
    require(len(SOS_CERTIFICATE_BLOCKS) == 8, f"Expected 8 SOS blocks, got {len(SOS_CERTIFICATE_BLOCKS)}")
    local_syms = {"r1": r1, "s1": s1, "y": y, "b": b, "p": p, "q": q}
    sos_expr = sp.Integer(0)
    global_min_pivot = None
    total_basis = 0
    for blk in SOS_CERTIFICATE_BLOCKS:
        basis = [sp.sympify(s, locals=local_syms) for s in blk["basis_polys"]]
        sz = len(basis)
        total_basis += sz
        G_frac = [[Fraction(entry) for entry in row] for row in blk["G_rat"]]
        require(len(G_frac) == sz and all(len(row) == sz for row in G_frac), f"SOS block {blk['name']} dimension mismatch")
        ok, rk, pivs = exact_fraction_ldlt_psd(G_frac)
        require(ok and rk == sz, f"SOS block {blk['name']} failed exact Fraction PD check!")
        mp = min(pivs)
        if global_min_pivot is None or mp < global_min_pivot:
            global_min_pivot = mp
        G_sym = Matrix(sz, sz, lambda i, j: Rational(G_frac[i][j].numerator, G_frac[i][j].denominator))
        p_vec = Matrix(basis)
        sos_expr += (p_vec.T * G_sym * p_vec)[0, 0]

    require(total_basis == 44, f"Expected 44 SOS basis polynomials, got {total_basis}")
    require(sp.expand(sos_expr - P_target_expr) == 0, "SOS expansion sum_k p_k^T G_k p_k != P_target")
    require(global_min_pivot > Fraction(69, 100), f"Global min SOS pivot {global_min_pivot} not > 69/100")
    print(f"[PASS 1f] All 8 SOS Gram blocks ({total_basis} basis polynomials) certified strictly PD by pure-Fraction LDL^T")
    print(f"          (min pivot = {global_min_pivot.numerator}/{global_min_pivot.denominator} > 69/100)")
    print("          AND exact SymPy expansion sum_k p_k^T G_k p_k - P_target_derived == 0!")

    # 1g. Complex SR=2 non-2-positivity witness & classic Breuer-Hall / Robertson checks
    s2 = spsqrt(2)
    M_t_c = Matrix([[1, 0, 0, s2], [0, 1, -s2, 0], [0, -s2 / 2, 1, 0], [s2 / 2, 0, 0, 1]])
    M_c = sp.simplify(U4 * M_t_c * U4.H)
    require(M_c.rank() == 2, "Complex witness M_c must have exact rank 2")
    mc_vec = Matrix(16, 1, lambda idx, _: M_c[idx // 4, idx % 4])
    mc_n2 = sp.simplify((mc_vec.H * mc_vec)[0, 0])
    require(sp.simplify((mc_vec.H * W_ex * mc_vec)[0, 0] / mc_n2) == Rational(-4, 3), "Complex witness on W_ex must give -4/3")
    require(sp.simplify((mc_vec.H * W_tilde * mc_vec)[0, 0] / mc_n2) == Rational(-1, 1), "Complex witness on W_tilde must give -1")

    # Breuer-Hall & Robertson maps on M_4(R) are NOT real 2-positive: M = diag(1,0,1,0)
    U_bh = Matrix([[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, 1], [0, 0, -1, 0]])
    C_bh, C_rob = Matrix.zeros(16, 16), Matrix.zeros(16, 16)
    for i in range(4):
        for j in range(4):
            Eij = Matrix.zeros(4, 4)
            Eij[i, j] = 1
            pb = Eij.trace() * Matrix.eye(4) - Eij - U_bh * Eij.T * U_bh.T
            A, B, C, D = Eij[:2, :2], Eij[:2, 2:], Eij[2:, :2], Eij[2:, 2:]
            R2 = lambda Y: Y.trace() * Matrix.eye(2) - Y
            pr = Rational(1, 2) * sp.BlockMatrix(
                [[D.trace() * Matrix.eye(2), -(B + R2(C))], [-(C + R2(B)), A.trace() * Matrix.eye(2)]]
            ).as_explicit()
            for a in range(4):
                for b_i in range(4):
                    C_bh[4 * i + a, 4 * j + b_i] = pb[a, b_i]
                    C_rob[4 * i + a, 4 * j + b_i] = pr[a, b_i]
    M_viol = Matrix.diag(1, 0, 1, 0)
    require(M_viol.rank() == 2, "M_viol must have rank 2")
    mv = Matrix(16, 1, lambda idx, _: M_viol[idx // 4, idx % 4])
    require((mv.T * C_bh * mv)[0, 0] / (mv.T * mv)[0, 0] == Rational(-1, 1), "Breuer-Hall witness must give -1")
    require((mv.T * C_rob * mv)[0, 0] / (mv.T * mv)[0, 0] == Rational(-1, 2), "Robertson witness must give -1/2")
    print("[PASS 1g] Exact complex SR=2 witness achieves -4/3 on W_ex and -1 on W_tilde;")
    print("          Breuer-Hall (-1) and Robertson (-1/2) violated by real SR=2 state (|00>+|22>)/sqrt(2).")
    return R64


# =============================================================================
# THEOREM 2 VERIFICATION
# =============================================================================

def verify_theorem2(R64):
    print("\n===========================================================================")
    print("  THEOREM 2: EXACT COLLAPSE OF ANCILLA-DPS LEVEL-1, REAL SOS, & LEVEL-2")
    print("===========================================================================")

    # 2a. Level-1 PPT collapse for all k >= 1 (explicit verification on k=2, 3 & general k)
    def build_swap_and_omega(k):
        F = Matrix.zeros(k * k, k * k)
        om = Matrix.zeros(k * k, 1)
        for a in range(k):
            om[a * k + a] = 1
            for b in range(k):
                F[a * k + b, b * k + a] = 1
        return F, om

    def apply_Lambda_sym(sigma_AApBBp, dA, dB, k):
        """Compute (I_{AB} x <Omega_k|_{A'B'}) sigma (I_{AB} x |Omega_k>_{A'B'}) for ordering (A, A', B, B')."""
        N_B = dB * k
        out = Matrix.zeros(dA * dB, dA * dB)
        for i in range(dA):
            for j in range(dB):
                for ip in range(dA):
                    for jp in range(dB):
                        s = sp.Integer(0)
                        for a in range(k):
                            for b in range(k):
                                row = (i * k + a) * N_B + (j * k + a)
                                col = (ip * k + b) * N_B + (jp * k + b)
                                s += sigma_AApBBp[row, col]
                        out[i * dB + j, ip * dB + jp] = sp.simplify(s)
        return out

    def kron_AB_ApBp(X_AB, Y_ApBp, dA, dB, k):
        """Form X_{AB} x Y_{A'B'} in subsystem ordering (A, A', B, B')."""
        N = dA * k * dB * k
        N_B = dB * k
        M = Matrix.zeros(N, N)
        for i in range(dA):
            for a in range(k):
                for j in range(dB):
                    for b in range(k):
                        row = (i * k + a) * N_B + (j * k + b)
                        for ip in range(dA):
                            for ap in range(k):
                                for jp in range(dB):
                                    for bp in range(k):
                                        col = (ip * k + ap) * N_B + (jp * k + bp)
                                        M[row, col] = X_AB[i * dB + j, ip * dB + jp] * Y_ApBp[a * k + b, ap * k + bp]
        return M

    # Symbolic 2x2 matrix test for Level-1 (k=2) and real deg-4 IPT extension (k=2, 3)
    s_syms = sp.symbols("r0:16")
    rho2 = Matrix(4, 4, lambda i, j: s_syms[4 * i + j])
    rho2_TB = partial_transpose_B_sym(rho2, 2, 2)

    for k in (2, 3):
        F_k, om_k = build_swap_and_omega(k)
        # Level-1: sigma = (1/k) rho x I_{k^2}
        sig1 = kron_AB_ApBp(rho2, Rational(1, k) * Matrix.eye(k * k), 2, 2, k)
        require(apply_Lambda_sym(sig1, 2, 2, k) == rho2, f"Level-1 Lambda contraction failed for k={k}")
        require(
            partial_transpose_B_sym(sig1, 2 * k, 2 * k)
            == kron_AB_ApBp(rho2_TB, Rational(1, k) * Matrix.eye(k * k), 2, 2, k),
            f"Level-1 partial transpose identity failed for k={k}",
        )
        # Real degree-4 biquadratic SOS IPT extension:
        #   A_k = I_{k^2} - (1/k) F_k  >= 0  (eigenvalues 1 +- 1/k >= 1/2 > 0)
        #   A_k^{T_{B'}} = I_{k^2} - (1/k) |Omega_k><Omega_k|  >= 0  (eigenvalues 0, 1)
        A_k = Matrix.eye(k * k) - Rational(1, k) * F_k
        A_k_pt = partial_transpose_B_sym(A_k, k, k)
        require(A_k_pt == Matrix.eye(k * k) - Rational(1, k) * (om_k * om_k.T), f"A_k^{{T_B'}} identity failed for k={k}")
        ok_A, _, _ = exact_fraction_ldlt_psd(to_fraction_matrix(A_k))
        ok_Apt, _, _ = exact_fraction_ldlt_psd(to_fraction_matrix(A_k_pt))
        require(ok_A and ok_Apt, f"A_k or A_k^{{T_B'}} failed PSD check for k={k}")
        require((om_k.T * A_k * om_k)[0, 0] == k - 1, f"<Omega_k|A_k|Omega_k> != k-1 for k={k}")
        require((om_k.T * A_k_pt * om_k)[0, 0] == 0, f"<Omega_k|A_k^{{T_B'}}|Omega_k> != 0 for k={k}")

        sig_ipt = Rational(1, k - 1) * (
            kron_AB_ApBp(rho2, A_k, 2, 2, k) + kron_AB_ApBp(rho2_TB, A_k_pt, 2, 2, k)
        )
        require(partial_transpose_B_sym(sig_ipt, 2 * k, 2 * k) == sig_ipt, f"sig_ipt failed exact IPT check for k={k}")
        require(apply_Lambda_sym(sig_ipt, 2, 2, k) == rho2, f"sig_ipt failed Lambda contraction for k={k}")
    print("[PASS 2a] Level-1 PPT collapse (sigma = (1/k) rho x I) verified symbolically for k=2, 3.")

    # 2b. Real degree-4 biquadratic SOS: k=1 counterexample + explicit non-IPT 4x4 rho_exact IPT extension at k=2
    sig_y_kron = Matrix([[0, 0, 0, -1], [0, 0, 1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]])
    require(partial_transpose_B_sym(sig_y_kron, 2, 2) == -sig_y_kron, "sigma_y x sigma_y must be anti-IPT")
    rho_cfr = Rational(1, 4) * (Matrix.eye(4) - sig_y_kron)
    ok_c1, _, _ = exact_fraction_ldlt_psd(to_fraction_matrix(rho_cfr))
    ok_c2, _, _ = exact_fraction_ldlt_psd(to_fraction_matrix(partial_transpose_B_sym(rho_cfr, 2, 2)))
    require(ok_c1 and ok_c2 and (sig_y_kron * rho_cfr).trace() == -1, "k=1 two-rebit counterexample failed")

    # Verify IPT extension explicitly on 4x4 non-IPT state rho_exact = (1/64) R64 at k = 2 (64x64 exact Fraction LDL^T!)
    F_2, om_2 = build_swap_and_omega(2)
    A_2 = Matrix.eye(4) - Rational(1, 2) * F_2
    A_2_pt = partial_transpose_B_sym(A_2, 2, 2)
    R64_TB = partial_transpose_B_sym(R64, 4, 4)
    sig_64 = kron_AB_ApBp(R64, A_2, 4, 4, 2) + kron_AB_ApBp(R64_TB, A_2_pt, 4, 4, 2)
    require(partial_transpose_B_sym(sig_64, 8, 8) == sig_64, "64x64 extension failed exact IPT check")
    require(apply_Lambda_sym(sig_64, 4, 4, 2) == R64, "64x64 extension failed Lambda contraction")
    ok_64, rk_64, _ = exact_fraction_ldlt_psd(to_fraction_matrix(sig_64))
    require(ok_64, "64x64 extension failed exact Fraction PSD check")
    print(f"[PASS 2b] Real degree-4 biquadratic SOS: k=1 counterexample (sigma_y x sigma_y, Tr=-1) AND")
    print(f"          k>=2 exact IPT extension verified (symbolic k=2,3 + explicit 64x64 non-IPT rho_exact, PSD rank={rk_64}).")

    # 2c. Level-2 (T_{BB'}-only) collapse at k=2 via exact SymPy U(2) Clebsch-Gordan decomposition
    def ket3(r1, r2, s):
        v = Matrix.zeros(8, 1)
        v[4 * r1 + 2 * r2 + s] = 1
        return v

    s2 = spsqrt(2)
    s3 = spsqrt(3)

    def sym_b(m1, mb):
        b_terms = [(1, sp.Integer(1))] if mb == 0 else [(0, sp.Integer(-1))]
        if m1 == 1:
            a_terms = [(0, 0, sp.Integer(1))]
        elif m1 == 0:
            a_terms = [(0, 1, 1 / s2), (1, 0, 1 / s2)]
        else:
            a_terms = [(1, 1, sp.Integer(1))]
        v = Matrix.zeros(8, 1)
        for r1, r2, ca in a_terms:
            for s, cb in b_terms:
                v += ca * cb * ket3(r1, r2, s)
        return v

    def asym_b(mb):
        b_terms = [(1, sp.Integer(1))] if mb == 0 else [(0, sp.Integer(-1))]
        a_terms = [(0, 1, 1 / s2), (1, 0, -1 / s2)]
        v = Matrix.zeros(8, 1)
        for r1, r2, ca in a_terms:
            for s, cb in b_terms:
                v += ca * cb * ket3(r1, r2, s)
        return v

    j32 = [
        sym_b(1, 0),
        (1 / s3) * sym_b(1, 1) + spsqrt(Rational(2, 3)) * sym_b(0, 0),
        spsqrt(Rational(2, 3)) * sym_b(0, 1) + (1 / s3) * sym_b(-1, 0),
        sym_b(-1, 1),
    ]
    j12_S = [
        spsqrt(Rational(2, 3)) * sym_b(1, 1) - (1 / s3) * sym_b(0, 0),
        (1 / s3) * sym_b(0, 1) - spsqrt(Rational(2, 3)) * sym_b(-1, 0),
    ]
    j12_A = [asym_b(0), asym_b(1)]

    # Verify exact orthonormality of the 8 CG basis states
    CG_cols = j32 + j12_S + j12_A
    CG_mat = Matrix.hstack(*CG_cols)
    require(sp.simplify(CG_mat.H * CG_mat - Matrix.eye(8)) == Matrix.zeros(8, 8), "CG basis is not orthonormal")

    P32 = sum((v * v.H for v in j32), Matrix.zeros(8, 8))
    P12_SS = sum((v * v.H for v in j12_S), Matrix.zeros(8, 8))
    P12_SA = sum((u * v.H for u, v in zip(j12_S, j12_A)), Matrix.zeros(8, 8))
    P12_AS = P12_SA.H
    P12_AA = sum((v * v.H for v in j12_A), Matrix.zeros(8, 8))

    def omega_weight(M):
        tot = sp.Integer(0)
        for r1 in range(2):
            for r1p in range(2):
                for r2 in range(2):
                    tot += M[4 * r1 + 2 * r2 + r1, 4 * r1p + 2 * r2 + r1p]
        return sp.simplify(tot)

    weights = [omega_weight(P) for P in (P32, P12_SS, P12_SA, P12_AS, P12_AA)]
    require(weights == [0, 3, s3, s3, 1], f"Unexpected CG contraction weights: {weights}")

    def pt_Bp(M):
        R = Matrix.zeros(8, 8)
        for a in range(4):
            for s in range(2):
                for ap in range(4):
                    for sp_i in range(2):
                        R[2 * a + s, 2 * ap + sp_i] = M[2 * a + sp_i, 2 * ap + s]
        return R

    I4_YT = sp.kronecker_product(Matrix.eye(4), Matrix([[0, 1], [-1, 0]]))
    j32_pt = [I4_YT * v for v in j32]
    j12_S_pt = [I4_YT * v for v in j12_S]
    j12_A_pt = [I4_YT * v for v in j12_A]
    CG_pt = Matrix.hstack(*(j32_pt + j12_S_pt + j12_A_pt))
    require(sp.simplify(CG_pt.H * CG_pt - Matrix.eye(8)) == Matrix.zeros(8, 8), "Conjugated CG basis is not orthonormal")

    # Verify exact T_{B'} transformation on all 5 intertwiners (not just first weight!)
    P32_pt = sum((v * v.H for v in j32_pt), Matrix.zeros(8, 8))
    P12_SS_pt = sum((v * v.H for v in j12_S_pt), Matrix.zeros(8, 8))
    P12_SA_pt = sum((u * v.H for u, v in zip(j12_S_pt, j12_A_pt)), Matrix.zeros(8, 8))
    P12_AS_pt = P12_SA_pt.H
    P12_AA_pt = sum((v * v.H for v in j12_A_pt), Matrix.zeros(8, 8))

    require(sp.simplify(pt_Bp(P32) - (Rational(1, 3) * P32_pt + Rational(4, 3) * P12_SS_pt)) == Matrix.zeros(8, 8), "T_{B'}(P32) identity failed")
    require(sp.simplify(pt_Bp(P12_SS) - (Rational(2, 3) * P32_pt - Rational(1, 3) * P12_SS_pt)) == Matrix.zeros(8, 8), "T_{B'}(P12_SS) identity failed")
    require(sp.simplify(pt_Bp(P12_SA) - (-P12_SA_pt)) == Matrix.zeros(8, 8), "T_{B'}(P12_SA) identity failed")
    require(sp.simplify(pt_Bp(P12_AS) - (-P12_AS_pt)) == Matrix.zeros(8, 8), "T_{B'}(P12_AS) identity failed")
    require(sp.simplify(pt_Bp(P12_AA) - P12_AA_pt) == Matrix.zeros(8, 8), "T_{B'}(P12_AA) identity failed")

    # Therefore setting X_32 = X_{12,SS} yields:
    #   pt_Bp(P32 + P12_SS) == P32_pt + P12_SS_pt  (exact identity!)
    require(sp.simplify(pt_Bp(P32 + P12_SS) - (P32_pt + P12_SS_pt)) == Matrix.zeros(8, 8), "T_{B'}(P32 + P12_SS) invariance failed")

    # Verify explicit feasible construction on symbolic 2x2 matrix rho2 (exact symbolic identity!)
    dA, dB = 2, 2
    sym_cols = [
        Matrix([1, 0, 0, 0]),
        Matrix([0, 1 / s2, 1 / s2, 0]),
        Matrix([0, 0, 0, 1]),
    ]
    asym_cols = [Matrix([0, 1 / s2, -1 / s2, 0])]
    S_A = Matrix.hstack(*sym_cols)  # 4 x 3
    A_A = Matrix.hstack(*asym_cols)  # 4 x 1
    U_A = Matrix.hstack(S_A, A_A)  # 4 x 4 orthogonal
    require(sp.simplify(U_A.T * U_A - Matrix.eye(4)) == Matrix.zeros(4, 4), "U_A must be orthogonal")

    P_Sym = S_A * S_A.T
    P_Asym = A_A * A_A.T
    K_inv = (1 / s3) * P_Sym + P_Asym
    K_inv_B = sp.kronecker_product(K_inv, Matrix.eye(dB))
    U_A_B = sp.kronecker_product(U_A, Matrix.eye(dB))

    # Build rho_{A1 B} x |0><0|_{A2} reordered to (A1, A2, B)
    rho_A1A2B = Matrix.zeros(dA * dA * dB, dA * dA * dB)
    for a1 in range(dA):
        for b in range(dB):
            for a1p in range(dA):
                for bp in range(dB):
                    row = (a1 * dA + 0) * dB + b
                    col = (a1p * dA + 0) * dB + bp
                    rho_A1A2B[row, col] = rho2[a1 * dB + b, a1p * dB + bp]

    X12 = sp.simplify(U_A_B.T * K_inv_B * rho_A1A2B * K_inv_B * U_A_B)
    nS = 3 * dB
    S_B = sp.kronecker_product(S_A, Matrix.eye(dB))
    A_B = sp.kronecker_product(A_A, Matrix.eye(dB))
    M_rec = sp.simplify(
        3 * (S_B * X12[:nS, :nS] * S_B.T)
        + s3 * (S_B * X12[:nS, nS:] * A_B.T)
        + s3 * (A_B * X12[nS:, :nS] * S_B.T)
        + 1 * (A_B * X12[nS:, nS:] * A_B.T)
    )
    # Trace over A2:
    rho_out = Matrix.zeros(dA * dB, dA * dB)
    for a1 in range(dA):
        for b in range(dB):
            for a1p in range(dA):
                for bp in range(dB):
                    tot = sp.Integer(0)
                    for a2 in range(dA):
                        tot += M_rec[(a1 * dA + a2) * dB + b, (a1p * dA + a2) * dB + bp]
                    rho_out[a1 * dB + b, a1p * dB + bp] = sp.simplify(tot)
    require(sp.simplify(rho_out - rho2) == Matrix.zeros(4, 4), "Level-2 contraction did not recover rho2")

    # Check partial-transpose block relation Y12 = diag(I, -I) X12^{T_B} diag(I, -I) commutes with K_inv and U_A:
    rho_A1A2B_TB = partial_transpose_B_sym(rho_A1A2B, dA * dA, dB)
    X12_TB = partial_transpose_B_sym(X12, dA * dA, dB)
    require(
        sp.simplify(X12_TB - U_A_B.T * K_inv_B * rho_A1A2B_TB * K_inv_B * U_A_B) == Matrix.zeros(8, 8),
        "Level-2 partial-transpose commutation identity failed",
    )
    print("[PASS 2c] Level-2 (T_{BB'}-only) collapse at k=2 verified by exact SymPy U(2) CG algebra:")
    print("          weights = (0, 3, sqrt(3), sqrt(3), 1), exact T_{B'} spin transform, and")
    print("          exact symbolic contraction Lambda(Tr_{(AA')_2}(tau)) == rho_{AB} (0 error).")


# =============================================================================
# PROPOSITION 3 VERIFICATION (Gr(2,4) Plucker Dimension, Homogeneity & Examples)
# =============================================================================

def verify_proposition3(R64):
    print("\n===========================================================================")
    print("  PROPOSITION 3: HOLOMORPHIC Gr(2,4) PLUCKER DIMENSION & HOMOGENEITY CHECKS")
    print("===========================================================================")

    # 3a. Exact Hilbert function of Gr(2,4) subset CP^5 modulo Plucker quadric p01*p23 - p02*p13 + p03*p12:
    # A degree-d monomial in 6 Plucker variables is in normal form iff it is NOT divisible by p01*p23!
    # Count = C(d+5, 5) - C(d+3, 5).
    def dim_H0_Gr24(d):
        from math import comb
        return comb(d + 5, 5) - (comb(d + 3, 5) if d >= 2 else 0)

    require(dim_H0_Gr24(4) == 105, "Expected dim H^0(Gr(2,4), O(4)) == 105")
    require(dim_H0_Gr24(5) == 196, "Expected dim H^0(Gr(2,4), O(5)) == 196")
    # Verify explicitly by enumerating all degree-4 and degree-5 monomials not divisible by p01*p23
    from itertools import combinations_with_replacement
    nf4 = [m for m in combinations_with_replacement(range(6), 4) if not (0 in m and 5 in m)]
    nf5 = [m for m in combinations_with_replacement(range(6), 5) if not (0 in m and 5 in m)]
    require(len(nf4) == 105 and len(nf5) == 196, f"Normal-form counts mismatch: {len(nf4)}, {len(nf5)}")

    # 3b. Verify exact GL(2) transformation det(M((n,v)G)) == (det G)^4 * det(M(n,v)) via block Kronecker identity:
    g00, g01, g10, g11 = sp.symbols("g00 g01 g10 g11")
    G2 = Matrix([[g00, g01], [g10, g11]])
    G8 = sp.kronecker_product(G2, Matrix.eye(4))
    require(sp.factor(G8.det()) == (g00 * g11 - g01 * g10) ** 4, "GL(2) Kronecker determinant identity failed")

    # 3c. Exact Section 5 examples:
    #   (i) Symmetric exception rho_exact: n=|0>, v=|1>, b=-|1>, c1=c2=|0> => |00> - |11> in V_1 cap V_2
    R64_TB = partial_transpose_B_sym(R64, 4, 4)
    e = [Matrix([1 if i == k else 0 for i in range(4)]) for k in range(4)]
    psi_exc = sp.kronecker_product(e[0], e[0]) - sp.kronecker_product(e[1], e[1])
    ker1 = R64.nullspace()
    ker2 = R64_TB.nullspace()
    require(len(ker1) == 9 and len(ker2) == 9, "Expected birank (7,7) nullspaces of dimension 9")
    K1 = Matrix.vstack(*[k.T for k in ker1])
    K2 = Matrix.vstack(*[k.T for k in ker2])
    require(K1 * psi_exc == Matrix.zeros(9, 1) and K2 * psi_exc == Matrix.zeros(9, 1), "|00>-|11> must lie in V_1 cap V_2")
    M1_exc = Matrix.hstack(K1 * sp.kronecker_product(e[0], Matrix.eye(4)), K1 * sp.kronecker_product(e[1], Matrix.eye(4)))
    M2_exc = Matrix.hstack(K2 * sp.kronecker_product(e[0], Matrix.eye(4)), K2 * sp.kronecker_product(e[1], Matrix.eye(4)))
    require(M1_exc.rank() <= 7 and M2_exc.rank() <= 7, "Expected rank(M_i(|0>,|1>)) <= 7 on rho_exact")

    #   (ii) Special-subspace codimension drop: 6-dim V_1 containing |0> x C^4 has K_spec(|0> x I_4) = 0,
    #        so rank M_spec(|0>, v) <= 4 <= 7 for every v in C^4 (Schubert plane of codimension 2 < 9 - 6 = 3).
    V1_spec_cols = [sp.kronecker_product(e[0], e[j]) for j in range(4)] + [
        sp.kronecker_product(e[1], e[0]),
        sp.kronecker_product(e[2], e[0]),
    ]
    V1_spec = Matrix.hstack(*V1_spec_cols)
    require(V1_spec.rank() == 6, "Special subspace V1_spec must have dimension 6")
    K_spec = Matrix.vstack(*[k.T for k in V1_spec.T.nullspace()])
    require(K_spec.rows == 10, "Expected 10-dimensional orthogonal complement for V1_spec")
    require(K_spec * sp.kronecker_product(e[0], Matrix.eye(4)) == Matrix.zeros(10, 4), "K_spec(|0> x I_4) must vanish identically")

    print("[PASS 3a] Exact Grassmannian Hilbert function verified: dim H^0(Gr(2,4), O(4)) = 105,")
    print("          dim H^0(Gr(2,4), O(5)) = 196 (normal forms mod Plucker quadric).")
    print("[PASS 3b] Exact GL(2) Plucker homogeneity identity det(G x I_4) = (det G)^4 verified.")
    print("[PASS 3c] Exact Section 5 examples verified: rho_exact admissible product vector |00>-|11> in V_1 cap V_2,")
    print("          and 6-dim V_1 supset |0> x C^4 codimension-drop witness (K_spec(|0> x I_4) == 0).")
    print("          (Note: floating-point numerical diagnostics in Remark 3(2)-(3) are not replayed here.)")


def main():
    t0 = time.time()
    R64 = verify_theorem1()
    verify_theorem2(R64)
    verify_proposition3(R64)
    print("\n===========================================================================")
    print(f"  ALL ZERO-FLOAT EXACT VERIFICATIONS PASSED (elapsed: {time.time() - t0:.2f}s)")
    print("===========================================================================")


if __name__ == "__main__":
    main()
