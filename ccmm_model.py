"""Executable algebra model for Park 2025 CC-MM.

This module models Algorithms 1-3 from "Ciphertext-Ciphertext Matrix
Multiplication: Fast for Large Matrices" over R_q = Z_q[X] / (X^N + 1).

It is not a homomorphic-encryption implementation.  The goal is to verify the
indexing, ring automorphisms, C-MT orientation, and the matrix-form CC-MM
reduction before wiring the same schedule into a FIDESlib/OpenFHE backend.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import random
from typing import Iterable

Poly = list[int]
Matrix = list[list[int]]


def _check_power_of_two(n: int) -> None:
    if n <= 0 or n & (n - 1):
        raise ValueError(f"expected a positive power of two, got {n}")


def _check_square_matrix(a: Matrix) -> None:
    if not a or any(len(row) != len(a) for row in a):
        raise ValueError("expected a non-empty square matrix")


def mod_matrix(a: Matrix, q: int) -> Matrix:
    return [[x % q for x in row] for row in a]


def zeros(n: int) -> Matrix:
    return [[0 for _ in range(n)] for _ in range(n)]


def eye(n: int) -> Matrix:
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def transpose(a: Matrix) -> Matrix:
    return [list(row) for row in zip(*a)]


def mat_add(a: Matrix, b: Matrix, q: int) -> Matrix:
    return [[(x + y) % q for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def mat_sub(a: Matrix, b: Matrix, q: int) -> Matrix:
    return [[(x - y) % q for x, y in zip(ar, br)] for ar, br in zip(a, b)]


def matmul(a: Matrix, b: Matrix, q: int) -> Matrix:
    n = len(a)
    m = len(b[0])
    k_dim = len(b)
    out = [[0 for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for k in range(k_dim):
            aik = a[i][k] % q
            if aik == 0:
                continue
            brow = b[k]
            for j in range(m):
                out[i][j] = (out[i][j] + aik * brow[j]) % q
    return out


def poly_add(a: Poly, b: Poly, q: int) -> Poly:
    return [(x + y) % q for x, y in zip(a, b)]


def poly_sub(a: Poly, b: Poly, q: int) -> Poly:
    return [(x - y) % q for x, y in zip(a, b)]


def poly_neg(a: Poly, q: int) -> Poly:
    return [(-x) % q for x in a]


def poly_scale(a: Poly, c: int, q: int) -> Poly:
    return [(c * x) % q for x in a]


def mul_x_power(a: Poly, power: int, q: int) -> Poly:
    """Multiply a polynomial by X^power in Z_q[X]/(X^N+1)."""
    n = len(a)
    out = [0] * n
    power %= 2 * n
    for i, coeff in enumerate(a):
        exp = (i + power) % (2 * n)
        sign = 1
        if exp >= n:
            exp -= n
            sign = -1
        out[exp] = (out[exp] + sign * coeff) % q
    return out


def automorphism(a: Poly, index: int, q: int) -> Poly:
    """Apply X -> X^index to a ring element."""
    n = len(a)
    if math.gcd(index, 2 * n) != 1:
        raise ValueError(f"automorphism index {index} is not invertible mod {2*n}")
    out = [0] * n
    for i, coeff in enumerate(a):
        exp = (i * index) % (2 * n)
        sign = 1
        if exp >= n:
            exp -= n
            sign = -1
        out[exp] = (out[exp] + sign * coeff) % q
    return out


def ring_mul(a: Poly, b: Poly, q: int) -> Poly:
    n = len(a)
    out = [0] * n
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            if bj == 0:
                continue
            exp = i + j
            sign = 1
            if exp >= n:
                exp -= n
                sign = -1
            out[exp] = (out[exp] + sign * ai * bj) % q
    return out


def tweak(ct: Matrix, q: int) -> Matrix:
    """Algorithm 1.

    Input is n ring elements represented as rows of coefficients.  If N is the
    ring degree, output[j] = sum_i X^(2*i*j*N/n) * input[i].
    """
    n = len(ct)
    if n == 0:
        return []
    _check_power_of_two(n)
    ring_n = len(ct[0])
    if any(len(row) != ring_n for row in ct):
        raise ValueError("all ring elements must have the same degree")
    if n == 1:
        return [ct[0][:]]

    out: Matrix = [[0] * ring_n for _ in range(n)]
    out[0] = ct[0][:]
    for ell in range(int(math.log2(n))):
        block = 1 << ell
        stride = n // (1 << (ell + 1))
        aux = tweak([ct[(2 * j + 1) * stride] for j in range(block)], q)
        for j in range(block):
            term = mul_x_power(aux[j], (ring_n // block) * j, q)
            out[j + block] = poly_sub(out[j], term, q)
            out[j] = poly_add(out[j], term, q)
    return out


def transpose_rows(ct_rows: Matrix, q: int) -> Matrix:
    """Algorithm 2.

    The input rows are ciphertext/message coefficient vectors.  The returned
    rows are the output ciphertext vectors, so for plaintext matrices this is
    the usual matrix transpose.
    """
    _check_square_matrix(ct_rows)
    n = len(ct_rows)
    _check_power_of_two(n)
    inv_n = pow(n, -1, q)

    aux = tweak([mul_x_power(ct_rows[i], i, q) for i in range(n)], q)
    aux_prime: Matrix = []
    for j in range(n):
        odd = 2 * j + 1
        inv_odd = pow(odd, -1, 2 * n)
        source = (inv_odd - 1) // 2
        val = poly_scale(aux[source], inv_n, q)
        aux_prime.append(automorphism(val, odd, q))

    doubled = tweak(aux_prime, q)
    out: Matrix = [[0] * n for _ in range(n)]
    for j in range(n):
        out[j] = poly_neg(mul_x_power(doubled[(n - j) % n], n - j, q), q)
    return out


def right_mul_matrix(poly: Poly, q: int) -> Matrix:
    """Matrix T such that row_vector @ T = row_vector * poly in R_q."""
    n = len(poly)
    rows: Matrix = []
    for i in range(n):
        basis = [0] * n
        basis[i] = 1
        rows.append(ring_mul(basis, poly, q))
    return rows


def left_mul_matrix(poly: Poly, q: int) -> Matrix:
    """Matrix T such that T @ col_vector = poly * col_vector in R_q."""
    n = len(poly)
    cols: Matrix = []
    for i in range(n):
        basis = [0] * n
        basis[i] = 1
        cols.append(ring_mul(poly, basis, q))
    return transpose(cols)


def cmt_row_to_column_matrix(component_rows: Matrix, q: int) -> Matrix:
    """Convert row-wise component storage into column-wise matrix-form storage."""
    return transpose(transpose_rows(component_rows, q))


def cmt_column_to_row_matrix(component_columns: Matrix, q: int) -> Matrix:
    """Convert column-wise matrix-form storage into row-wise component storage."""
    return transpose_rows(transpose(component_columns), q)


@dataclass(frozen=True)
class RowwiseCiphertext:
    a: Matrix
    b: Matrix


@dataclass(frozen=True)
class ColumnwiseCiphertext:
    a: Matrix
    b: Matrix


@dataclass(frozen=True)
class Degree2Ciphertext:
    c2: Matrix
    c1: Matrix
    c0: Matrix


def make_rowwise_ciphertext(message: Matrix, sk: Poly, q: int, rng: random.Random) -> RowwiseCiphertext:
    _check_square_matrix(message)
    n = len(message)
    a = [[rng.randrange(q) for _ in range(n)] for _ in range(n)]
    t_sk = right_mul_matrix(sk, q)
    b = mat_sub(mod_matrix(message, q), matmul(a, t_sk, q), q)
    return RowwiseCiphertext(a, b)


def make_columnwise_ciphertext(message: Matrix, sk: Poly, q: int, rng: random.Random) -> ColumnwiseCiphertext:
    _check_square_matrix(message)
    n = len(message)
    a = [[rng.randrange(q) for _ in range(n)] for _ in range(n)]
    fsk = automorphism(sk, 2 * n - 1, q)
    b = mat_sub(mod_matrix(message, q), matmul(left_mul_matrix(fsk, q), a, q), q)
    return ColumnwiseCiphertext(a, b)


def decrypt_rowwise(ct: RowwiseCiphertext, sk: Poly, q: int) -> Matrix:
    return mat_add(matmul(ct.a, right_mul_matrix(sk, q), q), ct.b, q)


def decrypt_columnwise(ct: ColumnwiseCiphertext, sk: Poly, q: int) -> Matrix:
    fsk = automorphism(sk, 2 * len(sk) - 1, q)
    return mat_add(matmul(left_mul_matrix(fsk, q), ct.a, q), ct.b, q)


def decrypt_degree2(ct: Degree2Ciphertext, sk: Poly, q: int) -> Matrix:
    sk2 = ring_mul(sk, sk, q)
    part2 = matmul(ct.c2, right_mul_matrix(sk2, q), q)
    part1 = matmul(ct.c1, right_mul_matrix(sk, q), q)
    return mat_add(mat_add(part2, part1, q), ct.c0, q)


def cmt_row_to_column_oracle(ct: RowwiseCiphertext, sk: Poly, q: int, rng: random.Random) -> ColumnwiseCiphertext:
    """Message-level stand-in for Algorithm 2 including key switching.

    Algorithm 2 acts on full ciphertexts.  The automorphism line includes key
    switching, so the resulting (A, B) components cannot be obtained by applying
    ``transpose_rows`` independently to A and B in this simple algebra model.
    """
    return make_columnwise_ciphertext(decrypt_rowwise(ct, sk, q), sk, q, rng)


def cmt_column_to_row_oracle(ct: ColumnwiseCiphertext, sk: Poly, q: int, rng: random.Random) -> RowwiseCiphertext:
    return make_rowwise_ciphertext(decrypt_columnwise(ct, sk, q), sk, q, rng)


def cc_mm_degree2(u: Matrix, v: Matrix, sk: Poly, q: int, rng: random.Random) -> Degree2Ciphertext:
    """Algorithm 3 up to the relinearization/rescale boundary.

    The paper's final line relinearizes c2 from sk^2 to sk and rescales.  This
    algebra model stops just before that cryptographic step and verifies the
    degree-2 ciphertext still decrypts to U*V.
    """
    ct_u = make_rowwise_ciphertext(u, sk, q, rng)
    ct_v = make_rowwise_ciphertext(v, sk, q, rng)

    ct_u_col = cmt_row_to_column_oracle(ct_u, sk, q, rng)

    m00 = matmul(ct_u_col.a, ct_v.a, q)
    m01 = matmul(ct_u_col.a, ct_v.b, q)
    m10 = matmul(ct_u_col.b, ct_v.a, q)
    m11 = matmul(ct_u_col.b, ct_v.b, q)

    check = cmt_column_to_row_oracle(ColumnwiseCiphertext(m01, zeros(len(u))), sk, q, rng)
    hat = cmt_column_to_row_oracle(ColumnwiseCiphertext(m00, zeros(len(u))), sk, q, rng)

    c2 = hat.a
    c1 = mat_add(mat_add(hat.b, check.a, q), m10, q)
    c0 = mat_add(check.b, m11, q)
    return Degree2Ciphertext(c2, c1, c0)


def random_matrix(n: int, q: int, rng: random.Random) -> Matrix:
    return [[rng.randrange(q) for _ in range(n)] for _ in range(n)]


def random_sparse_secret(n: int, rng: random.Random) -> Poly:
    return [rng.choice([-1, 0, 1]) for _ in range(n)]


def assert_matrix_equal(a: Matrix, b: Matrix, label: str = "matrix") -> None:
    if a != b:
        raise AssertionError(f"{label} mismatch:\nleft={a}\nright={b}")


def run_self_tests() -> None:
    rng = random.Random(20250429)
    for n in (2, 4, 8):
        q = 12289
        sk = random_sparse_secret(n, rng)
        for _ in range(20):
            m = random_matrix(n, q, rng)
            assert_matrix_equal(transpose_rows(m, q), transpose(m), "C-MT plaintext transpose")

            ct = make_rowwise_ciphertext(m, sk, q, rng)
            assert_matrix_equal(decrypt_rowwise(ct, sk, q), mod_matrix(m, q), "rowwise decrypt")

            ct_col = cmt_row_to_column_oracle(ct, sk, q, rng)
            assert_matrix_equal(decrypt_columnwise(ct_col, sk, q), mod_matrix(m, q), "C-MT row-to-column oracle")

            u = random_matrix(n, q, rng)
            v = random_matrix(n, q, rng)
            degree2 = cc_mm_degree2(u, v, sk, q, rng)
            expected = matmul(u, v, q)
            assert_matrix_equal(decrypt_degree2(degree2, sk, q), expected, "CC-MM degree-2 decrypt")


if __name__ == "__main__":
    run_self_tests()
    print("ccmm_model self-tests passed")
