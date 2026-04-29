import random

from ccmm_model import (
    assert_matrix_equal,
    cc_mm_degree2,
    decrypt_degree2,
    matmul,
    random_matrix,
    random_sparse_secret,
    run_self_tests,
    transpose,
    transpose_rows,
)


def test_self_tests():
    run_self_tests()


def test_plain_cmt_matches_transpose():
    rng = random.Random(17)
    q = 12289
    for n in (2, 4, 8):
        for _ in range(10):
            m = random_matrix(n, q, rng)
            assert_matrix_equal(transpose_rows(m, q), transpose(m))


def test_ccmm_degree2_decrypts_to_product():
    rng = random.Random(29)
    q = 12289
    for n in (2, 4, 8):
        sk = random_sparse_secret(n, rng)
        u = random_matrix(n, q, rng)
        v = random_matrix(n, q, rng)
        ct = cc_mm_degree2(u, v, sk, q, rng)
        assert_matrix_equal(decrypt_degree2(ct, sk, q), matmul(u, v, q))
