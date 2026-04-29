# Park 2025 CC-MM Reproduction Notes

This folder is a first reproducibility scaffold for:

> Ciphertext-Ciphertext Matrix Multiplication: Fast for Large Matrices

The paper's main algorithms map as follows:

- Algorithm 1: `tweak` in `ccmm_model.py`
- Algorithm 2: `transpose_rows` in `ccmm_model.py`
- Algorithm 3: `cc_mm_degree2` in `ccmm_model.py`

The Python model is an algebraic correctness model over
`R_q = Z_q[X] / (X^N + 1)`.  It is intentionally not an HE implementation.
It verifies the indexing in `Tweak`, the ciphertext-matrix-transpose schedule,
and the CC-MM matrix-form reduction before the same schedule is implemented
against FIDESlib/OpenFHE ciphertext objects.

## Run the local model

From the workspace root:

```powershell
& 'C:\Users\xyx\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' repro_ccmm\run_tests.py
```

Expected output:

```text
all CC-MM model tests passed
```

## What is already checked

- Plain Algorithm 2 output equals ordinary matrix transpose for random matrices.
- Row-wise and column-wise matrix-form equations decrypt to the same message.
- Algorithm 3, stopped just before relinearization/rescale, decrypts as a
  degree-2 ciphertext to `U * V`.

The model uses an oracle for C-MT on ciphertext components in the CC-MM test.
That is deliberate: Algorithm 2 applies automorphism plus key switching to full
ciphertexts, so the resulting `(A, B)` components are not obtained by simply
running plaintext transpose independently on `A` and `B`.

## FIDESlib/GPU port plan

FIDESlib 2.0 is a CUDA CKKS library interoperable with OpenFHE.  Its public API
already supports GPU context loading, ciphertext arithmetic, rotations,
rescale, bootstrap, and device selection.  For this paper, the missing/critical
piece is exposing the coefficient-domain automorphism/key-switching path needed
by Algorithm 2.

Implementation stages:

1. Build a FIDESlib smoke test on a CUDA machine.
2. Add a backend wrapper for ring operations used by Algorithm 2:
   `add`, `sub`, `multMonomial`, coefficient `automorph`, and `keySwitch`.
3. Implement `Tweak` over vectors of FIDESlib ciphertexts.
4. Implement `Transpose` with automorphism keys for odd indices `2j+1`.
5. Implement Algorithm 3, using modular PP-MM for the four block products
   `M00`, `M01`, `M10`, `M11`.
6. Move the modular PP-MM to GPU.  This is the largest acceleration target:
   Table 5 in the paper reports PP-MM as the dominant cost.
7. Add lightweight key generation/update for the small-key variant.

## Current local limitation

This Windows workspace currently has no visible CUDA/CMake toolchain:

- `nvidia-smi`: not found
- `nvcc`: not found
- `cmake`: not found

So the included work is the verified algorithm model plus a FIDESlib port
blueprint, not a compiled FIDESlib benchmark.
