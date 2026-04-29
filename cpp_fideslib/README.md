# FIDESlib Smoke Target

This is a minimal downstream CMake target for checking that FIDESlib is
installed and can run on a CUDA device.  It is not the CC-MM implementation
yet; it is the first build target to validate the GPU/OpenFHE/FIDESlib stack.

FIDESlib requirements from its upstream README:

- CUDA 12 or newer
- CMake 3.25.2 or newer
- Clang >= 17 or GCC >= 11
- OpenMP development library
- Patched OpenFHE 1.4.2, installable through FIDESlib's
  `FIDESLIB_INSTALL_OPENFHE=ON`

Example build on a CUDA Linux machine:

```bash
cmake -S repro_ccmm/cpp_fideslib -B build/fides-smoke \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH=/path/to/fideslib/install
cmake --build build/fides-smoke -j
./build/fides-smoke/fides_smoke
```

After this smoke test passes, the CC-MM backend should be added here by
wrapping the lower-level FIDESlib CKKS ciphertext operations used by the paper:

- monomial multiplication by `X^k`
- coefficient automorphism `X -> X^(2j+1)`
- key switching for those automorphisms
- modular matrix multiplication for Algorithm 3 line 2
