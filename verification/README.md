# Verification files for Spherical Designs with (t+1)² Points

This supplement accompanies the 44-page manuscript with Section 9 and Appendices A–C. The main verification protocol is in Section 8.2 (pages 28–29). Appendix C.13 (page 44) gives the compiler settings. The article PDF and TeX source are distributed separately.

## Check this copy

Extract the ZIP into an empty, writable directory. From that directory, before running any computation, use the following command with Python 3.

    python inventory.py

This uses the standard library to check SHA-256 digests, point counts and the coverage of the recorded results. It does not recompute the inequalities. The original integer inputs, checking programs, C sources and numerical records are unchanged. This edition omits earlier manuscripts and unrelated development files. Its file list is in SHA256SUMS. Some programs generate tables or overwrite logs, so keep the ZIP and run the checks on a fresh extraction.

## File map

| Article | Working directory | Inputs and reference outputs |
| --- | --- | --- |
| Sections 3–4 | uniform/bridge | fixed.txt, boxes/ and logs/ for 25 intervals, certificate.log |
| Sections 5–6 | uniform/arc | Polar orders 1–309, initial errors and run logs |
| Section 7 | uniform/wind | low.txt, high-order estimates and run logs |
| Appendix A | 101-256 | 156 files in nodes/, results.csv |
| Appendix B | 257-300 | 44 integer files named by degree, degrees.csv, results.csv |
| Appendix C | 301-999 | 699 files in points/, results.log |

The finite ranges cover 101–999. The uniform estimates start at 999, so the endpoint is covered twice. Degrees 1–100 use the published result cited as reference [3] in the manuscript. Section 9 uses an analytic argument and requires no further numerical input. The integer files encode approximate starting configurations.

## Environment

The reference platform was Windows x86-64 with Python 3.13.2, NumPy 2.4.5, SciPy 1.17.1, and python-flint 0.9.0. The supplied requirements.txt records those Python library versions. Use a 64-bit environment and set one OpenBLAS thread per worker before launching Python.

    python -m pip install -r requirements.txt

In PowerShell use `$env:OPENBLAS_NUM_THREADS='1'`. In a POSIX shell use `export OPENBLAS_NUM_THREADS=1`. Follow the arithmetic assumptions in Sections 6.6–6.7, 8.2 and C.8–C.13. These include binary64 operations with round-to-nearest-even, gradual underflow and full-precision binary64 dot products. Avoid fast-math and unsafe reassociation. Only C source is distributed. See the build steps below.

## Uniform estimates

Run each command in the indicated working directory. Preserve the relative positions of the three directories.

### uniform/bridge

    python batch.py all2

Expect 25 successful checks and ALL BINS PASSED. The per-interval logs are replaced by this run. The original summary is in certificate.log.

### uniform/arc

    python checks.py
    python momtables.py
    python rows.py
    python tiny.py 0
    python tiny.py 1
    python dual.py
    python batch.py

Run these commands in order. The second and third commands create the tables in data/. The corresponding records are numbers.log, moments.log, rows.log, tiny0.log, tiny1.log, dual.log and checked.log. Coarse intervals can be subdivided. The last command must finish with DONE and every single order must be covered. An optional Taylor-bound check is available via `python bounds.py` with its reference record bounds.log.

### uniform/wind

    python fibers.py
    python testmask.py
    python checks.py

The reference logs are fibers.log, testmask.log and numbers.log. The supplied entry points select the coefficient file low.txt. The high-order range begins at order 310.

## Finite certificates

### 101-256

    python verify.py

The default integer products use NumPy. The optional C accelerator gram.c can be built in the same directory. On Windows with Zig use

    zig cc -std=c11 -O3 -march=native -shared gram.c -o gram.dll

On Linux with GCC or Clang use

    cc -O3 -march=native -std=c11 -shared -fPIC gram.c -o gram.so

A single-degree check is `python verify.py 101`. The helper `python expand.py 101` outputs the approximate Cartesian coordinates for that degree.

### 257-300

    python check.py 2

The argument sets the worker count. The recorded run covers 12,298 order tests including order zero. To check only degrees 257 and 258, use `python check.py 2 257 258`.

### 301-999

First compile waves.c for an x86-64-v3 processor with hardware FMA. Keep the explicit fused multiply-add operations in the source. Select one of the commands below, according to platform.

Windows with Zig 0.14.1

    zig cc -O3 -march=x86_64_v3 -ffp-contract=off -shared waves.c -o waves.dll

Linux with GCC

    gcc -O3 -march=x86-64-v3 -ffp-contract=off -fPIC -shared waves.c -lm -o waves.so

Then run

    python native.py
    python verify.py 301
    python checkrange.py 301 999 4

The first command compares selected values against Arb, the second checks degree 301, and the third checks all 699 degrees with four workers. The recorded maximum in results.log is 0.1038656 at degree 313. Section C.13 explains the acceptance test and rounding allowance.
