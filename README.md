# Mp_p-1_gpu

GPU **P-1** and **P+1** factoring of Mersenne numbers `M_p = 2^p - 1`, both with
two stages. Windows / MSVC. Nothing to install to run it: no CUDA or OpenCL
SDK, and GMP (used for the CPU gcd step since 1.8) is linked statically, so
there's no DLL for it either.

> **Licence: GPLv3.** Derived from [gpuowl / PRPLL](https://github.com/preda/gpuowl)
> by Mihai Preda and George Woltman — see [ATTRIBUTION.md](ATTRIBUTION.md).

---

## Download

**[Get the latest release](https://github.com/sallerk/Mp_p-1_gpu/releases/latest)**
— a prebuilt 64-bit Windows binary. Nothing to install: no Visual Studio, no
CUDA Toolkit, no OpenCL SDK. The only requirement is `OpenCL.dll`, which ships
with your GPU driver. Unzip it anywhere and run it.

The executable is not code-signed, so the first launch will probably raise
SmartScreen — *More info* → *Run anyway*. If you would rather not run a
stranger's binary, building it yourself takes about a minute (see Quick start).

Every version before it is on the
[Releases page](https://github.com/sallerk/Mp_p-1_gpu/releases), newest first,
each with its own notes on what changed. Those older releases are source only —
their binaries are no longer distributed — but every one is still a tag in this
repository, so its exact source is a checkout away (`git checkout v1.4`), and
each builds the same way. [CHANGELOG.md](CHANGELOG.md) is the same history in
one file.

GitHub's green *Code → Download ZIP* button gives you the current source only.
Each earlier version's source is at its tag, and its release page has a ZIP of
it.

## Speed

Full P-1 runs (stage 1 to B1, stage 2 to B2) at five exponents, same GPU
(NVIDIA RTX 3070), same bounds throughout (B1=100,000, B2=2,000,000). No
checkpoint, no tuning cache. 1.8's M82589933 row is two runs agreeing within
2%; every other row is a single clean run in a fresh sandbox with no
tune.txt/fft-verified.txt/checkpoint carried over from any other run. Every
PrMers `setup` figure is wall-clock total minus PrMers's own two reported
`Elapsed time` figures (stage 1, stage 2) — it isn't printed directly, so
this needed timing the process from the outside, and is why it took a
second pass to fill in: the first pass only recorded PrMers's own numbers.
M100003573 was measured on 1.8.1, not 1.8 — functionally identical here,
since nothing 1.8.1 changed touches stage 1, stage 2, or the default gcd
path.

| tool | version | setup | stage 1 | stage 2 | final gcd | **total** | vs 1.8 |
|---|---|--:|--:|--:|--:|--:|--:|
| **M25964951** (~26M) | | | | | | | |
| **Mp_p-1_gpu** | 1.8 | 19s | 40s | 47s | 3s | **1m50s** | **1.00x** |
| Mp_p-1_gpu | 1.7 | 19s | 41s | 46s | 41s | 2m28s | 1.35x |
| [PrMers](https://github.com/cherubrock-seb/PrMers) | v99.95 | 19s | 1m01s | 1m35s | *(in stage)* | 2m55s | 1.59x |
| **M43112609** (~43M) | | | | | | | |
| **Mp_p-1_gpu** | 1.8 | 18s | 1m09s | 1m22s | 6s | **2m55s** | **1.00x** |
| Mp_p-1_gpu | 1.7 | 17s | 1m10s | 1m25s | 1m19s | 4m11s | 1.43x |
| PrMers | v99.95 | 32s | 1m42s | 2m33s | *(in stage)* | 4m47s | 1.64x |
| **M57885161** (~58M) | | | | | | | |
| **Mp_p-1_gpu** | 1.8 | 20s | 1m34s | 2m14s | 8s | **4m18s** | **1.00x** |
| Mp_p-1_gpu | 1.7 | 20s | 1m34s | 2m11s | 2m09s | 6m14s | 1.45x |
| PrMers | v99.95 | 49s | 3m12s | 4m46s | *(in stage)* | 8m47s | 2.04x |
| **M82589933** (~83M) | | | | | | | |
| **Mp_p-1_gpu** | 1.8 | 22s | 1m35s | 2m09s | 12s | **4m19s** | **1.00x** |
| Mp_p-1_gpu | 1.7 | 26s | 1m36s | 2m11s | 3m03s | 7m16s | 1.68x |
| PrMers | v99.95 | 1m06s | 3m22s | 4m57s | *(in stage)* | 9m25s | 2.18x |
| [gpuowl](https://github.com/preda/gpuowl) | v7.5 | — | — | — | — | *no P-1 support* | n/a |
| **M100003573** (~100M) | | | | | | | |
| **Mp_p-1_gpu** | 1.8.1 | 16s | 2m05s | 2m49s | 16s | **5m28s** | **1.00x** |
| Mp_p-1_gpu | 1.7 | 16s | 2m11s | 2m57s | 3m57s | 9m22s | 1.71x |
| PrMers | v99.95 | 1m20s | 3m53s | 5m58s | *(in stage)* | 11m12s | 2.05x |

**The gap is the gcd, and it grows with the exponent.** 1.8/1.8.1's stage
1/stage 2 match 1.7's to within 5% at every size — both
run the same GPU kernels, picking the same transform shape. The only thing
that changed is `gcd CPU`: this project's own half-GCD (1.7) vs. GMP's
`mpz_gcd` (1.8+), which finishes in single-digit-to-teens seconds regardless
of exponent while 1.7's own gcd cost scales with it — 41s at ~26M,
3m57s at 100M. That trend is clean and monotonic across all five points,
1.35x-1.71x against 1.7. Stage-2 accumulator res64 matched at every
Mp_p-1_gpu-vs-Mp_p-1_gpu comparison run, confirming the gcd swap changed
nothing about correctness; PrMers's own res64 isn't directly comparable
(different stage-2 construction — see below) but its found/not-found
verdict matched at every exponent all three tools were run at.

**PrMers's gap trends the same way, on its side, once its setup is counted
consistently.** Its own gcd is folded into the stage figures above (marked
*in stage*) rather than broken out. Across the five exponents it ranges
1.59x-2.18x and climbs with size almost monotonically, dipping only at the
very largest exponent (2.18x at 82.6M vs 2.05x at 100M) — close enough to
be within run-to-run noise rather than a real reversal. This is a
materially cleaner trend than an earlier pass of this table showed, because
that pass only had PrMers's `setup` isolated at one exponent (M82589933)
and folded it into `stage 1` everywhere else, silently *undercounting*
PrMers's total at four of the five points. Backfilling `setup` for those
four (by timing the process wall-to-wall and subtracting PrMers's own two
reported elapsed figures) raised every one of those totals and brought the
trend in line with 1.7's. gpuowl has no P-1 task type in this build
(checked against its own `Worktodo.cpp` parser), so it appears only at
M82589933, as a non-comparison rather than a fourth contender.

Full methodology, PrMers's V-trace stage 2, and older-version numbers are in
[MANUAL.md](MANUAL.md) and [CHANGELOG.md](CHANGELOG.md).

## Quick start

Build from source — Visual Studio 2019/2022 with "Desktop development with
C++" (or take the prebuilt binary from Download above). `build.bat` also
needs GMP installed once via vcpkg, which ships with Visual Studio 2022 17.6
and later; it prints the exact command if GMP is missing. See
[MANUAL.md](MANUAL.md) for that one-time step. Then:

```
build.bat
```

```
Mp_p-1_gpu.exe --selftest
Mp_p-1_gpu.exe
```

Add an exponent to `worktodo.txt` (one per line — it ships empty) and edit
`config.txt` to say how to work it; every setting is documented inline, and
`worktodo_instructions.txt` covers the queue's own line formats.

[MANUAL.md](MANUAL.md) is the manual: `config.txt` keys, the
worktodo queue, the command line, reading the output, results format,
resuming and raising bounds, and self-tests. Read it before running a real
job.

## Requirements

| | |
|---|---|
| GPU | any GPU whose driver supports OpenCL 2.0 or later — NVIDIA, AMD or Intel. Developed on an RTX 3070. |
| Runtime | `OpenCL.dll`, which **ships with your GPU driver**. Nothing to install. |
| OS | the prebuilt binaries are 64-bit Windows. The MSVC port took real work — see [ATTRIBUTION.md](ATTRIBUTION.md) — so a Linux build is not a given; no Makefile or CI exists yet. |

The `.exe` is statically linked and resolves OpenCL from the driver at run
time, so it plus `config.txt` are all you need to copy to another machine —
including one with a different GPU vendor.

## Scope and limitations

- **Factoring only**, not PRP or Lucas–Lehmer — for that, see
  [PRPLL / gpuowl](https://github.com/preda/gpuowl), which this is built on.
- **P+1 is a secondary mode**, lower yield per unit of GPU time than P-1. It
  exists because no GIMPS *GPU* tool offers P+1 at all; run it in earnest only
  once P-1 has been tried. It has its own B1 and B2 model now, but still
  shares P-1's stage-2 pairing shape (a GPU-memory budget decision, not a cost
  gap), and (unlike P-1) does not yet reuse a completed stage-2 walk when you
  raise B2.
- **Windows / MSVC only.** No Makefile, no Linux build, no CI.
- **No PrimeNet automation by this program itself** — no networking of any
  kind. As of 1.8 it understands the worktodo/results shape
  [AutoPrimeNet](https://github.com/tdulcet/AutoPrimeNet) reads and writes
  (assignment IDs, known factors), so running that alongside this program
  covers the fetch/submit half; without it, results are written for you to
  upload manually. See [MANUAL.md](MANUAL.md) for the details.

The full list is in [MANUAL.md](MANUAL.md#scope-and-limitations).

## Name

"M_p, P-1, GPU". It implements P-1 and P+1 — it is **not** an ECM
implementation.
