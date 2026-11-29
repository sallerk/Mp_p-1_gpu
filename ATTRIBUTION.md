# Attribution

Mp_p-1_gpu is licensed under the **GNU General Public License, version 3**
(see [LICENSE](LICENSE)), because it is a derivative work of a GPLv3 project.

This applies to every release. The file paths below are relative to `src/` —
e.g. `Gpu.{h,cpp}` means `src/Gpu.{h,cpp}` — except `build.bat` and `tools/`,
which are at the top level. Earlier versions live at their tags rather than in
this working tree. v1.0 and v1.7 onward have the same layout as here; v1.1 to
v1.6 keep each version's files under its own subfolder
(`git show v1.6:1.6/src/Gpu.cpp`). The provenance split (what is upstream vs.
original) does not change between versions, only the code within each file
does.

## Upstream

**gpuowl / PRPLL** — Mihai Preda and George Woltman
<https://github.com/preda/gpuowl>

The GPU engine — the FFT/NTT transforms and everything around them — comes
from there:

| Area | Files |
|---|---|
| OpenCL FFT/NTT kernels | all of `cl/*.cl` except `subWords` (below), and `bundle.cpp` (generated from them) |
| Transform pipeline, carries, trig | `Gpu.{h,cpp}`, `Trig.{h,cpp}`, `TrigBufCache.{h,cpp}`, `fftbpw.h` |
| FFT selection and tuning | `FFTConfig.{h,cpp}`, `tune.{h,cpp}`, `TuneEntry.{h,cpp}` |
| OpenCL plumbing | `clwrap.{h,cpp}`, `Queue.{h,cpp}`, `Kernel.{h,cpp}`, `KernelCompiler.{h,cpp}`, `Buffer.h`, `Context.h`, `Event.{h,cpp}`, `AllocTrac.{h,cpp}`, `gpuid.{h,cpp}`, `tinycl.h` |
| Support | `Args.{h,cpp}`, `File.{h,cpp}`, `fs.{h,cpp}`, `log.{h,cpp}`, `timeutil.{h,cpp}`, `common.{h,cpp}`, `state.{h,cpp}`, `Primes.{h,cpp}`, `Profile.{h,cpp}`, `TimeInfo.{h,cpp}`, `Sha3Hash.h`, `MD5.h`, `Hash.h`, `CycleFile.{h,cpp}`, `Saver.{h,cpp}`, `Signal.{h,cpp}`, `Proof.{h,cpp}`, `Background.h`, `Task.h`, `shared.h`, `typeName.h`, `GpuCommon.h`, and `PRPState.{h,cpp}` (in the tree but not built) |
| Probability model | the Dickman-rho table and `pm1Prob` in `Bounds.cpp`, ported from upstream `pm1/pm1.cpp` |

Most of those files carry a copyright notice naming Mihai Preda (some with
George Woltman, some with years); a few carry none. **GPLv3 §5 requires those
notices to be preserved.** They must not be removed or rewritten — including
during any future renaming of this project. Removing them would breach the
licence and make the result undistributable.

Renaming the *project* is unaffected: the name, executable, banner and
configuration files are ours to change. Branding and authorship are separate
things.

## Third-party libraries

**GMP** (the GNU Multiple Precision Arithmetic Library) — the Free Software
Foundation and GMP's contributors, <https://gmplib.org/>. Since 1.8, the
production gcd(x-1, 2^p-1) call in `Gcd.cpp`'s `gcdGmp` delegates to GMP's
`mpz_gcd` (statically linked; no DLL is shipped). GMP is offered under the
GNU LGPL v3 or later, or alternatively the GNU GPL v2 or later, at the
licensee's choice; since Mp_p-1_gpu is GPLv3 in full already (see above),
that choice has no practical effect here. `BigInt.{h,cpp}`/`Gcd.{h,cpp}`'s
own hand-rolled multiprecision arithmetic and half-GCD (below) are unaffected
and remain original to this project — GMP replaces only what `gcd()` calls,
not those implementations, which stay in the tree fully self-tested.

**SHA-3** — `sha3.{h,cpp}`, Copyright (c) 2017 D. Richard Hipp, under the
Simplified BSD License (2-clause). They came with the gpuowl sources. The
notice they carry, reproduced as that licence requires for binary releases:

> This program is free software; you can redistribute it and/or modify it
> under the terms of the Simplified BSD License (also known as the "2-Clause
> License" or "FreeBSD License".)
>
> This program is distributed in the hope that it will be useful, but without
> any warranty; without even the implied warranty of merchantability or
> fitness for a particular purpose.

**MD5** — `md5.cpp`, written by Colin Plumb in 1993 and placed in the public
domain; it also came with the gpuowl sources.

## Original to this project

Written for this program, and GPLv3 along with the rest:

| Area | Files |
|---|---|
| Multiprecision integers | `BigInt.{h,cpp}` — Karatsuba, Knuth-D division, Miller-Rabin |
| Subquadratic GCD | `Gcd.{h,cpp}` — recursive half-GCD with parallel cofactor apply |
| P-1 / P+1 driver | `PM1.{h,cpp}` — stage 1, P+1 Lucas ladder, stage-2 driver |
| Stage-2 pairing | `Stage2Plan.{h,cpp}` — Montgomery pairing with a matching window |
| Checkpointing | `Save.{h,cpp}`, `Stage2Save.{h,cpp}`, `Pp1Stage2Save.{h,cpp}` |
| Bounds | the cost model and `chooseBounds` in `Bounds.{h,cpp}`; `pp1Prob` and `choosePP1Bounds` (P+1's own B1/B2 model — no upstream P+1 probability tool exists to port from, unlike `pm1Prob`) |
| Config and tests | `Config.{h,cpp}`, `Selftest.cpp`, `testBigInt.cpp` |
| Results and locks | `Results.{h,cpp}` — `results.txt` lines; `FileLock.{h,cpp}` — the lock files shared with AutoPrimeNet |
| CPU threads and memory | `Parallel.{h,cpp}` — the shared thread budget for `Gcd`/`BigInt`; `Pool.{h,cpp}` — the pooled allocator behind `BigInt` |
| Exponent queue | `Worktodo.{h,cpp}` (1.4) — `worktodo.txt` parsing and atomic per-entry removal |
| Build | `build.bat`, `tools/` |
| Stage-2 kernels | `subWords` in `cl/etc.cl` |
| P+1 stage 2 | `lucasVResidue`, `pp1Stage2`, `renormalize` in `Gpu.{h,cpp}` (no new kernel — built entirely from the existing `subWords`/`modMul`/`squareLL`) |

`main.cpp` is original. `clshim.cpp` is this project's, apart from the
`tinycl.h` declarations it takes from upstream: it resolves OpenCL entry
points from the driver at run time so no SDK is needed.

## Modifications to upstream files

The upstream sources were ported to MSVC. Changes include: replacing
`__int128`/`__float128` with two-limb emulation, removing GCC-only constructs,
splitting the kernel bundle into <64 KB chunks for MSVC's string-literal limit,
fixing a deadlock in `Queue::finish()`, fixing a missing `else` in
`FFTConfig.cpp`, adding a lower bound to FFT candidate selection, verifying the
tuner's baseline shape before trusting measurements against it, and adding the
`subWords` kernel plus stage-2 entry points to `Gpu`.
