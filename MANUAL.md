# Mp_p-1_gpu — manual

GPU **P-1** and **P+1** factoring of Mersenne numbers `M_p = 2^p - 1`, both with
two stages. Windows / MSVC. Nothing to install to run it: no CUDA or OpenCL
SDK, and GMP (used for the CPU gcd step since 1.8) is linked statically, so
there's no DLL for it either.

> **Licence: GPLv3.** Derived from [gpuowl / PRPLL](https://github.com/preda/gpuowl)
> by Mihai Preda and George Woltman — see [ATTRIBUTION.md](ATTRIBUTION.md).

> This is the manual for the current source in this repository. What changed
> between releases is in [CHANGELOG.md](CHANGELOG.md); every earlier version is
> on the [Releases page](https://github.com/sallerk/Mp_p-1_gpu/releases), each
> at its own tag.

> **1.7 builds stage 2's `T_j` table incrementally.** The table is the
> `x^(j^2)` values every accumulator multiply is taken against. It used to be
> built with one exponentiation per entry, about `2*log2(j)` multiplies each;
> it is now a second-difference chain costing one multiply per unit of `j`
> regardless of how many entries are kept. Nothing about the result changes —
> the accumulator comes out bit for bit identical — it is purely the setup
> that got cheaper. The win scales with how large the table is, so it is
> biggest exactly where the table is biggest: 27% off stage 2 at a 7-digit
> exponent with 2160 buffers, a few percent at a GIMPS-wavefront exponent
> where GPU memory only allows a few hundred.
>
> That reaches the end of a run: the final gcd needs the stage-2 accumulator,
> so stage 1, stage 2 and the final gcd run in series, and a second saved in
> stage 2 is a second saved overall. The stage-1 gcd runs alongside stage 2 —
> that is what the overlap covers, not stage 2 itself. In 1.7 stage 2 became
> short enough that the stage-1 gcd outlasted it and competed with the final
> gcd for the same worker threads. Since 1.8 the gcd is GMP's, single-threaded
> and about 12 s at M82589933, so it ends well inside stage 2 again. See
> CHANGELOG.md.
>
> Carried over from 1.6, which fixed a real correctness bug in
> checkpoint/resume: if you have ever resumed a stage-1 run under 1.5 or
> earlier, its result should be treated as unverified.

---

## Download

Take the zip from the
[latest release](https://github.com/sallerk/Mp_p-1_gpu/releases/latest), unzip
it anywhere, and run it. There is nothing to install:

- **no Visual Studio and no compiler** — the C runtime is linked statically
- **no OpenCL SDK** — OpenCL is loaded from your GPU driver at run time
- **no GMP install** — GMP (used for the gcd step, since 1.8) is linked
  statically into the exe, not a separate DLL or runtime dependency
- no CUDA, no Python

The only requirement is a GPU driver with OpenCL support, which the AMD, NVIDIA
and Intel desktop drivers all install by default. 64-bit Windows; the binary
targets the baseline instruction set, so any x64 CPU will run it.

The executable is not code-signed, so the first launch will probably raise
SmartScreen — *"Windows protected your PC"* → **More info** → **Run anyway**.
If you would rather not run a stranger's binary, build it yourself; it takes
about a minute.

## Build from source (optional)

1. Install Visual Studio 2019 or 2022 with the **Desktop development with C++**
   workload. Visual Studio 2022 17.6 and later include a copy of
   [vcpkg](https://github.com/microsoft/vcpkg) — nothing extra to install for
   step 2.
2. Install GMP, once:
   ```
   "%VCPKG_ROOT%\vcpkg.exe" install gmp:x64-windows-static
   ```
   (`VCPKG_ROOT` is set automatically by Visual Studio's build environment,
   which `build.bat` also uses — run this from a "Developer Command Prompt for
   VS", or just try `build.bat` first: it prints this exact command, with the
   real path filled in, if GMP isn't found. With Visual Studio 2019 or an
   older 2022, which have no bundled vcpkg, clone
   [vcpkg](https://github.com/microsoft/vcpkg) yourself, run
   `bootstrap-vcpkg.bat`, then the `install` line above, and either set
   `VCPKG_ROOT` to that folder or place it at `Mp_p-1_gpu\vcpkg`.)
3. Run `build.bat`. It produces `Mp_p-1_gpu.exe`.

Python is optional — it regenerates `src/bundle.cpp` from the OpenCL sources,
and the generated file is committed so the build works without it.

## Quick start

Add an exponent to `worktodo.txt` (one per line — it ships empty; see
`worktodo_instructions.txt` for the queue format):

```
81679223
```

Edit `config.txt` for everything about *how* to work it:

```
factored_to = 76         # bits already trial-factored, from mersenne.org
b1 = auto
b2 = auto
```

Then, once for this exponent:

```
Mp_p-1_gpu.exe --tune noconfig
```

(Optional — a run without it picks and verifies its own transform. See
[Tuning](#tuning) for why it is per exponent and not per GPU.)

and to run the job:

```
Mp_p-1_gpu.exe
```

## config.txt

Every setting is documented inline in the file. The ones you will actually
touch:

| key | meaning |
|---|---|
| `worktodo_file` | the exponent queue, one per line — `worktodo.txt` by default |
| `results_file` | where result lines are appended — `results.txt` by default |
| `factored_to` | trial-factoring depth already done, in bits. `auto` (default) is a flat 75; it cannot be 0, which the bounds model would read as "never trial factored" |
| `b1`, `b2` | `auto`, or explicit bounds |
| `stages` | `auto`, `both`, or `1` for stage 1 only. `1` stops stage 2 for P-1 and P+1 alike; `both` forces only P-1's stage 2, and P+1's stays its own model's call. A `Pminus1=` or `Pplus1=` line's own B1/B2 decide for it instead |
| `method` | `pm1`, `pp1`, or `both` (P+1 first, then P-1). The shipped config.txt sets `both`; the compiled-in value, used only when the key is absent, is `pm1`. An assignment line runs the method its keyword names instead |
| `pp1_runs` | comma-separated P+1 run numbers, default `1,2,3`. Only 1, 2 and 3 exist: start `2/7`, `6/5`, and a random pair. A `Pplus1=` line's `nth_run` is capped the same way |
| `bias` | what a factor is worth to you, in units of one PRP test. The same coefficient as PrimeNet's `tests_saved`; **a `Pfactor=` line's own `tests_saved` overrides this** for that entry (0 means "P-1 already done" and is treated as absent). 2.0 matches a first-time test and 1.0 a double-check. The shipped config.txt sets 2.0; the compiled-in value, used only when the key is absent, is 1.0 |
| `bounds_tolerance` | how much extra work to accept for a better chance |
| `gcd_threads` | CPU threads for the gcd phase — no longer consulted by the default gcd (GMP's `mpz_gcd`, single-threaded, since 1.8); still respected by this program's own `gcdHalf` implementation, kept as the reversion path |
| `user`, `computer` | written into `results.txt` as `"user"`/`"computer"`, the same fields Prime95 writes, so a manual upload is credited correctly. `username`/`computer_name` are accepted as aliases. Omitted from the line when unset |
| `wait_for_work` | `yes` waits and rechecks an empty queue, so AutoPrimeNet can refill it; `no` exits instead. The shipped config.txt sets `yes`; the compiled-in value, used only when the key is absent, is `no` |
| `wait_poll_seconds` | how often to recheck, when `wait_for_work = yes` — default 5 |
| `keep_save_files` | `0` (default) deletes a finished job's save files once its line has left `worktodo.txt`, unless the same exponent is still queued; `1` keeps them, for raising `b1`/`b2` on that exponent later. See [Save files of finished jobs](#save-files-of-finished-jobs) |

## worktodo.txt — the exponent queue

As of 1.4, exponents no longer live in `config.txt` — they live in
`worktodo.txt` (or whatever `worktodo_file` points at), one per line,
processed top to bottom. A line starting with `#` is a comment and blank lines
are ignored. Unlike in `config.txt`, a `#` after an entry does not start a
comment: the line is refused as malformed.

**The shipped `worktodo.txt` is empty**, so a fetcher can write straight into
it and so nothing has to be deleted before the first run. The reference that
used to be its header comment is now `worktodo_instructions.txt`, which the
program never reads.

A bare exponent is this program's own shorthand: such an
entry runs entirely under `config.txt`'s settings — `method`, `b1`/`b2`,
`bias`, `factored_to`, `stages` and the rest — with only the exponent coming
from the queue. An assignment line supplies some of those itself, and what it
supplies wins, without exception; see the sections below. Two values count as
not supplied, so `config.txt` fills them in: `tests_saved = 0`, and a
`sieve_depth` or `Pplus1=` `how_far_factored` outside 1–127 or not a number.

**The assignment keyword picks the method.** A `Pfactor=` or `Pminus1=` line
runs P-1 and only P-1; a `Pplus1=` line runs P+1 and only P+1 — whatever
`method` says in `config.txt`. The line names the work, so the line wins.
Only a bare exponent uses `method`.

Before 1.9.3 the keyword was parsed and then ignored, so `method = both` ran
a P+1 attempt against a `Pminus1=` assignment — work the assignment never
asked for, and a `"worktype":"P+1"` line written to `results.txt` for a P-1
assignment. Until 1.9.11 a `Pfactor=` line still followed `method`, so the
shipped `method = both` ran three P+1 runs ahead of the P-1 that PrimeNet
had assigned.

`Pplus1=k,b,n,c,B1,B2,nth_run[,how_far_factored][,"known_factors"]` follows
Prime95's shape, with `nth_run` required. `nth_run` selects the **starting
point**, exactly as it does in Prime95:

| `nth_run` | start | catches |
|---|---|---|
| 1 | `2/7` | every factor `q` whose `q+1` is divisible by 6 |
| 2 | `6/5` | every factor `q` whose `q+1` is divisible by 4 |
| 3 | random, numerator 72–199 over a small prime | no special structure |

Those are Peter Montgomery's choices, which is why 1 is worth running before
2, and both before any random start. The starting point is a *rational*:
P+1's Lucas sequence begins at `V_1 = num/den mod M_p`. Before 1.9.4 this
program used plain integer seeds (`3, 5, 7`), which have none of that
structure — `2/7` is not a better label for the same work, it is better work.

Prime95 accepts `nth_run` above 3, each drawing another random pair; this
program refuses them. Its random start is *derived* from `(exponent, run)` so
that a resumed run recomputes it, which also means run 4 would be no more
independent of run 3 than a second roll of a fixed die. Prime95 instead draws
the pair with `rand()`, and has to store it in its save file to survive a
restart.

A line can also be a `Pfactor=`, `Pminus1=` or `Pplus1=` assignment — the shape
[AutoPrimeNet](https://github.com/tdulcet/AutoPrimeNet) (the maintained
successor to gpuowl's `primenet.py`) and Prime95 itself write. This program
never talks to PrimeNet itself — no networking of any kind was added — but
AutoPrimeNet runs as a separate program in the same directory, fetching
assignments as these lines and uploading new `results.txt` lines, so the two
tools share a queue without this program needing to know PrimeNet exists.
Such a line carries its own `k,b,n,c` (validated as a Mersenne number — `k=1,
b=2, c=-1` — anything else is a hard error, since this program factors
nothing else) and, for `Pminus1=` and `Pplus1=`, its own `B1`/`B2`:

```
Pminus1=1,2,86243,-1,50000,3000000
```

That B1/B2 is used as-is whenever present. A `Pfactor=` line or a bare
exponent has none to honour, and falls back to `config.txt`'s own `b1`/`b2`
(auto by default) exactly as before. Either way, the entry's exponent,
trial-factoring depth (`Pfactor=`'s and `Pplus1=`'s `how_far_factored`, or
`Pminus1=`'s `sieve_depth`, when present and within 1–127 — it wins over
`factored_to` in config.txt, explicit or not, because it is per-exponent where
the config value is one number for the whole queue), assignment ID, and known
factors are always taken from the line. A `sieve_depth` or `Pplus1=`
`how_far_factored` outside 1–127, or not a number, counts as absent;
`Pfactor=` refuses one.
An assignment ID and known factors, when present, are echoed back into
`results.txt` (see **Results**, below) so AutoPrimeNet's own upload step
sees what it expects.

The full field layout of each shape, optional parts in brackets:

```
[aid,]1,2,<exponent>,-1,<how_far_factored>,<tests_saved>[,"<known_factors>"]
[aid,]1,2,<exponent>,-1,<B1>,<B2>[,<sieve_depth>[,<B2_start>]][,"<known_factors>"]
[aid,]1,2,<exponent>,-1,<B1>,<B2>,<nth_run>[,<how_far_factored>][,"<known_factors>"]
```

for `Pfactor=`, `Pminus1=` and `Pplus1=` respectively. **The assignment ID
comes first, before `k`** — 32 hex characters followed by a comma, which is
how it is told apart from `k`:

```
Pminus1=88D8BAFFFF12E5DDD3FB093FEFE04025,1,2,4444091,-1,1000000,30000000
```

It is optional on every shape, and echoed back into `results.txt` as `"aid"`
(see **Results**, below) so AutoPrimeNet's upload step can match the result to
the assignment that produced it. A line that has none can be given one while
its job runs: AutoPrimeNet registers a `Pfactor=` or `Pminus1=` line without
an ID with PrimeNet and writes the ID it got into the line. Each result is
written with the ID its line has at that moment, so it carries that one too,
and the log says so. Before 1.9.11 the result went without, and AutoPrimeNet
reported it with no ID.

Two other spellings occupy that slot and mean **no assignment ID**: `N/A` in any
case, and a bare `0`. Both come from AutoPrimeNet rather than Prime95 — it
writes `N/A` whenever registering the assignment with PrimeNet failed, which is
the normal case for a `Pplus1=` line, since PrimeNet has no work type for P+1 to
register at all. Its own worktodo regexes spell the field

```
(?:([0-9A-F]{32}|[Nn]/[Aa]|0),)?
```

Neither placeholder is an ID, so neither reaches `results.txt`: an
`"aid":"N/A"` would be a claim about an assignment that does not exist.

One limit worth knowing when hand-writing `Pplus1=` lines, which is
AutoPrimeNet's rule and not this program's: it flags any P-1/P+1/ECM worktodo
line with **B1 below 50000** as a bad line — but does not remove it. The line
stays in `worktodo.txt` exactly as written, so this program still works it and
AutoPrimeNet still submits the result, with no assignment ID. What the flag
does cost: the line is never registered with PrimeNet, and it does not count
towards AutoPrimeNet's `--num-cache`. This program itself has no such floor.

### Sharing the files with AutoPrimeNet: lock files

Since 1.9.10 this program follows the lock-file convention GIMPS programs
share (mfaktc, mfakto, CUDALucas, AutoPrimeNet): before it reads or changes
`worktodo.txt`, or appends to `results.txt`, it creates `worktodo.txt.lck` or
`results.txt.lck`, and while another program's lock file exists it waits.
AutoPrimeNet takes the same locks whenever it edits the queue or reads the
results. Tested with AutoPrimeNet 2.0.1 and 2.0.2. Before 1.9.10 the two could
collide: removing a finished job's line rewrote `worktodo.txt`, and an
assignment AutoPrimeNet appended at that moment was lost.

A finished result is written holding both locks, `worktodo.txt.lck` first. It
then carries the assignment ID its line has at that moment, and a job's last
result and the removal of its line are one step to AutoPrimeNet.

What you may see:

- `waiting for worktodo.txt.lck -- another program (AutoPrimeNet?) is using
  worktodo.txt`, after two seconds of waiting. Locks are normally held for
  milliseconds; AutoPrimeNet can hold one for longer while it talks to
  PrimeNet.
- After a minute, a hint that the lock may be stale. The convention has no
  stale-lock detection, so a lock left by a program that died holding it stops
  everyone until it is deleted. Delete it only if no other program is running
  in the folder.

This program's own lock cannot go stale: it is held open with delete-on-close,
so Windows removes it however the program ends — Ctrl-C, closing the window, a
crash — and nobody can delete it while it is held.

Ctrl-C while waiting for a lock:

- **reading the queue** — the program stops; nothing has changed.
- **appending a finished result** — the result is written anyway, without
  looking again for an assignment ID its line may have been given. A finished
  result is never dropped.
- **removing a finished job's line** — the line stays, and the program quotes
  it. Leave it there: since 1.9.11 the next start removes it without redoing
  or reporting anything (see [Restarts do not report a run
  twice](#restarts-do-not-report-a-run-twice)). The exception is an
  assignment's P-1 no-factor result. The next start repeats its gcds from the
  checkpoints and writes it once more, as the line is removed:
  AutoPrimeNet tells PrimeNet the assignment is finished only for a result
  whose line is already gone. Removing the line by hand skips that, and
  PrimeNet is never told the assignment is finished.

**Adding work by hand while both programs run:** do not edit `worktodo.txt`
directly — an edit can collide with either program's changes. Put the lines in
`worktodo.add` instead. AutoPrimeNet appends that file to `worktodo.txt`, under
the lock, when it starts and then every `--timeout` interval (an hour by
default). Or stop both programs first. This program does not read
`worktodo.add` itself.

AutoPrimeNet cannot yet read this program's progress, so each hourly check-in
reports "Finish cannot be estimated, using 7 days" and sends PrimeNet a
completion date a week out. That is harmless: the job finishes long before any
deadline.

### B2 = 0: stage 1 alone

Set `B2` to 0, or to anything at or below `B1`, and stage 1 runs alone:

```
Pminus1=1,2,4444091,-1,1000000,0          B2 = 0
Pminus1=1,2,4444091,-1,1000000,1000000    B2 = B1
Pminus1=1,2,4444091,-1,1000000,500000     B2 below B1
```

The `B2` field itself is **not** optional, exactly as in Prime95: its reader
does `if ((q = strchr (q+1, ',')) == NULL) goto illegal_line;` before reading
B2, so a line that stops after B1 is not a Prime95 line, and is refused here
too. Write `,0`.

Clamping is Prime95's own idiom: it raises `C` to `B` and then gates every
stage-2 field on `C > B`, so `B2 <= B1` has always meant "no stage 2" there.

**Such a line overrides `config.txt` completely** — its B1 wins over `b1`, and
stage 1 runs alone whatever `stages` says, including `stages = both`. The
result carries no `b2` and no `d`, which is exactly how Prime95 spells a
stage-1-only result. Stage 2's B1 floor of 105 does not apply, since no stage 2
follows: `Pminus1=1,2,4444091,-1,10,0` is a small job rather than an
impossible one.

The same holds the other way: a line whose `B2` is above its `B1` runs stage 2
even with `stages = 1` (or `stage2 = no`) in `config.txt`. Until 1.9.11 that
setting dropped the line's stage 2, and the result reported `b1` alone.

`Pplus1=` needs the `B2` field too, and `nth_run` follows it — write `B2 = 0`
there for stage 1 alone.

Two fields on that line are checked rather than taken on trust, because both
end up in `results.txt` as claims about M_p:

- **A known factor must actually divide M_p.** Every entry in the
  `"known_factors"` list is verified with `2^p == 1 (mod f)` before the line
  is accepted. A typo'd or mismatched factor is a hard error naming the
  factor, not a line quietly echoed on to PrimeNet as fact.
- **An assigned `B1` must be at least 105 when `B2` is above it.** Such a
  line asks for a stage 2, and the smallest pairing shape (`D=210, w=1`)
  cannot walk primes at or below `w*D/2`. Below that the job is impossible
  rather than merely small, so the line is refused as it is read instead of
  throwing once stage 1 has already run to completion. The same floor applies
  to an explicit `b1` in `config.txt` whenever a stage 2 is going to run. A
  `stage2_d`/`stage2_w` pinned in `config.txt` raises the floor to its own
  `w*D/2` (`stage2_w` left on auto counts as 1): `config.txt`'s own `b1` below
  it is refused at startup, while a line whose B1 is below it sets the pinned
  shape aside for that entry, which uses the automatic shape and says so. Until
  1.9.11 such a line ran stage 1 and then failed in stage 2, on every restart.

A known factor that the run finds again is divided out of what the gcd found,
and the log says so. It does not end the job, it does not appear in
`factors`, and it does not stop stage 2 from looking for something new: the
run carries on, and reports `NF` if nothing else turns up. The division is by
value, so it works however the gcd hands the factor back — on its own, inside
a larger divisor this program could not split, or multiplied with other known
factors — and however the line spells it, leading zeros included. Until
1.9.12 a known factor was dropped only when it came out on its own, spelled
exactly as on the line; anywhere else it counted as a new find, ended the
job, and went out in a `C` line that mersenne.org refuses.

One thing an assignment can carry that this program cannot use yet:
`Pminus1=`'s optional `B2_start`, meaning stage 2 was already partly walked
elsewhere. There is no local checkpoint to seed that partial progress from
(the `extend` reuse below needs one it can verify matches), so such a job
prints a warning and walks the full `(B1,B2]` range instead — always
correct, just not the minimal amount of work.

A finished job's line is removed once its result is written to
`results.txt`, and the next line starts — in the same run, no relaunch
needed. What "finished" means, and what happens otherwise:

- **found a factor, or ran to completion with none** — line removed, next
  entry starts.
- **interrupted** (Ctrl-C, or the process killed) — line left in place.
  Relaunching resumes that exponent from its checkpoint exactly as before,
  then continues down the queue from there.
- **failed** (an error — not "no factor found"; e.g. an exponent too small
  for any FFT shape) — the whole queue stops there and the line is left in
  place, so you can fix or remove it before continuing. A bad entry does not
  get silently skipped or silently retried forever.

`--bounds` and `--tune` read the queue's first entry (without consuming it)
to know which exponent to scope themselves to, the same role `config.txt`'s
`exponent` key used to play. `--tune` uses nothing else from it. `--bounds`
applies the rest of the entry exactly as the run does — its bounds,
trial-factoring depth, `tests_saved`, method and `nth_run` — and plans the job
with the run's own code, so it shows what the job will run: a P-1 survey only
when the entry runs P-1 (a `Pplus1=` line gets its P+1 section alone, for its
one run), B1 surveyed alone under `stages = 1`, and the forced stage 2 of
`stages = both`. Until 1.9.11 it left out the method and `nth_run`, printed a
P-1 survey for every entry, and ignored `stages`. With `b1`/`b2` pinned,
`--bounds` says so and skips the tolerance sweep, which cannot mean anything
when there is only one candidate.

## Command line

| | |
|---|---|
| *(no arguments)* | work through `worktodo.txt` with `config.txt`'s settings |
| `--config <file>` | use a different settings file in place of `config.txt` |
| `--bounds` | show the B1/B2 trade-off for your exponent |
| `--tune[=opts]` | measure FFT shapes and kernel options for your GPU, targeting the worktodo exponent (see [Tuning](#tuning)) |
| `--bench` | time the FFTs that can hold an exponent (`-E`, default 86599237), from the smallest up to 2.1x its size (`-slack`) |
| `--list-devices` | list OpenCL GPUs |
| `--selftest[=which]` | run self-checks |
| `-d <n>` | use GPU *n* |
| `-fft <spec>` | force an FFT configuration |
| `-h` | full help |

## Tuning

`--tune` writes two files, and they are not the same kind of thing.

**`tune.txt`** — the cost of each FFT *shape* it managed to time. A run reads
it as a ranking of candidates, verifies them at your exponent, and can fall
through to untuned shapes if every tuned entry fails or is the wrong size. It
is advisory, and a stale one costs you a slower transform at worst.

**`Mp_p-1_gpu-tune-config.txt`** — the winners of the `-use` *kernel option*
search: `MODM31`, `TABMUL_CHAIN61`, `IN_WG`, and about a dozen more. These are
not advisory. They change how the kernels are compiled, and they are specific
to the transform they were measured on: one such file replayed against a
transform it was not measured for cost about 32% per squaring, worse than no
tuning at all.

So each block in it is tagged with the exponent range the tune targeted:

```
# New settings based on a -tune run.
# tuned-for exponents 82589933-82589933
   -use IN_WG=64,IN_SIZEX=8,OUT_WG=256,...
```

A run applies a block only when its range covers the exponent being worked, and
otherwise uses the stock defaults and says so. A bare `--tune` targets the first
exponent in `worktodo.txt`, so that range is normally one exponent — which is
why the recommended workflow tunes per exponent, not once per GPU. Pass
`minexp=`/`maxexp=` to tune for a range on purpose.

The file is *appended* to, so tuning several exponents accumulates blocks in it
and each is used for its own. Blocks written by a version before this existed
carry no range; they are ignored and reported, because there is no way to know
what they were measured on. Re-run `--tune` to replace them.

A queue is handled per entry: the options are re-decided for each exponent in
`worktodo.txt` as it comes up, not once when the program starts.

`--tune` itself, and `--selftest`, always measure from the stock defaults — a
tune has to be reproducible, and a selftest should test the engine rather than
one tuning. `--bench` does apply a tuning matching its exponent, since the
number it reports is meant to be the number a real run of that exponent gets.

`--tune` picks the transform before it tunes anything: it runs the same
selector a real run uses, at the exponent it is targeting, and measures the
options against whatever that returns. So the recorded range describes where
the numbers actually came from. Options for arithmetic the chosen transform
does not contain are not searched at all, which is why tuning a small exponent
takes fewer steps than a wavefront one.

It also sizes its own measurements. `quick=` (1–10) picks an iteration count,
and the right number of iterations depends entirely on the transform — 400 of
them is three seconds on a 7.5M-word FFT and twenty milliseconds on a
262144-word one.
`--tune` probes the chosen shape and uses the shortest run whose timed window
still clears 1.5 seconds, so a `quick=` you pass is treated as a ceiling on
speed: it can ask for more accuracy, never less.

And it measures how much it can trust itself. Before searching, it times the
chosen configuration several times over and takes the spread as a noise floor;
an option has to beat the current setting by more than that to be written as an
active `-use` line. Anything closer goes to the commented "slightly faster"
block instead, which is what that block is for. Expect a loaded or hot GPU to
admit fewer settings than an idle one — that is the threshold doing its job,
not the tune failing.

A tune times **every** candidate transform, not the two or three a job start
settles for — it has been asked for the measurement, so it takes the time.
Expect the FFT selection at the head of a tune to run for minutes rather than
the ~20 seconds a job start spends.

`Ctrl-C` stops a tune. Whatever was already written to `tune.txt` and
`Mp_p-1_gpu-tune-config.txt` is kept; the option search appends its results
before the shape sweep begins, so a tune stopped late still leaves something
usable.

**What to expect from it.** On the machine this was developed on, the kernel
options do not produce a win these measurements can resolve: tuned and stock
come out level at both a small exponent and a wavefront one. What `--tune`
reliably contributes is `tune.txt` — the shape ranking — and that only saves
the FFT search some work, since the search finds the same transform without it.
Treat a tune as optional, and treat an empty active block as an honest answer
rather than a failure.

### Picking the transform

With `fft = auto` (the default), a run ranks candidates from `tune.txt`, skips
any that cannot hold the exponent, moves any more than twice the smallest
usable size to the back of the list, and verifies them in order against a
correctness check.

It does not stop at the first one that passes: it times two or three candidates
and takes the fastest. Shapes that all pass the correctness check have measured
4.9x apart at one exponent. It never stops before two have actually been
compared, so neither a slow first candidate nor a run of rejected ones can
leave a job on an unexamined transform.

The wait scales with the transform, since that is what costs: about 10 seconds
at the smallest exponent the engine accepts, about 18 at 15M, 20–25 at a
wavefront one, and more when candidates fail their correctness check and have to
be skipped. Most of it is compiling each candidate's kernels; each is then given
a one-second warm-up before it is timed (see below).

Untuned candidates are ordered by **precision headroom**: smallest transform
first, and within one size, the cheapest arithmetic whose bits-per-word ceiling
still clears the exponent. That is an ordering, not a decision — FP64 is the
one family it ranks wrongly on this hardware (lowest ceiling, but 4.3x slower
than the NTTs here), and it loses on the measurement instead. Every family here
buys precision with speed, so the tightest fit is the one to try first, and one
variant of every shape is tried before any shape gets a second (the `:101` and
`:202` of a shape measure within 0.2% of each other). Entries from `tune.txt`
keep their measured order and are tried ahead of all of it.

A caveat on precision. Compiling a candidate's kernels leaves the GPU idle long
enough to drop to idle clocks, so until 1.9.9 each candidate was timed while the
GPU was still climbing back: readings ran 10–40% high by an amount that
depended on the candidate's compile time, not its speed, and the order of timing
could decide the winner. Each candidate now gets a one-second warm-up first, and
repeated readings agree to about 1% on an otherwise idle machine. Heavy CPU load
from other programs can still move a reading by 2–3%, so two shapes closer than
that may swap. The search is built to avoid the large mistake, not to split
hairs — before its candidate ordering existed it could settle on a transform 81%
slower than one it had already timed.

Verdicts *and timings* are remembered in `fft-verified.txt`, keyed by exponent,
GPU and driver, so a repeat run of the same exponent re-picks the same winner
instantly. Delete that file to search again. Each line records the measurement
scale it was taken at; costs from a different scale are not comparable, so an
entry from an older build keeps its verdict but is re-timed. (1.9.9 marks its
warmed-up timings `q5w`; the cold `q5` timings of earlier builds are re-timed
once.) `-fft <spec>` skips selection
entirely (the spec is still verified unless `verify_fft = 0`).

## Reading the output

A run reports its phases as `[2/5 stage 1 GPU]` — five phases when a stage 2
follows, three without:

```
[1/5 exponent CPU]   building the stage-1 exponent E
[2/5 stage 1 GPU]    the squaring ladder
[3/5 gcd CPU]        gcd(x-1, M_p)      P-1: runs alongside stage 2
[4/5 stage 2 GPU]    the pairing walk
[5/5 gcd CPU]        gcd(acc, M_p)
```

Progress lines rewrite in place on a terminal, and are written once a minute
when redirected to a file.

The gcd phases show no percentage. Since 1.8 each is a single call to GMP's
`mpz_gcd`, which reports no progress; at M82589933 it takes about 12 s.

## Results

`results.txt` gets one JSON object per line, the format
[mersenne.org](https://www.mersenne.org/manual_result/) accepts:

```json
{"status":"F", "exponent":81679223, "worktype":"P-1", "factors":["..."],
 "b1":2000000, "b2":60000000, "d":2310, "stage2-fft-length":5242880,
 "fft-length":5242880, "program":{"name":"Mp_p-1_gpu", "version":"1.9.12"},
 "timestamp":"2026-11-28 17:29:54", "known-factors":["..."],
 "user":"...", "computer":"...", "aid":"..."}
```

and a P+1 line, which carries `start` as well:

```json
{"status":"NF", "exponent":185640139, "worktype":"P+1", "b1":2400000,
 "b2":450000000, "start":"2/7", "fft-length":10485760,
 "program":{"name":"Mp_p-1_gpu", "version":"1.9.12"},
 "timestamp":"2026-11-28 18:28:29", "user":"...", "computer":"..."}
```

A P-1 line whose stage 2 ran also carries `d`, the pairing modulus stage 2
walked, and `stage2-fft-length` (below). This one is from a test run with no
`user` or `computer` set, so it has neither field:

```json
{"status":"NF", "exponent":1000003, "worktype":"P-1", "b1":20000,
 "b2":400000, "d":2310, "stage2-fft-length":262144, "fft-length":262144,
 "program":{"name":"Mp_p-1_gpu", "version":"1.9.12"},
 "timestamp":"2026-11-28 20:42:32", "aid":"..."}
```

`b2` and `d` appear together, on the same rule Prime95 uses: for a no-factor
result whenever B2 > B1, and for a factor only when **stage 2 is what found
it**. A factor found by stage 1 reports `b1` alone, even if a stage 2 was
configured — Prime95 does the same, and it is the honest report, since no
stage-2 gcd ran to cover (B1, B2].

As of 1.9.6 that is *literally* true here and not merely a convention. Stage 1's
gcd is CPU-only, so it runs on a background thread while stage 2 walks on the
GPU; the moment it reports a factor that is not already known, **stage 2 stops**
rather than finishing a walk whose result is about to be thrown away. Prime95
reaches the same place by a different route — its stage-1 GCD jumps straight
past the entire stage-2 body, and running stage 2 anyway is an opt-in
`Stage1GCD` INI setting. Measured on M24000577 at B1=300000, B2=9000000, with
the factor 13504596665207 landing in stage 1: **2m59s before, 3.7s after**, the
walk abandoned at 0.5%.

The abort is gated on what is left once the known factors are divided out, not
on the raw gcd. A rediscovered known factor leaves nothing, and the job
carries on into stage 2 — that is how a line reaches stage 2 at all — so
aborting on the raw result would turn those runs into no-factor results.

Such a line also carries **`stage2-fft-length`**, in Prime95's position for it:
after `d`, immediately before `fft-length`. Here the two are **always equal**,
and that is a fact about this program rather than a placeholder. One FFT is
chosen per job; all four stage entry points take the same `Gpu` built from it,
and stage 2 continues from stage 1's residue in the same buffers, so a second
transform length would mean renormalising between representations to run the
identical operation on an identically sized operand.

Prime95's two differ because its stage 2 is a different algorithm. From 30.8 it
multiplies polynomials, and its stage-2 transform is measurably *longer* than
its stage-1 one — `25*2^20` to `30*2^20` on M461051111, `189*2^18` to
`216*2^18` on M849153401. A longer transform costs time, so something forces
it: polymult sums many coefficient products into each output and needs the
round-off headroom that fewer bits per word buys. Montgomery pairing does not.

`poly1-size` and `poly2-size` stay absent. Both sit inside Prime95's
`stage2_type == PM1_STAGE2_POLYMULT` branch and size polynomials this program
never builds, so any value would be invented; `stage2-fft-length`, by
contrast, is a length stage 2 genuinely runs at. Prime95 writes none of the
three for P+1, and neither does this.

`status` is `F` (factor) or `NF` (no factor); mersenne.org accepts nothing
else. What the run found goes into `factors` once the known factors are
divided out, and a divisor this program cannot split into primes goes in as it
is: mersenne.org splits it. Before 1.9.12 such a divisor got a line of its own
with status `C`, which mersenne.org refuses; one already in `results.txt` must
be fixed by hand before it is submitted (see the 1.9.12 entry in
CHANGELOG.md). One line per P-1 job and per P+1 run, with both bounds when
stage 2 ran. `known-factors` sits between `timestamp` and `user`, and `aid`
last of all, following Prime95. Both
appear only when the job came from a `Pfactor=`, `Pminus1=` or `Pplus1=`
worktodo entry that carried them (see **worktodo.txt**, above) — present or
absent the same way `user`/`computer`
already are, and using the same JSON keys Prime95's own submission does, so
AutoPrimeNet's upload step can match the line back to its assignment.

`fft-length` is the transform size the job actually ran at. `start` appears on
P+1 lines only, as the `num/den` the Lucas sequence began from (see **P+1**,
below); P-1 has no equivalent and Prime95 emits none for it either. `user` and
`computer` come from `config.txt` and are omitted when unset.

The field order and spacing match Prime95's own `results.txt` so the two can be
read side by side. Three fields Prime95 writes are deliberately **not** emitted:
`security-code` is its SEC5 checksum over its own internal state, and a value
computed here would not be one — PrimeNet treats it as optional, and a
fabricated one would be worse than none. `build` and `port` describe a Prime95
installation.

Its `timestamp` is **UTC**, deliberately — it is the field mersenne.org
actually wants. The console and `Mp_p-1_gpu.log` timestamps are your machine's
**local** time instead, since that is what a person watching the run wants. Do
not be surprised if a line in the log and the `results.txt` entry it caused
carry timestamps several hours apart; both are correct, just in different
zones.

## Choosing bounds

`b1 = auto` weighs the chance of a factor against the work. Run `--bounds` to
see the trade-off and what `bounds_tolerance` buys:

```
tolerance   bounds                P(factor)   work (PRP=1)
0.00        B1=0.20M B2=6M           2.363%      0.022
0.05        B1=2.00M B2=60M          5.059%      0.100   <-- configured
0.20        B1=4.00M B2=240M         6.720%      0.273
```

Raise `bounds_tolerance` to spend more for a better chance; raise `bias` if a
factor is worth more to you than one PRP test.

P-1 and P+1 have their own, independent B1 models (P+1 targets `q+1`, a
different — and harder to hit — smoothness condition than P-1's `q-1`; see
the P+1 section below), so a `method = both` job with `b1 = auto` runs each
method at its own B1, shown separately at startup and in `--bounds`. P+1's
auto-chosen B1 is typically much smaller than P-1's at the same exponent.

## Resuming, and raising the bounds

Runs checkpoint automatically and resume when restarted. Ctrl-C is safe.

Completed work is reused rather than repeated, so raising a bound costs only the
difference:

- **raise B1** (`b1`, or a line's own) — a completed smaller B1 is extended to
  the new one; the saving is exactly `oldB1 / newB1` of the squarings.
- **raise B2** (`b2`, or a line's own) — a completed stage 2 leaves its
  accumulator behind, and the next run walks only `(oldB2, newB2]`. The
  pairing shape may differ between the two; nothing about the accumulator
  requires it to match.

So the sensible way to work an exponent is to start at modest bounds and raise
them if nothing turns up. That needs the earlier run's save files, which since
1.9.11 are deleted when a job finishes unless the exponent is still queued or
`keep_save_files = 1` (see below). While they are there, re-running an
exponent that is already finished at those bounds does no GPU work at all.

Both are on by default; `extend = 0` in `config.txt` turns them off.

Checkpoints are named `pm1_<exponent>_b1_<B1>.save` (stage 1) and
`pm1_<exponent>_s2_<B1>_<B2>.save` (stage 2), about 20 MB each at the current
wavefront. Deleting them costs work, never
correctness — every field that could make a residue mean something else is
recorded and checked, so a file that does not match the job is refused, not
adapted.

### Save files of finished jobs

Once a job's line has left `worktodo.txt`, its results being in
`results.txt`, the program deletes that exponent's save files from the
folder: every `pm1_<p>_*.save` and `pp1_<p>_*.save` (both stages, any B1, B2
or P+1 start) and any `.save.tmp` an interrupted write left. The log says
`deleted N save file(s) of M<p> (X MB)`.

Kept instead:

- everything, with `keep_save_files = 1` — for raising `b1` or `b2` on a
  finished exponent later;
- the files of an exponent still queued on another line, so a queued larger
  B1 can extend them (`keeping M<p>'s save files: it is queued again`);
- the files of an interrupted or failed job, whose line stays;
- a `checkpoint_file` you named yourself.

Before 1.9.11 nothing was deleted. Files that older versions left for
exponents already finished stay until deleted by hand; nothing goes looking
for them.

### Restarts do not report a run twice

A job can write several result lines: one per P+1 run, then P-1's with
`method = both`. Each is recorded in `worktodo.txt.reported` (named after
`worktodo_file`) as soon as it is in `results.txt`. A restarted job skips the
runs recorded there, at the same bounds, and says so (`P+1 run 1 ... is
already in results.txt -- not redoing it`). A recorded P+1 factor still ends
the P+1 runs, as it did when found. The record of a job goes when its line
does, and the file is deleted once empty. Before 1.9.11, a restart redid the
whole job from its checkpoints and wrote every finished run's line again, and
AutoPrimeNet sent each one to PrimeNet a second time.

One result is deliberately not recorded: an assignment's P-1 no-factor result.
AutoPrimeNet tells PrimeNet that such an assignment is finished only if its
line is already gone when it reads the result, so when the line survives a
crash, the next start repeats the gcds from the checkpoints (all of P-1, with
`checkpoint = 0`) and writes the result again as the line is removed.

An interrupted B1 extension resumes as an extension, from the smaller B1's
completed checkpoint, so keep that file until the extension finishes. If it is
gone, the partial file is refused and stage 1 starts over. Before 1.9.10 a
restart continued an interrupted extension as an ordinary stage 1, from the
wrong point, and got a wrong residue (see CHANGELOG, 1.9.10).

## P+1

`method = pp1` (or `both`, to try P+1 then fall through to P-1) runs P+1
instead of, or alongside, P-1. P+1 finds a factor q of `M_p` when `q+1` is
B1-smooth — a different target from P-1's `q-1`, so it catches factors P-1
cannot, and vice versa, for the runs tried (`pp1_runs`, default `1,2,3`).

P+1 has its own B1 and B2 model (`pp1Prob`/`choosePP1Bounds` in
`src/Bounds.cpp`) — both used to silently borrow P-1's own choice, which
optimises for the wrong smoothness target and, for B2, could tie P+1's B1 to
an inflated range it never asked for; now `b1 = auto` and `b2 = auto` pick
each method's bounds independently. Stage 2 catches `q+1` that is B1-smooth
apart from one prime in `(B1, B2]`, exactly like P-1's stage 2, and reuses
P-1's own measured stage-2 cost constants (same pairing geometry, same
underlying multiply — see the comment above `choosePP1Bounds` in
`src/Bounds.h`), but still shares P-1's `stage2_d`/`stage2_w` pairing *shape*
— a GPU-memory budget decision (one T-table sized for whichever method needs
the smaller B1), not a cost-model gap. `stages = 1` still switches stage 2
off for both methods at once, for an entry without bounds of its own, while
`stages = both` forces only P-1's stage 2: P+1's stays its model's call.
Checkpointing and interrupted-walk resume work the same way as P-1's, per
start:
`pp1_<exponent>_b1_<B1>_n<num>d<den>.save` (stage 1, e.g. `_n2d7` for start
2/7) and `pp1_<exponent>_s2_<B1>_<B2>_s<id>.save` (stage 2, where
`id = num*256 + den`, so `s519` for 2/7). They are deleted with the P-1 files
when the job finishes (see [Save files of finished
jobs](#save-files-of-finished-jobs)). Raising B2 on a
completed P+1 stage 2 does **not** yet reuse the earlier walk the way P-1's
does — see Scope below.

The pairing math is different from P-1's under the hood (P-1's exact trick
needs an explicit ring element, which P+1 never has — only a Lucas-sequence
trace), derived and verified independently rather than ported; see the
comment above `Gpu::pp1Stage2` in `src/Gpu.h` for the full derivation.

## How stage 2 pairs primes

Stage 2 catches a factor `q` whose `q-1` is B1-smooth apart from one prime in
`(B1, B2]`. Done naively that is one accumulator multiply per prime. Montgomery
pairing gets two: pick a highly composite `D`, write each prime as
`m*D ± j`, and note that with

```
A_m = x^((m*D)^2)      T_j = x^(j^2)
A_m - T_j  is divisible by both  m*D-j  and  m*D+j
```

a single multiply by `A_m - T_j` covers *both* candidates whenever both happen
to be prime. `stage2_w` widens `j` from `D/2` to `w*D/2`, which gives each
prime about `w` candidate partners instead of exactly one, turning slot
assignment into a matching problem worth solving. That costs `w` times as many
`T_j` buffers, and GPU memory is what caps it.

The pairing rate that buys, measured by `--selftest=stage2plan`:

| candidates per prime | `T_j` buffers | primes per multiply |
|---|---|--:|
| `w=1` | `phi(D)/2` | 1.15–1.21 |
| `w=3` | `3*phi(D)/2` | 1.35–1.43 |
| `w=5` | `5*phi(D)/2` | 1.47–1.54 |
| `w=7` | `7*phi(D)/2` | 1.53 |
| `w=9` | `9*phi(D)/2` | 1.56 |

Two things worth reading off it. The rate depends on `w` and barely on `D` —
it is candidates per prime that matters, not block size. And it flattens fast:
`w=1→3` buys 0.2 primes per multiply, `w=7→9` buys 0.03. The ceiling is 2.0
and it is not reachable, because plenty of primes have no prime partner to
pair with at any window.

**On PrMers's "V-trace"/"Pair95".** [PrMers](https://github.com/cherubrock-seb/PrMers)
runs a different-looking stage 2, built on the Lucas trace `V_n = H^n + H^-n`,
where `V_(kD) - V_j` covers `kD-j` and `kD+j` in one scalar. Pair95 extends it
with irregular offsets `unit`, `unit+D`, `unit+3D`, `unit+7D`, … This was
scoped for 1.7 and deliberately not ported, for reasons worth recording:

- **The pairing is the same trade, priced the same.** Pair95's `L` levels give
  each prime `L` candidate partners for `L*phi(D)/2` table entries. The `w`
  window above gives `w` candidates for `w*phi(D)/2` entries — the same
  candidates per unit of memory, on the same curve, and symmetric about the
  block rather than one-sided.
- **A real port would cost more than it saves.** V-trace for P-1 needs
  `V_1 = x + x^-1 mod M_p`, and that inverse is an extended gcd on a p-bit
  number. In 1.7, when this was weighed, the plain gcd ran for minutes at a
  wavefront exponent, and the extended one would have exceeded the whole of
  the stage 2 it was meant to speed up. Since 1.8 the plain gcd is GMP's and
  takes seconds, so this point is weaker now than when it was written.
  P+1's stage 2 here is already a Lucas-trace walk, because P+1's group
  element is *only* ever available as a trace — there the inverse is free, and
  the same construction is the natural one.

What did carry over is the part that has nothing to do with pairing: a linear
index lets the baby table be built by a recurrence instead of an
exponentiation per entry. `x^(j^2)` is quadratic in `j`, so it needs a second
difference rather than a first, but it works the same way and needs no
inverse — which is what 1.7 does, and where its stage-2 speedup comes from.

## Stage-2 memory, and the largest exponent that fits

`stage2()` allocates `J + 9` full-residue buffers: the `T_j` table
(`J = phi(D)*w/2`), six scratch (`x`, `acc`, `A`, `S`, `C`, `diff`), and three
more, transient, for the table-building chain. One residue is
`8 * fft_words` bytes. **Nothing in it is sized by B1 or B2** — a longer walk
changes the multiply count, not the allocation. Measured at a fixed exponent,
FFT and shape, B2 = 2M against B2 = 80M (40x the primes): 701 MB against
711 MB, which is sampling noise.

B1 does bound the *shape*, and only downward: `chooseStage2Shape` rejects any
`(D, w)` with `w*D/2 > B1`, since every prime in `(B1, B2]` has to exceed the
window half-width. At B1 = 200 the only shape left is the floor; by B1 = 1000
the constraint stops binding and the memory budget takes over. Below B1 = 105
even the floor violates it, so such a job is refused before stage 1 starts —
not reachable with any auto-chosen bound, but worth knowing if you pin a tiny
`b1` by hand.

That floor is `D=210 w=1`, 24 buffers: `pickStage2Shape` falls back to it when
nothing fits the budget, so it is also the point at which stage 2 stops being
able to run at all. Its cost, and the largest exponent each transform size can
hold:

| FFT words | one residue | max exponent | stage-2 floor |
|--:|--:|--:|--:|
| 262,144 | 2 MB | 13,046,875 | 203 MB |
| 524,288 | 4 MB | 26,015,625 | 276 MB |
| 1,048,576 | 8 MB | 51,953,125 | 422 MB |
| 2,097,152 | 16 MB | 99,785,156 | **701 MB** |
| 4,194,304 | 32 MB | 198,515,625 | **1258 MB** |
| 8,388,608 | 64 MB | 394,240,722 | **2400 MB** |
| 16,777,216 | 128 MB | 746,905,516 | **4940 MB** |
| 33,554,432 | 256 MB | 1,399,804,687 | 9.5 GB |
| 67,108,864 | 512 MB | 2,650,781,250 | 18.8 GB |

Bold entries are measured (RTX 3070, 1.8.1, two shapes per size so the table
cost and the fixed overhead separate cleanly); the rest follow the fit those
four give, `130 MB + (8*buffers + 100) * fft_words`, which reproduces them to
within 3%. Max exponents come from the transform tables via `--bounds`.

Read off as a card-size limit:

| GPU RAM | headless | with a desktop on it (~1.4 GB) |
|---|--:|--:|
| 2 GB | 198 M | 52 M |
| 4 GB | 394 M | 394 M |
| 6 GB | 747 M | 394 M |
| 8 GB | 747 M | 747 M |
| 10 GB | 1.40 G | 747 M |
| 11-16 GB | 1.40 G | 1.40 G |
| 24 GB and up | 2.65 G | 2.65 G |

Four things this table is not:

- **It is not a speed target.** The floor is where stage 2 still *runs*. At a
  GIMPS-wavefront exponent the budget picks 144 buffers or more, and running at
  24 costs roughly a quarter of stage-2 throughput. Pin `stage2_d` /
  `stage2_w` if you want the floor deliberately.
- **There is no graceful degradation past it.** When even 24 buffers exceed the
  budget, `pickStage2Shape` still returns `D=210 w=1` — there is no "stage 2
  declined, not enough memory" path, so the allocation simply fails.
- **Verification can bite before memory does.** At 16,777,216 words on this
  card only `1:1K:8:1K:202` passed its correctness check; the seven other shapes
  tried at that size, across all four arithmetic types, failed. Near the top of
  a size class the usable limit can be below the memory limit.
- **It assumes the smallest fitting transform.** A real run picks by measured
  cost among verified configs and can land a size class up, doubling every
  number here. For M100000223 it picked the smallest (4,194,304 words).

## Self-tests

```
Mp_p-1_gpu.exe --selftest
```

`gcd`, `exponent`, `stage2plan`, `bounds`, `worktodo` and `results` need no
GPU. `engine`,
`pm1`, `pp1`, `extend`, `stage2`, `b2extend` and `pp1stage2` exercise the GPU
against exact CPU arithmetic and against known factors of real Mersenne
numbers. `worktodo` and `results` also check the lock files against
another program's locks, Ctrl-C and exceptions; `worktodo` also checks the
record of reported runs and which save files a finished job deletes; and
`extend` checks that an interrupted extension resumes to the same residue as
one that never stopped.

`--selftest=results` is worth singling out. It checks the exact field set and
field **order** of every line `results.txt` can hold, against Prime95's, and
asserts that `status` is `F` or `NF` and that `security-code`, `poly1-size`,
`poly2-size`, `build`, `port`, `seed`, `composite` and `note` never appear.
That list is not hypothetical — the output once wrote `seed` where Prime95
writes `start`, caught by reading Prime95's source rather than by running
anything, which is why the check exists; and until 1.9.12 a divisor it could
not split went out as a `C` line with `composite` and `note`, which
mersenne.org refuses. The known-factor cases divide real divisors of M113 and
are checked down to the line written.

It also checks agreement *between* fields, not just their presence:
`stage2-fft-length` must equal `fft-length`, and must be absent from
stage-1-only lines and from P+1 altogether. The equality holds because one FFT
is chosen per job and both stages share it — a property of how the job is
built, not something the writer enforces. If a future stage 2 ever picks its
own transform, that check fires and the writer has to be told where to read
the real length instead of reusing the job's.

## Scope and limitations

- **Windows / MSVC only.** No Makefile, no Linux build, no CI.
- **No PrimeNet automation by this program itself** — no networking of any
  kind, so no auto-fetch and no auto-submit. As of 1.8 `worktodo.txt`/
  `results.txt` understand assignment IDs and known factors, the shape
  [AutoPrimeNet](https://github.com/tdulcet/AutoPrimeNet) writes and reads —
  see **worktodo.txt** and **Results**, above — so running AutoPrimeNet
  alongside this program as a separate process covers the fetch/submit half.
  Without it, results are written for you to upload manually, same as always.
- **`Pminus1=`'s `B2_start` is parsed but not honoured** (see **worktodo.txt**,
  above) — a job carrying one prints a warning and walks the full `(B1,B2]`
  range rather than only the uncovered part.
- **The gcd phase can no longer be interrupted once started, only before.**
  Since 1.8 it runs through GMP's `mpz_gcd`, which has no progress callback
  (the previous implementation's Ctrl-C support relied on one). Ctrl-C is
  still honoured right up to the moment the call starts, and the call itself
  is short: about 12 s at M82589933, where the previous implementation took
  about 140 s.
- **Minimum exponent is 786433.** Every FFT shape needs at least 3 bits/word
  (`FFTShape::minBpw()`); the smallest shape in the catalogue is `256:2:256`
  (262144 words), so nothing below 3 × 262144 = 786432 has any usable shape
  at all. `--bounds` stops with "no FFT fits this exponent", and a run ends
  with `FAILED: no usable FFT config`.
- **Maximum exponent is 4294967295.** Exponents are held in a `u32`
  (`WorktodoEntry::exponent`, `Config::exponent`), so anything larger cannot
  be represented at all. The worktodo parser refuses such a line with the
  exponent quoted back; before 1.9 it wrapped silently and ran a different
  exponent, and 1.9 fixed only the `Pfactor=`/`Pminus1=` path — a bare
  exponent still wrapped until 1.9.1. Both shapes are covered by the
  refusal tests now. In practice the transform catalogue runs out well
  before the type does.
- **The exponent must be prime.** `M_p = 2^p - 1` is only a GIMPS candidate
  for prime `p`, and for composite `p` every `d | p` gives an algebraic
  factor `2^d - 1` — so a run against a mistyped composite exponent can
  "find" a factor and report it as though it were a discovery. Enforced at
  the parser since 1.9.1; before that nothing checked it, despite
  config.txt having always said so.
- **P+1 is a secondary mode.** Its yield per unit work is well below P-1's.
  `pm1` is the compiled-in `method`, but the shipped config.txt sets `both`,
  which runs P+1 before P-1 on every bare exponent (an assignment line runs
  the method its keyword names); set `method = pm1` for P-1 alone.
- **`method = both` does not stop early across methods.** Finding a factor in
  P+1 skips that method's own remaining runs and its stage 2 (a factor
  already in hand makes more searching wasted work) — but P-1 still runs
  afterward regardless, at full cost. The equivalent "stop, we're done"
  check exists *within* each method, not *between* them yet.
- **P+1 has its own B1 and B2 model now, but still shares P-1's pairing
  shape** (`stage2_d`, `stage2_w`) — a GPU-memory budget decision (one
  shared T-table) rather than a cost-model gap.
- **No B2 extension for P+1.** P-1's stage 2 reuses a completed smaller-B2
  walk when you raise B2 (see Resuming above); P+1's does not yet — raising B2
  re-walks the whole range from B1 rather than only the new part. An
  identical re-run at the *same* B2 is not affected by this — like P-1's, a
  completed P+1 stage 2 leaves its accumulator behind and a later run at the
  same bounds skips straight to the gcd, as long as the file is kept (see
  Save files of finished jobs, above). The checkpoint format has room for
  true extension later.
- **Bound selection ignores work already done.** Raising B2 on a finished
  stage 2 is cheap for P-1 (not yet for P+1, per above), but `auto` still picks
  bounds as though nothing had been computed yet either way. Set `b1` and `b2`
  explicitly if you are deliberately working an exponent upwards.
- Not a drop-in replacement for gpuowl: this does factoring only, no PRP or LL.

## Licence

GPLv3 — see [LICENSE](LICENSE) and [ATTRIBUTION.md](ATTRIBUTION.md).
The upstream copyright notices in `src/` are required by GPLv3 §5 and must not
be removed.

The corresponding source for a released binary is the tagged commit it was built
from, in this repository — which satisfies GPLv3 §6. The zip carries `LICENSE`
and `ATTRIBUTION.md` with it.

## Name

"M_p, P-1, GPU". It implements P-1 and P+1 — it is **not** an ECM
implementation.
