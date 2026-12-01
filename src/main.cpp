// ===========================================================================
//  Mp_p-1_gpu  --  GPU P-1 factoring of Mersenne numbers  M_p = 2^p - 1
// ===========================================================================
//
//  P-1 stage 1: with E the product of the largest power of each prime <= B1,
//  compute x = 3^E mod M_p and take gcd(x-1, M_p). A prime factor q = 2kp+1 of
//  M_p is found exactly when k is B1-smooth.
//
//  The bignum GCD is a self-contained recursive half-GCD -- no GMP dependency.
//
//  LICENCE / PROVENANCE. The modular arithmetic -- the whole OpenCL FFT/NTT
//  engine, its kernels, and the tuner -- is derived from gpuowl / PRPLL by
//  Mihai Preda and George Woltman, ported to MSVC. That project is GPLv3, so
//  this one is too, and the per-file "Copyright (C) Mihai Preda" notices must be
//  kept: GPLv3 section 5 requires preserving them, and removing them would make
//  the result undistributable. See LICENCE.md.
//
//  Build:  build.bat        (needs only Visual Studio; no CUDA/OpenCL SDK)
//  Run:    Mp_p-1_gpu.exe [--config config.txt] [--selftest[=which]]
// ===========================================================================

#include "Args.h"
#include "Background.h"
#include "BigInt.h"
#include "Bounds.h"
#include "Config.h"
#include "Context.h"
#include "FFTConfig.h"
#include "File.h"
#include "FileLock.h"
#include "Gcd.h"
#include "Gpu.h"
#include "GpuCommon.h"
#include "PM1.h"
#include "Results.h"
#include "Save.h"
#include "Queue.h"
#include "Stage2Plan.h"
#include "TrigBufCache.h"
#include "Worktodo.h"
#include "clwrap.h"
#include "common.h"
#include "log.h"
#include "timeutil.h"
#include "tune.h"

#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <timeapi.h>                 // timeBeginPeriod -- see main()
#pragma comment(lib, "winmm.lib")

#include <io.h>

#include <algorithm>
#include <atomic>
#include <filesystem>
#include <future>
#include <cstdio>
#include <ctime>
#include <exception>
#include <fstream>
#include <map>
#include <string>
#include <vector>

int runBigIntTests();
int runExponentTest();
int runEngineTests(GpuCommon shared, Queue* q, const std::string& fftSpec, bool quick);
int runPM1Tests(GpuCommon shared, Queue* q, const std::string& fftSpec);
int runExtendTests(GpuCommon shared, Queue* q, const std::string& fftSpec);
int runPP1Tests(GpuCommon shared, Queue* q, const std::string& fftSpec);
int runStage2Tests(GpuCommon shared, Queue* q, const std::string& fftSpec);
int runB2ExtendTests(GpuCommon shared, Queue* q, const std::string& fftSpec);
int runPp1Stage2Tests(GpuCommon shared, Queue* q, const std::string& fftSpec);
FFTConfig chooseVerifiedFFT(GpuCommon shared, Queue* q, u32 E,
                            const std::string& forcedSpec, bool verify,
                            bool forTune);
void recommendFFT(GpuCommon shared, Queue* q, u32 E);

std::atomic<bool> gInterrupted{false};

namespace {

BOOL WINAPI ctrlHandler(DWORD type) {
  if (type == CTRL_C_EVENT || type == CTRL_BREAK_EVENT || type == CTRL_CLOSE_EVENT) {
    gInterrupted.store(true);
    printf("\n  interrupt received, finishing current step...\n");
    return TRUE;
  }
  return FALSE;
}

// The stage-2 pairing shape, sized to the GPU's memory. Shared by the real run
// and by --bounds: the shape sets muls-per-prime, which is an input to the cost
// model, so if the two disagreed --bounds would recommend bounds the run would
// not actually choose.
//
// Queries the device but does not create a Gpu, so it is cheap and safe to call
// from a diagnostic.
// The smallest transform that can hold E, with no GPU involved. Only for
// diagnostics: the real run takes the FFT from chooseVerifiedFFT.
FFTConfig smallestFittingFFT(u32 E) {
  for (const FFTShape& shape : FFTShape::allShapes()) {
    FFTConfig f{shape, 101, CARRY_AUTO};
    if (f.maxExp() >= E && double(E) / double(f.size()) >= f.minBpw()) { return f; }
  }
  throw std::runtime_error("no FFT fits this exponent");
}

// `residueBytes` is the size of one T_j buffer: fft.size() * sizeof(Word), taken
// from the transform that will actually be used. It used to be estimated as
// exponent/18 words of 4 bytes, which was wrong twice over -- Word is 64-bit,
// and the NTT transforms at these sizes carry ~39 bits/word, not 18. The two
// errors happened to cancel to within 8%, which is not a property to rely on.
// b1Hint sizes the pairing window (w*D/2 must not exceed whatever B1 stage 2
// actually runs against, see Stage2Plan.cpp) -- it is a HINT because the real
// B1 isn't known yet the first time this is called (chooseBounds needs the
// shape's mulsPerPrime first). Callers that later learn the real B1 undershot
// the hint call this again with the real value; see main.cpp's job driver.
Stage2Shape pickStage2Shape(const Config& cfg, int deviceOverride, u64 residueBytes, u64 b1Hint) {
  if (cfg.stage2D) { return {cfg.stage2D, cfg.stage2W ? cfg.stage2W : 1}; }
  if (cfg.stage2Mode == STAGE2_OFF) { return {210, 1}; }

  u64 budget = 0;
  auto devices = getAllDeviceIDs();
  const int devIx = (deviceOverride >= 0) ? deviceOverride : (cfg.device >= 0 ? cfg.device : 0);
  if (devIx >= 0 && size_t(devIx) < devices.size()) {
    const cl_device_id dev = devices[devIx];
    if (hasFreeMemInfo(dev)) {
      // CL_DEVICE_GLOBAL_FREE_MEMORY_AMD. Leave room for the transform's own
      // working buffers -- running out of VRAM mid-walk throws the walk away.
      const u64 freeMem = getFreeMem(dev);
      budget = freeMem > (1ull << 30) ? freeMem - (1ull << 30) : 0;
    } else {
      // That extension is AMD-only, so on nVidia it always fails. Falling back
      // to a fixed small budget put an 8 GB card on the floor shape (D=210 w=1,
      // 24 buffers) and cost ~25% of stage-2 throughput. Total memory is
      // queryable everywhere, so size from that instead: keep 2 GB for the
      // transform, the display and the driver, and never claim more than 60%.
      const u64 total = u64(getGpuRamGB(dev) * double(1ull << 30));
      if (total > (2ull << 30)) {
        budget = std::min(total - (2ull << 30), u64(total * 0.6));
      }
    }
  }
  if (!budget) { budget = 512ull << 20; }   // no device info at all: stay small

  Stage2Shape s = chooseStage2Shape(budget, residueBytes, b1Hint);
  if (!s.d) { s = {210, 1}; }
  if (!s.w) { s.w = 1; }
  return s;
}

void banner() {
  printf("=======================================================================\n");
  printf(" %s %s  --  GPU P-1 / P+1 factoring of M_p = 2^p - 1\n",
         PROGRAM_NAME, PROGRAM_VERSION);
  printf("=======================================================================\n\n");
}

void usage() {
  printf(
"usage: Mp_p-1_gpu.exe [mode] [options]\n"
"\n"
"MODES  (default: work through worktodo.txt with config.txt's settings)\n"
"  --config <file>        read the settings from <file> instead of config.txt\n"
"  --list-devices         list the OpenCL GPUs and exit\n"
"  --selftest[=which]     run self-checks; omit =which to run them all\n"
"      =gcd                 BigInt and GCD          (no GPU used)\n"
"      =exponent            stage-1 exponent build  (no GPU used)\n"
"      =stage2plan          stage-2 pairing plan    (no GPU used)\n"
"      =bounds              B1/B2 choice model      (no GPU used)\n"
"      =worktodo            worktodo.txt parsing    (no GPU used)\n"
"      =engine              FFT/squaring engine vs a CPU reference\n"
"      =pm1                 P-1 against known factors\n"
"      =extend              raising B1 on a completed stage 1\n"
"      =pp1                 P+1 Lucas ladder vs a CPU reference\n"
"      =stage2              stage-2 engine vs a CPU reference\n"
"      =b2extend            raising B2 on a completed stage 2\n"
"      =pp1stage2           P+1 stage 2\n"
"  --bench                time FFT configs near the smallest that can hold an\n"
"                         exponent (see -slack below)\n"
"  --tune[=opts]          measure FFT configs and write tune.txt\n"
"\n"
"TYPICAL USE (a new exponent)\n"
"  1. put the exponent in worktodo.txt; leave  fft = auto  in config.txt\n"
"  2. Mp_p-1_gpu.exe --tune noconfig     once -- targets that exponent and\n"
"                                          ends with a VERIFIED recommendation\n"
"  3. Mp_p-1_gpu.exe                     auto picks the best verified config\n"
"\n"
"  You do not need to copy the recommendation into config.txt: `auto` already\n"
"  takes tune.txt in cost order and verifies each entry before use, caching the\n"
"  verdict in fft-verified.txt so later runs pay nothing. Pin a spec only to\n"
"  override that choice.\n"
"\n"
"  'noconfig' is advised for a first run: the kernel-option search verifies its\n"
"  baseline shape before trusting ~50 measurements against it (substituting a\n"
"  working shape, or skipping the search cleanly, if the baseline is broken --\n"
"  this has happened on this hardware) but it is still the slow part of\n"
"  --tune and rarely changes the FFT choice that matters most.\n"
"\n"
"TUNING\n"
"  tune.txt is what makes FFT selection cost-based. Without it the engine\n"
"  falls back to \"first shape that fits\", which ignores the arithmetic type;\n"
"  configs of the SAME size were measured here to differ by up to 6x.\n"
"  Suggested -use kernel settings are appended to Mp_p-1_gpu-tune-config.txt (NOT\n"
"  to config.txt, which is this program's settings file and a different format).\n"
"  That file is read back automatically on every normal run.\n"
"\n"
"  A bare --tune targets the first exponent in worktodo.txt and times both\n"
"  FP64 and NTT. Add 'noconfig' to skip the slower kernel-option search.\n"
"\n"
"  opts is a comma-separated list. Values must be PLAIN DIGITS -- they are\n"
"  parsed with stoull, so \"80M\" silently becomes 80, not 80000000.\n"
"      fp64               time the FP64 transforms\n"
"      ntt                time the integer-NTT transforms\n"
"                         (if you name NEITHER, both are timed. the upstream\n"
"                          tuner defaults to neither, i.e. it times nothing.)\n"
"      nofp32             skip transforms that use FP32\n"
"      quick=1..10        1 = slowest/most accurate, 10 = fastest. Default 7.\n"
"      minexp=N           skip FFTs too small to hold exponent N\n"
"      maxexp=N           skip FFTs much larger than exponent N (roughly\n"
"                         1.2x-2x, not an exact cutoff; if minexp==maxexp\n"
"                         finds nothing, it retries with a 10x ceiling)\n"
"      noconfig           skip the -use option search (times FFTs only)\n"
"  A full sweep takes roughly 30-90 min. To tune only what you need:\n"
"      --tune quick=10,minexp=80000000,maxexp=90000000\n"
"\n"
"OPTIONS\n"
"  -d <n>                 use GPU <n> (see --list-devices); default 0\n"
"  -fft <spec>            force an FFT config, e.g. 4:256:16:256\n"
"                         overrides both config.txt and tune.txt\n"
"  -h, --help             this text\n"
"\n"
"  --bench only:\n"
"  -E <exponent>          exponent to time at        (default 86599237)\n"
"  -n <iters>             iterations per config      (default 200)\n"
"  -slack <factor>        also try FFTs up to this multiple of the smallest\n"
"                         viable size                (default 2.1)\n"
"\n"
"STAGES\n"
"  Stage 1 finds q = 2kp+1 when k is entirely B1-smooth. Stage 2 also finds it\n"
"  when k is B1-smooth apart from ONE prime in (B1,B2] -- the most common\n"
"  near-miss by far, so it roughly doubles the yield for comparable work.\n"
"  P+1 (method = pp1 | both) targets a different quantity, q+1 rather than\n"
"  q-1, so it catches factors P-1 cannot and vice versa; it has its own B1\n"
"  and B2 model but still shares P-1's stage-2 pairing shape.\n"
"  config.txt:  stages = auto | both | 1     (or stage2 = auto | yes | no)\n"
"  With `stages = 1` B1 is optimised alone and comes out LARGER, since nothing\n"
"  else is left to catch a near-miss. A Pminus1= or Pplus1= line decides with\n"
"  its own B1/B2 instead: stage 2 runs exactly when its B2 is above its B1.\n"
"\n"
"Long runs write a single progress line to a terminal, or periodic timestamped\n"
"lines when redirected to a file. Stage 2 checkpoints as it goes and resumes\n"
"automatically; a resumed walk reproduces the accumulator bit for bit.\n");
}


// A factor the assignment itself already declared (Worktodo.h's known_factors)
// is not a discovery, but it turns up in any gcd whose bounds reach its k.
// splitFactors trial-divides only up to k = 2e7, about 52 bits at the
// wavefront, so a known factor above that is never split off on its own: it
// stays inside the divisor left whole, next to any new factor from the same
// gcd. Left in, it ended the job as a "factor found", skipped the stage 2
// the assignment had asked for, and submitted a factor PrimeNet already holds;
// inside a composite it also made a line mersenne.org refused. Prime95 avoids
// the question by dividing known factors out of the number before it starts;
// this program factors M_p whole, so it divides them out of what each gcd
// found instead (withoutKnownFactors, by value) -- and clears foundFactor when
// nothing new is left, so the run carries on looking rather than stopping on
// an old factor.
//
// Every stage result of both methods has the same two members, and every one
// of them can rediscover a known factor.
template <typename Result>
void dropKnownFactors(const Config& cfg, Result& res) {
  if (cfg.knownFactors.empty() || !res.foundFactor) { return; }
  std::vector<std::string> divided;
  res.factors = withoutKnownFactors(res.factors, cfg.knownFactors, cfg.exponent, &divided);
  res.foundFactor = !res.factors.empty();
  for (const std::string& k : divided) {
    log("  M%u: %s is already a known factor of this assignment -- divided\n"
        "      out of what the gcd found, and not reported as a find\n",
        cfg.exponent, k.c_str());
  }
  if (!divided.empty() && !res.foundFactor) {
    log("  M%u: nothing else in this gcd, so it does not count as a find\n", cfg.exponent);
  }
}

// Every divisor here comes out of gcd(..., M_p), so one that fails
// 2^p == 1 (mod value) means broken gcd or splitting code. It must never reach
// results.txt as a factor: the job fails instead, with its line still queued.
// Checked before the worktodo lock is taken, so nothing waits on it.
void requireDivisors(const Config& cfg, const std::vector<FoundFactor>& factors) {
  for (const FoundFactor& ff : factors) {
    if (!ff.dividesMp) {
      throw std::runtime_error(ff.value.dec() + " came out of the gcd but does not divide M"
                               + std::to_string(cfg.exponent) + " -- this is a bug, please"
                               " report it. Nothing was written to " + cfg.resultsFile
                               + ", and the line stays queued");
    }
  }
}

// Console AND log reporting -- this is the single most important line an
// unattended run produces, so it goes through log() rather than printf(),
// unlike most of this file's routine progress output. Separate from the
// results file on purpose: that one is machine-readable for submission,
// this is for the person (or the log) watching. The caller writes the
// results-file line afterwards, under the worktodo lock (runOneJob's
// lockForResult), so a lock another program holds cannot hold back the news.
void announceFactors(const Config& cfg, const std::vector<FoundFactor>& factors) {
  // `factors` is what is left after dropKnownFactors, so the count is of NEW
  // factors, not of the gcd's primes -- and nothing here may assume a stage or
  // a method: a stage-2 k is not B1-smooth, and P+1 depends on q+-1, not k.
  if (factors.size() > 1) {
    log("  %zu new factors from this gcd -- one gcd returns every factor the\n"
        "  bounds reach, not just the first:\n\n", factors.size());
  }
  for (const FoundFactor& ff : factors) {
    if (ff.prime && ff.dividesMp) {
      log("  *** M%u has a factor: %s ***\n", cfg.exponent, ff.value.dec().c_str());
      log("      %zu bits, k = %llu, verified 2^p == 1 (mod q)\n",
          ff.value.bits(), (unsigned long long) ff.k);
    } else if (ff.dividesMp) {
      log("  *** M%u has a COMPOSITE divisor: %s ***\n",
          cfg.exponent, ff.value.dec().c_str());
      log("      %zu bits; could not be split -- its factors have k larger\n"
          "      than the trial-division limit. Reported as it is, in \"factors\";\n"
          "      mersenne.org splits it\n", ff.value.bits());
    } else {
      log("  !!! %s does NOT divide M%u -- this is a bug, please report\n",
          ff.value.dec().c_str(), cfg.exponent);
    }
  }
}

} // namespace

// Set from config once it is read; consulted by main() on every exit path,
// including the ones that return early or throw.
int gPauseMode = PAUSE_AUTO;

namespace {

// True when this process owns the console by itself, i.e. it was double-clicked
// rather than started from an existing shell. Closing such a window destroys
// the output before it can be read, which is the case worth pausing for.
bool launchedByDoubleClick() {
  DWORD pids[4];
  const DWORD n = GetConsoleProcessList(pids, 4);
  return n <= 1 && _isatty(_fileno(stdin)) != 0;
}

} // namespace

namespace {

// ---------------------------------------------------------------------------
// Tuned kernel options, applied only to the exponent they were measured for.
//
// --tune measures things like MODM31 and TABMUL_CHAIN61 and writes the winners
// to Mp_p-1_gpu-tune-config.txt as "-use KEY=VAL" lines. Upstream nothing ever
// read that file back, so the settings were computed and then discarded.
//
// Reading it is not enough on its own. Those measurements belong to the
// transform they were taken on, and the file used to record nothing about
// which that was -- no exponent, no shape, no size -- so there was nothing a
// loader could have checked even if it had wanted to. Applied to a different
// exponent they are not neutral: replaying one such file against a transform it
// was not measured on cost about 32% per squaring.
//
// So --tune now tags each block with the exponent range it targeted, and only a
// block covering the exponent about to run is applied; anything else leaves the
// stock defaults in place. That decision belongs per worktodo entry, not once
// at startup -- a queue holding a 5-million and an 80-million exponent must not
// run the second under the first one's tuning -- which is why this is a
// function called from runOneJob() rather than a one-off read in runMain().
//
// The pre-rename file name is still honoured: it holds measured settings that
// took 30-90 minutes to produce.
// ---------------------------------------------------------------------------

// args.flags as they were before any tune-config was layered on. Restored at
// the start of every call, so one entry's tuning cannot leak into the next.
std::map<std::string, std::string> gStockFlags;

fs::path tuneConfigPath() {
  for (const char* name : {"Mp_p-1_gpu-tune-config.txt", "gpuowl-tune-config.txt"}) {
    if (fs::exists(name)) { return name; }
  }
  return {};
}

void applyTunedOptions(Args& args, u32 E) {
  args.flags = gStockFlags;

  const fs::path path = tuneConfigPath();
  if (path.empty()) { return; }
  // std::getline, not File's line iterator: this file is edited by hand as
  // often as written by --tune, and File::readLine throws on a last line with
  // no newline (or one over 1023 bytes) -- which stopped every job.
  std::ifstream file(path);
  if (!file) { return; }
  const std::string name = path.string();

  u64 lo = 0, hi = 0;                  // range governing the next -use line
  u32 applied = 0, wrongExp = 0, untagged = 0;

  for (std::string line; std::getline(file, line); ) {
    line = rstripNewline(line);

    unsigned long long a = 0, b = 0;
    if (sscanf(line.c_str(), " # tuned-for exponents %llu-%llu", &a, &b) == 2) {
      lo = a; hi = b;
      continue;
    }

    const size_t at = line.find_first_not_of(" \t");
    if (at == std::string::npos || line[at] == '#') { continue; }

    if (line.compare(at, 5, "-use ") == 0) {
      // One tag governs exactly one -use line. Letting a tag carry over would
      // silently lend its range to an untagged line further down the file --
      // the very thing this is here to stop.
      if (!hi)                   { ++untagged; }
      else if (E < lo || E > hi) { ++wrongExp; }
      else                       { args.parse(line); ++applied; }
      lo = hi = 0;
      continue;
    }

    args.parse(line);            // -log, -workers, ...: not transform-specific
  }

  if (applied) {
    printf("  tuned kernel options: %u block(s) in %s cover M%u\n",
           applied, name.c_str(), E);
  }
  if (wrongExp) {
    printf("  tuned kernel options: %u block(s) in %s were measured for other\n"
           "    exponents -- using stock defaults for M%u\n",
           wrongExp, name.c_str(), E);
  }
  if (untagged) {
    printf("  tuned kernel options: %u block(s) in %s carry no exponent and were\n"
           "    ignored -- re-run --tune to make them usable\n",
           untagged, name.c_str());
  }
}

} // namespace

// A job's stage-2 shape and each method's bounds, decided in ONE place: the job
// driver below and --bounds both call this, so --bounds reports the bounds the
// job will actually run at. `cost` arrives with gcdIters and tolerance set;
// this sets its mulsPerPrime to the final shape's. Throws on a B1 that no
// pairing shape can run a stage 2 against. cfg must already hold the entry's
// settings (applyEntry): a line's own B1/B2 arrive pinned, with stage2Mode
// auto, so the line's B2 alone decides whether stage 2 runs.
struct JobPlan {
  Stage2Shape shape;
  Bounds pm1, pp1;
  bool pm1Stage2 = false, pp1Stage2 = false;
  // The muls/prime the bounds were chosen under -- the first shape's. A shape
  // shrunk afterwards changes cost.mulsPerPrime but not the bounds, so --bounds
  // surveys under this one, to agree with its own "chosen" line.
  double chooseMulsPerPrime = 0;
  // config.txt's stage2_d/stage2_w, when they cannot pair against the B1 this
  // job's stage 2 runs against: the job uses an automatic shape instead, and
  // says so. d == 0 when nothing was set aside.
  Stage2Shape pinnedSetAside{0, 0};
  u64 pinnedTooBigFor = 0;     // the B1 the pinned shape could not pair against
};

static JobPlan planJob(const Config& cfg, int deviceOverride, u64 residueBytes, CostModel& cost) {
  JobPlan p;
  p.shape = pickStage2Shape(cfg, deviceOverride, residueBytes, cfg.b1 ? cfg.b1 : 100000);
  cost.mulsPerPrime = buildStage2Plan(1000000, 4000000, p.shape.d, p.shape.w).mulsPerPrime();
  p.chooseMulsPerPrime = cost.mulsPerPrime;

  // Whether ANY active method wants a stage 2 considered at all -- this has
  // to be method-agnostic, not just P-1's own: a pure `method = pp1` run has
  // cfg.doPM1 == false, and chooseBounds's allowStage2 argument decides whether
  // bounds.b2 gets a non-trivial value in the first place. Gating that on P-1
  // alone would silently keep bounds.b2 == bounds.b1 forever for a P+1-only
  // job, no matter what `b2` or `stages` say. chooseJobBounds also carries
  // stages = both's forced stage 2.
  const bool wantAnyStage2 = cfg.stage2Mode != STAGE2_OFF && (cfg.doPM1 || cfg.doPP1);
  p.pm1 = chooseJobBounds(cfg.exponent, cfg.factoredTo, cfg.bias, cost, cfg.b1, cfg.b2,
                          wantAnyStage2, cfg.stage2Mode == STAGE2_ON);
  p.pm1Stage2 = cfg.doPM1 && cfg.stage2Mode != STAGE2_OFF && p.pm1.b2 > p.pm1.b1;

  // P+1's own bounds: q+1's smoothness target is different from P-1's q-1
  // (see pp1Prob's own comment in Bounds.cpp), so reusing P-1's B1 or B2
  // here would optimise the wrong quantity. The pairing SHAPE (D, w,
  // T-table sizing) is still shared -- that's a GPU-memory budget decision,
  // not a cost-model gap, and splitting it would double VRAM use for both
  // methods running at once. `stages = 1` still means "no stage 2 for
  // either method," a single consistent switch (wantAnyStage2 above) -- for an
  // entry without bounds of its own. A line's own B1/B2 set stage2Mode to auto
  // (applyEntry), so its B2 decides.
  p.pp1 = choosePP1Bounds(cfg.exponent, cfg.factoredTo, cfg.bias, cost,
                          u32(cfg.pp1Runs.size()), cfg.b1, cfg.b2, wantAnyStage2);
  p.pp1Stage2 = cfg.doPP1 && cfg.stage2Mode != STAGE2_OFF && p.pp1.b2 > p.pp1.b1;

  // See STAGE2_MIN_B1. The smallest pairing shape cannot walk primes at or
  // below w*D/2 = 105, and buildStage2Plan says so by throwing -- from inside
  // stage 2, which is to say after stage 1 has already run to completion, and
  // again on every restart because the entry is still queued. Worktodo.cpp
  // refuses an assigned B1 under that floor when it parses the line; this is
  // the same refusal for config.txt's own b1, and for P+1's B1, which comes
  // from a different model and so has to be checked separately. Auto-chosen
  // bounds never come near it (the candidate ladder starts at 10000), so this
  // can only fire on a b1 someone pinned by hand.
  if ((p.pm1Stage2 && p.pm1.b1 < STAGE2_MIN_B1) || (p.pp1Stage2 && p.pp1.b1 < STAGE2_MIN_B1)) {
    const u64 tooSmall = p.pm1Stage2 && p.pm1.b1 < STAGE2_MIN_B1 ? p.pm1.b1 : p.pp1.b1;
    throw std::runtime_error(
        "B1 = " + std::to_string(tooSmall) + " is below " + std::to_string(STAGE2_MIN_B1)
        + ", the smallest B1 stage 2 can pair against -- raise b1, or set stages = 1");
  }

  // The shape above was sized against a GUESS (cfg.b1, or 100000 when b1 is
  // auto) because the real B1s aren't known until chooseBounds/choosePP1Bounds
  // run, and those need the shape's mulsPerPrime first. A small exponent or
  // a low bias/factoredTo can auto-pick a real B1 well under that guess, and a
  // line can name a small B1 of its own -- and buildStage2Plan refuses to run
  // stage 2 when w*D/2 exceeds B1 (every prime in range must exceed it, see
  // Stage2Plan.cpp). Shrink the shape to fit whichever real B1 is smallest
  // among the methods that will actually run stage 2 against it.
  //
  // A shape pinned in config.txt (stage2_d/stage2_w) is kept whenever it fits.
  // When it cannot pair against this job's B1, the job takes the automatic
  // shape instead and says so: until 1.9.11 the pin was never overridden, so
  // such a job threw from inside stage 2 -- after stage 1 had run, and again on
  // every restart -- and config.txt beat the line's own B1. config.txt's own
  // pinned b1 cannot get here: loadConfig refuses it against a pinned shape.
  if (p.pm1Stage2 || p.pp1Stage2) {
    u64 minStageB1 = ~0ull;
    if (p.pm1Stage2) { minStageB1 = std::min(minStageB1, p.pm1.b1); }
    if (p.pp1Stage2) { minStageB1 = std::min(minStageB1, p.pp1.b1); }
    if (u64(p.shape.d) * p.shape.w / 2 > minStageB1) {
      Config unpinned = cfg;
      if (cfg.stage2D) {
        p.pinnedSetAside = p.shape;
        p.pinnedTooBigFor = minStageB1;
        unpinned.stage2D = 0;
        unpinned.stage2W = 0;
      }
      p.shape = pickStage2Shape(unpinned, deviceOverride, residueBytes, minStageB1);
      cost.mulsPerPrime = buildStage2Plan(1000000, 4000000, p.shape.d, p.shape.w).mulsPerPrime();
    }
  }
  return p;
}

// Runs one exponent's full job -- FFT/bounds selection through P+1/P-1
// stage 1 and (if warranted) stage 2 -- and returns 0 (done, whether or not
// a factor turned up), 1 (interrupted; nothing more to do until relaunched),
// or throws on failure (caught by runMain's own try/catch, which turns it
// into the usual "FAILED: ..." message and return 2). Called once per
// worktodo.txt entry by runMain's queue loop; cfg must already hold that
// entry's settings (applyEntry, Worktodo.h).
//
// The queue loop consumes the entry only on 0, so 0 must mean every result
// the entry asked for is in the results file. An interrupt that leaves any
// of it undone returns 1, and a result that could not be written throws.
//
// consumeLock: every result is written under the worktodo lock, taken here
// (lockForResult below) and let go only when computing resumes -- so after the
// job's last result, the queue loop consumes the entry under it. Two reasons:
//  - AutoPrimeNet marks a P-1 no-factor result done only if the line is gone
//    when it looks, so "result written, line removed" must be one step to it.
//  - A result must carry the assignment ID its line has NOW. AutoPrimeNet
//    registers a line that has none with PrimeNet and writes the ID it got
//    into the line -- under this lock, also while the job runs. Until 1.9.11
//    the result took the line's ID as loaded when the job started, and
//    AutoPrimeNet reported it with none.
//
// reported: the entry's runs whose results are already in the results file
// (Worktodo.h). Each run checks it before starting and is skipped if it is
// there -- a restart after an interruption, or a run listed twice -- so no
// result is computed or sent twice; each result written is added to it.
static int runOneJob(Config& cfg, const WorktodoEntry& job, GpuCommon shared, Queue& queue,
                     const std::string& fftSpec, int deviceOverride,
                     std::unique_ptr<FileLock>& consumeLock, ReportedRuns& reported) {
  // run/b1/b2 name the run as `reported` keys it: "P-1" or "P+1/<n>", and the
  // bounds it set out to reach -- not those in the line, which for a factor
  // found in stage 1 stop at B1.
  auto mustAppend = [&cfg, &reported](bool written, const std::string& run, u64 b1, u64 b2,
                                      bool factor) {
    if (!written) {
      throw std::runtime_error("could not write the result to " + cfg.resultsFile + "; M"
                               + std::to_string(cfg.exponent) + " stays queued, and its"
                               " checkpoints make the rerun cheap");
    }
    // Not recorded: a P-1 no-factor result of an assignment. AutoPrimeNet
    // sends that one as finished only if the line is already gone from
    // worktodo.txt (autoprimenet.py, the "d" flag), so if the line survives --
    // a crash, or Ctrl-C at the consume lock -- the rerun has to write it
    // again under the lock, or the assignment stays open on PrimeNet. From
    // the complete checkpoints that repeats only the gcds.
    if (run == "P-1" && !factor && !cfg.aid.empty()) {
      reported.leftUnrecorded();
      return;
    }
    reported.add(run, b1, b2, factor);
  };

  // Right before each result is written: the worktodo lock (see consumeLock
  // above), then the line's ID as it is now, if the entry had none. If Ctrl-C
  // ended the wait for the lock, the line is not read -- it could be in the
  // middle of a rewrite -- and the result, written anyway as a finished result
  // always is, keeps the ID it has.
  auto lockForResult = [&cfg, &job, &consumeLock, &reported] {
    if (!consumeLock) { consumeLock = std::make_unique<FileLock>(cfg.worktodoFile); }
    if (!cfg.aid.empty() || !consumeLock->held()) { return; }
    const std::optional<WorktodoEntry> now = rereadEntryLocked(cfg.worktodoFile, job);
    if (now && !now->aid.empty()) {
      cfg.aid = now->aid;
      reported.adoptAid(cfg.aid);
      log("  AID %s: given to this line while the job ran (AutoPrimeNet registers\n"
          "  a line that has none); the result carries it\n", cfg.aid.c_str());
    }
  };

  // Kernel options first: they change how the transform is compiled, so they
  // have to be settled before the FFT below is timed, let alone run.
  applyTunedOptions(*shared.args, cfg.exponent);

  // Phase 3 (the gcd) is CPU-only. gcd_threads no longer has anything to
  // control for the default path: gcd() (Gcd.h) is GMP's mpz_gcd since 1.8,
  // which is single-threaded and does not consult this program's thread
  // pool. Still set, harmlessly, for gcdHalf's own self-tests and as the
  // knob that would matter again if gcdHalf is ever reinstated as gcd()'s
  // implementation -- see Gcd.h's file comment.
  setGcdThreads(cfg.gcdThreads);
  printf("  gcd: GMP, single-threaded\n");

  // ---- FFT, then bounds ---------------------------------------------------
  // Order matters. The transform is chosen first because it fixes the size of
  // one residue, which fixes how many T_j buffers fit, which fixes the stage-2
  // cost per prime -- and that is an input to the bounds model. None of it
  // depends on B1/B2, so there is no circularity, but guessing the residue
  // size instead (as an earlier version did) was wrong by 2x in each direction
  // at once.
  const std::string jobSpec = !fftSpec.empty() ? fftSpec : cfg.fftSpec;
  FFTConfig fft = chooseVerifiedFFT(shared, &queue, cfg.exponent,
                                    jobSpec, cfg.verifyFft, false);
  printf("  FFT %s (%llu words, %.2f bits/word)\n", fft.spec().c_str(),
         (unsigned long long) fft.size(), double(cfg.exponent) / fft.size());

  auto gpu = Gpu::make(&queue, cfg.exponent, shared, fft, {}, false);
  cfg.fftLength = fft.size();   // results.txt "fft-length"

  CostModel cost;
  cost.gcdIters = gcdIterCost(cfg.exponent);
  cost.tolerance = cfg.boundsTolerance;

  // Ask the Gpu, do not compute it here: stage 2 holds its T_j table in
  // middle-transform form, which is 1.5x a Word buffer for these NTTs and also
  // depends on the -use INPLACE/PAD options. Budgeting with the Word size
  // would over-commit by half and could exhaust VRAM mid-walk.
  const u64 residueBytes = gpu->stage2BufferBytes();

  // The stage-2 shape and both methods' bounds -- planJob, which --bounds
  // calls too, so the two cannot disagree.
  const JobPlan plan = planJob(cfg, deviceOverride, residueBytes, cost);
  const Stage2Shape shape = plan.shape;
  const Bounds bounds = plan.pm1;
  const u64 b1 = bounds.b1;
  const bool runStage2 = plan.pm1Stage2;
  const Bounds pp1Bounds = plan.pp1;
  const u64 pp1B1 = pp1Bounds.b1;
  const bool wantPp1Stage2 = plan.pp1Stage2;

  const bool anyRunStage2 = runStage2 || wantPp1Stage2;
  printf("  M%u, trial-factored to %u bits, bias %.1f%s\n", cfg.exponent, cfg.factoredTo,
         cfg.bias, cfg.testsSaved > 0 ? " (the assignment's tests_saved)" : "");
  if (!cfg.aid.empty()) { printf("  AID %s\n", cfg.aid.c_str()); }
  if (cfg.b2StartIgnored) {
    printf("  WARNING: assignment specifies B2_start=%llu (stage 2 partially covered\n"
           "    elsewhere) -- this program cannot import externally-computed stage-2\n"
           "    progress, so it will walk the full (B1,B2] range. Safe (no missed\n"
           "    factors), just not optimal.\n", (unsigned long long) cfg.ignoredB2Start);
  }
  if (cfg.doPM1 && cfg.doPP1) {
    // Two different B1s now -- label which is which, the same way the
    // per-method sections below are already labelled.
    printf("  P-1: B1 = %llu%s\n", (unsigned long long) b1, cfg.b1 ? "" : " (auto)");
    printf("  P+1: B1 = %llu%s (%u seeds)\n", (unsigned long long) pp1B1,
           cfg.b1 ? "" : " (auto)", u32(cfg.pp1Runs.size()));
  } else if (cfg.doPM1) {
    printf("  B1 = %llu%s\n", (unsigned long long) b1, cfg.b1 ? "" : " (auto)");
  } else {
    printf("  B1 = %llu%s (%u seeds)\n", (unsigned long long) pp1B1,
           cfg.b1 ? "" : " (auto)", u32(cfg.pp1Runs.size()));
  }
  if (anyRunStage2) {
    if (runStage2 && wantPp1Stage2) {
      // Two independently-chosen B2s now -- label which is which, same
      // convention as the B1 split above. The pairing shape (D, w, table
      // size) is a shared GPU-memory decision, so it gets its own line
      // rather than repeating per method.
      printf("  P-1: B2 = %llu%s\n", (unsigned long long) bounds.b2, cfg.b2 ? "" : " (auto)");
      printf("  P+1: B2 = %llu%s\n", (unsigned long long) pp1Bounds.b2, cfg.b2 ? "" : " (auto)");
      printf("  pairing D=%u w=%u, %.3f muls/prime\n", shape.d, shape.w, cost.mulsPerPrime);
    } else {
      const u64 b2Shown = runStage2 ? bounds.b2 : pp1Bounds.b2;
      printf("  B2 = %llu%s   pairing D=%u w=%u, %.3f muls/prime\n",
             (unsigned long long) b2Shown, cfg.b2 ? "" : " (auto)",
             shape.d, shape.w, cost.mulsPerPrime);
    }
    printf("  stage-2 table: %u buffers x %.1f MB = %.2f GB of GPU memory\n",
           stage2NumJ(shape.d, shape.w), double(residueBytes) / (1 << 20),
           double(stage2NumJ(shape.d, shape.w)) * double(residueBytes) / (1u << 30));
    if (plan.pinnedSetAside.d) {
      printf("  stage2_d = %u, stage2_w = %u cannot pair against B1 = %llu (w*D/2 is\n"
             "  above it), so this entry's stage 2 uses the automatic shape above\n",
             plan.pinnedSetAside.d, plan.pinnedSetAside.w,
             (unsigned long long) plan.pinnedTooBigFor);
    }
  } else if (cfg.stage2Mode == STAGE2_OFF) {
    printf("  stage 2 disabled (stages = 1); B1 is optimised alone, which makes\n"
           "  it larger than it would be with a stage 2 to catch near-misses\n");
  } else if (cfg.b1 && cfg.b2 == cfg.b1) {
    // Pinned bounds with B2 == B1: the assignment (or config.txt) asked for
    // stage 1 and nothing else. Say so, rather than let the "not worth it"
    // message below imply the cost model made this choice.
    printf("  stage 2 not requested -- the bounds give B1 only, so stage 1 runs\n"
           "  alone whatever `stages` says\n");
  } else {
    printf("  stage 2 not worth running at this exponent and bias -- raise `bias`\n"
           "  if a factor is worth more to you than one PRP test\n");
  }
  if (cfg.doPM1) {
    if (runStage2) {
      printf("  estimated P-1 success %.3f%%  (stage 1 %.3f%% + stage 2 %.3f%%)\n",
             bounds.prob() * 100, bounds.probStage1 * 100, bounds.probStage2 * 100);
    } else {
      printf("  estimated P-1 success %.3f%%\n", bounds.probStage1 * 100);
    }
  }
  if (cfg.doPP1) {
    if (wantPp1Stage2) {
      printf("  estimated P+1 success %.3f%%  (stage 1 %.3f%% + stage 2 %.3f%%, %u seeds)\n",
             pp1Bounds.prob() * 100, pp1Bounds.probStage1 * 100, pp1Bounds.probStage2 * 100,
             u32(cfg.pp1Runs.size()));
    } else {
      printf("  estimated P+1 success %.3f%%  (%u seeds)\n",
             pp1Bounds.probStage1 * 100, u32(cfg.pp1Runs.size()));
    }
  }
  printf("\n");

  // ---- P+1, if asked for ---------------------------------------------------
  // Always before P-1 when both are asked for (MANUAL: "try P+1, then fall
  // through to P-1").
  if (cfg.doPP1) {
    gPhaseTotal = wantPp1Stage2 ? 5 : 3;
    const u64 pp1TargetB2 = wantPp1Stage2 ? pp1Bounds.b2 : pp1B1;
    u32 attempt = 0;
    bool appended = false;
    for (u32 run : cfg.pp1Runs) {
      // Not `break`: falling out of the loop reads as "every run done", and a
      // P+1-only entry would then be consumed with runs never attempted.
      if (gInterrupted.load()) {
        log("\n  interrupted before P+1 run %u; resume by running again.\n", run);
        return 1;
      }
      // Run number -> starting point, Prime95's table: 1 is 2/7, 2 is 6/5,
      // 3 and up a random pair. See Pp1Start::forRun.
      const Pp1Start start = Pp1Start::forRun(run, cfg.exponent);
      const std::string runName = "P+1/" + std::to_string(run);
      ++attempt;
      if (const std::optional<bool> prior = reported.find(runName, pp1B1, pp1TargetB2)) {
        log("\n  P+1 run %u (start %s) is already in %s -- not redoing it\n",
            run, start.label().c_str(), cfg.resultsFile.c_str());
        if (*prior) { break; }      // it found a factor: no further starts, as below
        continue;
      }
      printf("\n  P+1 attempt %u of %u (run %u, start %s)\n", attempt,
             u32(cfg.pp1Runs.size()), run, start.label().c_str());
      consumeLock.reset();          // computing again: the last result's lock goes
      PP1Result pr = runPP1Stage1(*gpu, cfg, pp1B1, start, true);
      if (pr.interrupted) {
        log("\n  interrupted; P+1 progress for start %s is checkpointed.\n",
            start.label().c_str());
        return 1;
      }
      dropKnownFactors(cfg, pr);
      if (pr.foundFactor) {
        announceFactors(cfg, pr.factors);
        requireDivisors(cfg, pr.factors);
        lockForResult();
        mustAppend(writeResultJson(cfg, "P+1", pp1B1, pp1B1, pr.factors, &start, 0),
                   runName, pp1B1, pp1TargetB2, true);
        appended = true;
        break;                      // no point trying further starts
      }
      log("  P+1 start %s: no factor\n", start.label().c_str());

      // Only when stage 1 came up empty for this seed -- a factor already in
      // hand makes the second stage wasted work, exactly like P-1's own rule.
      if (wantPp1Stage2) {
        // Ctrl-C during stage 1's gcd lets the gcd finish, so it lands here.
        // Skipping stage 2 and writing the line below would claim a B2 that
        // never ran. Stage 1 is saved complete: the rerun repeats only its
        // gcd, then does stage 2.
        if (gInterrupted.load()) {
          log("\n  interrupted after P+1 stage 1 for start %s; resume by running again.\n",
              start.label().c_str());
          return 1;
        }
        PP1Stage2Result s2 = runPP1Stage2(*gpu, cfg, pr.residue, start, pp1B1,
                                          pp1Bounds.b2, shape.d, shape.w, true);
        if (s2.interrupted) {
          log("\n  interrupted during P+1 stage 2 for start %s; resume by running again.\n",
              start.label().c_str());
          return 1;
        }
        dropKnownFactors(cfg, s2);
        if (s2.foundFactor) {
          announceFactors(cfg, s2.factors);
          requireDivisors(cfg, s2.factors);
          lockForResult();
          mustAppend(writeResultJson(cfg, "P+1", pp1B1, pp1Bounds.b2, s2.factors, &start, 0),
                     runName, pp1B1, pp1TargetB2, true);
          appended = true;
          break;
        }
        log("  P+1 start %s: no factor in stage 2 either (B2=%llu)\n",
            start.label().c_str(), (unsigned long long) pp1Bounds.b2);
      }
      // One result per RUN, like Prime95: each start is an independent
      // attempt, and a single line covering several of them could not say
      // which start it described.
      lockForResult();
      mustAppend(writeResultJson(cfg, "P+1", pp1B1, pp1TargetB2, {}, &start, 0),
                 runName, pp1B1, pp1TargetB2, false);
      appended = true;
    }
    if (appended) {
      log("\n  appended to %s\n", cfg.resultsFile.c_str());
    }
    if (!cfg.doPM1) {
      return 0;
    }
  }

  const u64 pm1TargetB2 = runStage2 ? bounds.b2 : b1;
  if (reported.find("P-1", b1, pm1TargetB2)) {
    log("\n  P-1 (B1=%llu%s) is already in %s -- not redoing it\n", (unsigned long long) b1,
        runStage2 ? (", B2=" + std::to_string(bounds.b2)).c_str() : "",
        cfg.resultsFile.c_str());
    return 0;
  }

  // Only label this when it follows a P+1 section above -- a pure `method =
  // pm1` job has nothing before it to separate from.
  if (cfg.doPP1) {
    printf("\n  P-1 attempt\n");
  }
  gPhaseTotal = runStage2 ? 5 : 3;

  // The stage-1 gcd is CPU-only and used to run with the GPU sitting idle,
  // which at 100M-digit exponents costs more wall time than the stage-1
  // squarings that produced its input. Stage 2 does not actually need the
  // gcd's ANSWER -- it continues from the stage-1 residue, which is ready the
  // moment stage 1 ends -- it only needs to know whether a factor turned up,
  // because a factor in hand makes stage 2 pointless. So when a stage 2 is
  // coming, run the gcd on another thread and start stage 2 immediately,
  // rather than doing them one after the other.
  //
  // That is a bet, and the odds are on the record: the bounds model prints
  // its own stage-1 success estimate, typically a few percent. In the ~97% of
  // jobs where the gcd comes up empty the overlap is pure profit; in the rest
  // the stage-2 work done so far is discarded -- but a factor was found,
  // which ends the job successfully anyway. Losing that race is the good
  // outcome.
  const bool overlapGcd = runStage2;
  consumeLock.reset();              // computing again: a P+1 result's lock goes
  PM1Result r = runPM1Stage1(*gpu, cfg, b1, true, !overlapGcd);

  if (r.interrupted) {
    log("\n  interrupted; P-1 stage 1 progress is checkpointed.\n");
    return 1;
  }

  // Started here, joined after stage 2 (or immediately below when there is no
  // stage 2 to overlap with). Silent while it runs: its progress line and
  // stage 2's would otherwise interleave on the same terminal.
  // Raised by the background gcd the moment it has a factor that is NOT
  // already known -- which is what ends the job, and therefore what makes the
  // rest of stage 2 pointless. Prime95 never runs stage 2 at all in this case
  // (its stage-1 GCD jumps straight past the stage-2 body); this program has
  // already started it, so it stops it instead.
  //
  // The known-factor filter has to happen HERE, not in main's later
  // dropKnownFactors: a gcd holding nothing but known factors -- on their own
  // or inside a divisor that could not be split -- is no find, and the job goes
  // on to stage 2, which is exactly how a line reaches stage 2 in the first
  // place. Aborting on the raw gcd result would silently turn those runs into
  // no-factor results.
  std::atomic<bool> stage1Won{false};
  std::future<void> gcdTask;
  // Launched even if Ctrl-C has just landed: the gcd checks the flag itself
  // before starting and reports `interrupted`, which the collection below
  // turns into a clean return 1. Skipping the launch instead left no gcd, no
  // stage 2 and no result, and the job returned 0 -- consuming the entry.
  if (overlapGcd) {
    printf("  [%u/5 gcd CPU] gcd(x-1, M_p) running alongside stage 2 --"
           " reported when both finish\n", 3);
    fflush(stdout);
    gcdTask = std::async(std::launch::async, [&r, &cfg, &stage1Won] {
      finishStage1Gcd(r, cfg.exponent, false, /*announce=*/false);
      // A pure read of r: the reporting path on the main thread still runs
      // dropKnownFactors itself, so nothing here mutates or logs. Both ask
      // withoutKnownFactors the same question, so they cannot disagree. A
      // composite divisor counts as a find just as a prime one does, unless
      // known factors are all it holds.
      if (r.foundFactor
          && !withoutKnownFactors(r.factors, cfg.knownFactors, cfg.exponent).empty()) {
        stage1Won.store(true);
      }
    });
  }

  // Reported only once the gcd has actually answered. When it is overlapped
  // its result is not in yet, so this waits until after stage 2 -- announcing
  // "no factor found with B1" here would be a guess, not a result.
  if (!overlapGcd) {
    dropKnownFactors(cfg, r);
    printf("\n");
    if (r.foundFactor) {
      announceFactors(cfg, r.factors);
      requireDivisors(cfg, r.factors);
      lockForResult();
      mustAppend(writeResultJson(cfg, "P-1", r.b1Used, r.b1Used, r.factors, nullptr, 0),
                 "P-1", b1, pm1TargetB2, true);
      log("  appended to %s\n", cfg.resultsFile.c_str());
    } else {
      log("  M%u: no factor found with B1 = %llu\n",
          cfg.exponent, (unsigned long long) r.b1Used);
      // ONE result per job, not one per stage. If stage 2 is going to run, the
      // result is written after it with both bounds; emitting a stage-1-only
      // "NF" here as well would double-report the exponent to PrimeNet and
      // understate the work actually done. A factor found in stage 1 ends the
      // job, so that case is always reported above regardless of runStage2 --
      // and the "appended" line only prints when a write actually happened.
      if (!runStage2) {
        lockForResult();
        mustAppend(writeResultJson(cfg, "P-1", r.b1Used, r.b1Used, {}, nullptr, 0),
                   "P-1", b1, pm1TargetB2, false);
        log("  appended to %s\n", cfg.resultsFile.c_str());
      }
    }
  }

  // ---- stage 2 --------------------------------------------------------------
  // Only when stage 1 came up empty -- a factor already in hand makes the whole
  // second stage wasted work. Stage 2 runs only alongside the overlapped gcd
  // (runStage2 == overlapGcd), so "came up empty" is not known yet and this
  // runs speculatively; see the bet described above. That is also why
  // r.foundFactor must not be read here: the gcd thread is writing it.
  bool ranStage2 = false;
  PM1Stage2Result s2;
  if (runStage2 && !gInterrupted.load()) {
    printf("\n");
    // The plan is built inside: which range actually has to be walked depends
    // on whether a completed stage 2 for a smaller B2 is on disk.
    s2 = runPM1Stage2(*gpu, cfg, r.residue, b1, bounds.b2,
                      shape.d, shape.w, true, &stage1Won);
    ranStage2 = true;
  }

  // Collect the overlapped gcd. Its answer decides which of the two results
  // above is the one worth reporting, so nothing is announced until it lands.
  if (gcdTask.valid()) {
    Timer waitTimer;
    gcdTask.get();
    printf("\n  [%u/5 gcd CPU] done in %s", 3, fmtDuration(r.gcdSecs).c_str());
    // Only interesting when the gcd outlasted stage 2; the other way round it
    // finished during the walk and cost nothing at all.
    if (waitTimer.at() > 1.0) {
      printf(" (%s of it after stage 2 finished)", fmtDuration(waitTimer.at()).c_str());
    }
    printf("\n");

    // The background gcd is the only part of this overlapped path that could
    // not previously be told to stop; see Gcd.h's GcdAborted. Bail before
    // treating r as a real answer -- foundFactor/factors are meaningless when
    // interrupted, same as the non-overlapped check just above this function.
    if (r.interrupted) {
      log("\n  interrupted during the overlapped gcd; resume by running again.\n");
      return 1;
    }

    printf("\n");
    dropKnownFactors(cfg, r);
    if (r.foundFactor) {
      // Stage 1 had it all along. Whatever stage 2 computed meanwhile is
      // discarded -- that is the losing side of the bet, and it still ends
      // the job with a factor.
      if (ranStage2 && !s2.abandoned) {
        // The gcd landed after stage 2 had already finished, so there was
        // nothing left to skip. No wasted time -- the bet simply lost late.
        printf("  stage 1's gcd found a factor; the overlapped stage 2 had already\n"
               "  finished and is discarded\n");
      }
      announceFactors(cfg, r.factors);
      requireDivisors(cfg, r.factors);
      lockForResult();
      mustAppend(writeResultJson(cfg, "P-1", r.b1Used, r.b1Used, r.factors, nullptr, 0),
                 "P-1", b1, pm1TargetB2, true);
      log("  appended to %s\n", cfg.resultsFile.c_str());
      return 0;
    }
    log("  M%u: no factor found with B1 = %llu\n",
        cfg.exponent, (unsigned long long) r.b1Used);
    if (!ranStage2) {
      // With the gcd empty, only Ctrl-C keeps a planned stage 2 from
      // starting, and a stage-1-only line would report less than this entry
      // asked for. Stage 1 is saved complete: the rerun repeats this gcd and
      // goes on to stage 2.
      log("  interrupted before stage 2 started; resume by running again.\n");
      return 1;
    }
  }

  if (ranStage2) {
    printf("\n");
    // Reaching here with `abandoned` set is a contradiction: the flag is
    // raised only by the gcd finding a factor that survives the known-factor
    // filter, and that path reports and returns above. Say so rather than
    // quietly reporting a stage 2 that was cut short as though it had run.
    if (s2.abandoned) {
      log("  !!! stage 2 was abandoned but stage 1 reports no factor -- this is a\n"
          "      bug, please report. Not writing a stage-2 result for M%u.\n", cfg.exponent);
      return 1;
    }
    if (s2.interrupted) {
      log("  interrupted during stage 2; resume by running again.\n");
      return 1;
    }
    dropKnownFactors(cfg, s2);
    if (s2.foundFactor) {
      announceFactors(cfg, s2.factors);
      requireDivisors(cfg, s2.factors);
      lockForResult();
      mustAppend(writeResultJson(cfg, "P-1", b1, bounds.b2, s2.factors, nullptr, shape.d),
                 "P-1", b1, pm1TargetB2, true);
    } else {
      log("  M%u: no factor found in stage 2 either (B1=%llu, B2=%llu)\n",
          cfg.exponent, (unsigned long long) b1, (unsigned long long) bounds.b2);
      lockForResult();
      mustAppend(writeResultJson(cfg, "P-1", b1, bounds.b2, {}, nullptr, shape.d),
                 "P-1", b1, pm1TargetB2, false);
    }
    log("  appended to %s\n", cfg.resultsFile.c_str());
  }
  return 0;
}

static int runMain(int argc, char** argv) {
  // Unbuffered throughout. Redirected to a file, stdout is fully buffered, so
  // anything after the last explicit fflush stays invisible -- which makes a
  // stall look like it happened at the last line that happened to be flushed.
  // The in-place progress line needs unbuffered output anyway.
  setvbuf(stdout, nullptr, _IONBF, 0);

  // log() (used throughout tune.cpp, and for job outcomes below) has always
  // written to stdout only: initLog() -- the call that opens its file half --
  // was declared and defined but never actually invoked anywhere in this
  // program, upstream included. Appended, like every other file this program
  // accumulates (tune.txt, Mp_p-1_gpu-tune-config.txt, ...), so nothing here
  // needs rotation or size management; delete it to reset.
  initLog("Mp_p-1_gpu.log");

  SetConsoleCtrlHandler(ctrlHandler, TRUE);

  try {
    std::string configPath = "config.txt";
    std::string fftSpec, selftest, tuneOpts;
    bool doSelftest = false, doBench = false, doTune = false, doList = false;
    bool doBounds = false;
    int deviceOverride = -1;
    u32 benchE = 86599237, benchIters = 200;
    double sizeSlack = 2.1;

    for (int i = 1; i < argc; ++i) {
      const std::string a = argv[i];
      if (a == "--config" && i + 1 < argc) { configPath = argv[++i]; }
      else if (a == "--bounds") { doBounds = true; }
      else if (a == "--selftest") { doSelftest = true; selftest = "all"; }
      else if (a.rfind("--selftest=", 0) == 0) { doSelftest = true; selftest = a.substr(11); }
      else if (a == "--list-devices") { doList = true; }
      else if (a == "--bench") { doBench = true; }
      // Tuning options are passed through to gpuowl's Tune, which reads them
      // from Args::tune as a comma-separated list. Accepts both
      //   --tune quick=10,minexp=80000000,maxexp=90000000
      //   --tune=quick=10,...
      // Recognised keys: quick=1..10 (10 is fastest/least accurate),
      // minexp=, maxexp= to restrict the exponent range that gets timed, and
      // "noconfig" to skip the -use option search.
      else if (a == "--tune") {
        doTune = true;
        if (i + 1 < argc && argv[i + 1][0] != '-') { tuneOpts = argv[++i]; }
      }
      else if (a.rfind("--tune=", 0) == 0) { doTune = true; tuneOpts = a.substr(7); }
      else if (a == "-d" && i + 1 < argc) { deviceOverride = atoi(argv[++i]); }
      else if (a == "-fft" && i + 1 < argc) { fftSpec = argv[++i]; }
      else if (a == "-E" && i + 1 < argc) { benchE = strtoul(argv[++i], nullptr, 10); }
      else if (a == "-n" && i + 1 < argc) { benchIters = strtoul(argv[++i], nullptr, 10); }
      else if (a == "-slack" && i + 1 < argc) { sizeSlack = atof(argv[++i]); }
      else if (a == "-h" || a == "--help") { banner(); usage(); return 0; }
      else { banner(); printf("unrecognised option '%s'\n\n", a.c_str()); usage(); return 2; }
    }

    banner();

    // ---- load the job -----------------------------------------------------
    // Read before ANY early return, so pause_on_exit governs every exit path --
    // including --list-devices, the self-tests and a config error itself, which
    // are exactly the short paths a double-clicked window would flash past.
    // Also read for --tune: a tune that does not cover the exponent you
    // actually run is wasted effort, so the exponent is worth knowing there.
    Config cfg;
    bool haveConfig = false;
    {
      std::string err;
      haveConfig = loadConfig(configPath, cfg, err);
      if (haveConfig) { gPauseMode = cfg.pauseMode; }
      if (!haveConfig && !doSelftest && !doBench && !doTune && !doList) {
        printf("config error: %s\n", err.c_str());
        return 2;
      }
      if (haveConfig) {
        if (!fftSpec.empty()) { cfg.fftSpec = fftSpec; }
        if (deviceOverride >= 0) { cfg.device = deviceOverride; }
      }
    }

    // config.txt's settings as loaded, before any entry touches cfg. Every
    // entry starts again from these (applyEntry, Worktodo.h), so a value one
    // assignment line supplies -- its method, bounds, TF depth, tests_saved --
    // can never become the setting for the entries after it.
    const Config configured = cfg;

    // Peek at the next queued exponent WITHOUT consuming it, purely so
    // --bounds and --tune (which read cfg.exponent same as always) have
    // something to scope themselves to. The actual job loop below re-reads
    // worktodo.txt itself and consumes entries as their jobs complete, and
    // nothing else reads the peek -- so --selftest, --bench and
    // --list-devices leave the queue (and its lock) alone.
    if (haveConfig && (doBounds || doTune)) {
      std::vector<WorktodoEntry> peek;
      std::string werr;
      if (loadWorktodo(cfg.worktodoFile, peek, werr) && !peek.empty()) {
        // Apply the SAME per-entry settings the job loop does -- the same
        // function -- or --bounds describes a job nobody is going to run: an
        // assignment carrying its own bounds, TF depth, tests_saved, method or
        // nth_run would be surveyed at config.txt's values instead of its own.
        // (--tune uses only the exponent.) Before 1.9.11 the peek copied only
        // some of them and left out the method and nth_run. It still does not
        // consume the entry -- it only borrows its settings.
        applyEntry(cfg, configured, peek.front());
      } else if (!werr.empty()) {
        // Say why. This peek used to discard the error, so a malformed line
        // reached --bounds and --tune as the far less useful "needs an
        // exponent in worktodo.txt" -- the diagnostic existed and was thrown
        // away one frame from where it would have helped.
        printf("%s\n", werr.c_str());
      }
    }

    if (doList) {
      auto devices = getAllDeviceIDs();
      printf("OpenCL GPU devices:\n");
      for (u32 i = 0; i < devices.size(); ++i) {
        printf("  device %u: %s  [driver %s]\n", i,
               getDeviceName(devices[i]).c_str(), getDriverVersion(devices[i]).c_str());
      }
      return 0;
    }

    // These self-tests need no GPU, so handle them before touching a device.
    if (doSelftest && selftest == "gcd") { return runBigIntTests(); }
    if (doSelftest && selftest == "exponent") { return runExponentTest(); }
    if (doSelftest && selftest == "stage2plan") { return runStage2PlanTests(); }
    if (doSelftest && selftest == "bounds") { return runBoundsTests(); }
    if (doSelftest && selftest == "worktodo") { return runWorktodoTests(); }
    if (doSelftest && selftest == "results") { return runResultsTests(); }

    // --bounds: show the surface around the automatic choice, for the queue's
    // first entry. No GPU is brought up; the device is only asked for its free
    // memory, as the run asks it.
    if (doBounds) {
      if (!haveConfig) { printf("--bounds needs a valid config.txt\n"); return 2; }
      if (!cfg.exponent) { printf("--bounds needs an exponent in worktodo.txt\n"); return 2; }
      CostModel cm;
      cm.gcdIters = gcdIterCost(cfg.exponent);
      cm.tolerance = cfg.boundsTolerance;
      // The SAME plan the run makes -- planJob, so the same shape, the same
      // stage policy (stages = 1 / both) and the same bounds -- so what is
      // shown here is what the job will run. The one difference: with no GPU
      // up, the transform size comes from the smallest shape that fits rather
      // than from tune.txt's choice. Until 1.9.11 this printed a P-1 survey
      // for every entry, a P+1-only one included, and ignored `stages`.
      const FFTConfig f = smallestFittingFFT(cfg.exponent);
      const u64 residueBytes = u64(f.size()) * sizeof(Word);
      const JobPlan plan = planJob(cfg, deviceOverride, residueBytes, cm);
      const Stage2Shape& s = plan.shape;
      printf("stage-2 shape D=%u w=%u (%u T-buffers of %.1f MB = %.2f GB)\n",
             s.d, s.w, stage2NumJ(s.d, s.w), double(residueBytes) / (1 << 20),
             double(stage2NumJ(s.d, s.w)) * double(residueBytes) / (1u << 30));
      if (plan.pinnedSetAside.d) {
        printf("  stage2_d = %u, stage2_w = %u cannot pair against B1 = %llu (w*D/2 is\n"
               "  above it), so this entry's stage 2 uses the automatic shape above\n",
               plan.pinnedSetAside.d, plan.pinnedSetAside.w,
               (unsigned long long) plan.pinnedTooBigFor);
      }
      // Surveyed under the muls/prime the bounds were chosen with, so the
      // survey, the tolerance sweep and the "chosen" line agree.
      CostModel chooseCm = cm;
      chooseCm.mulsPerPrime = plan.chooseMulsPerPrime;
      if (cfg.doPM1) {
        printBoundsSurface(cfg.exponent, cfg.factoredTo, cfg.bias, chooseCm, cfg.b1, cfg.b2,
                           cfg.stage2Mode != STAGE2_OFF, cfg.stage2Mode == STAGE2_ON, plan.pm1);
      } else {
        printf("M%u, trial-factored to %u bits, bias %.2f\n", cfg.exponent, cfg.factoredTo,
               cfg.bias);
        printf("This entry runs P+1 only, so there is no P-1 survey.\n");
      }
      if (cfg.doPP1) {
        // Not a full surface -- just enough to make P+1's own model visible
        // through this diagnostic rather than only at job-run time. B1 and
        // B2 are both genuinely chosen for P+1 here; the pairing SHAPE (D,
        // w, T-table sizing) is still shared with P-1, a GPU-memory budget
        // decision rather than a cost-model gap.
        const Bounds& pp1b = plan.pp1;
        if (plan.pp1Stage2) {
          printf("\nP+1 (%u seeds, own B1/B2 model):\n"
                 "  B1=%llu B2=%llu  P(factor)=%.3f%% (%.3f%% + %.3f%%)  work %.1f%% of a PRP test\n",
                 u32(cfg.pp1Runs.size()), (unsigned long long) pp1b.b1,
                 (unsigned long long) pp1b.b2, pp1b.prob() * 100,
                 pp1b.probStage1 * 100, pp1b.probStage2 * 100,
                 (pp1b.workStage1 + pp1b.workStage2) / cfg.exponent * 100);
        } else {
          printf("\nP+1 (%u seeds, own B1/B2 model):\n"
                 "  B1=%llu (no stage 2)  P(factor)=%.3f%%  work %.1f%% of a PRP test\n",
                 u32(cfg.pp1Runs.size()), (unsigned long long) pp1b.b1, pp1b.prob() * 100,
                 pp1b.workStage1 / cfg.exponent * 100);
        }
      }
      return 0;
    }

    // ---- bring up the device ---------------------------------------------
    Args args;
    args.device = (deviceOverride >= 0) ? deviceOverride
                                        : (cfg.device >= 0 ? cfg.device : 0);
    // Command line only. config.txt's fft= describes the JOB's exponent and
    // must not leak into --selftest (whose exponents are ~1e6, where a pinned
    // 2M-word transform is far too large) or into --tune.
    args.fftSpec = fftSpec;

    // The baseline every job starts from. applyTunedOptions() restores it
    // before layering on whatever the tune-config has for that job's exponent,
    // so the tune-config is never read here: there is no single exponent at
    // this point to read it FOR. --tune, --selftest and --bench therefore all
    // measure from the stock defaults, which is what makes a tune reproducible
    // and a selftest a test of the engine rather than of one tuning.
    gStockFlags = args.flags;

    // gpuowl's Tune defaults time_FFTs and time_NTTs BOTH to 0, so a bare
    // "--tune" skips every shape and writes no tune.txt at all -- it looks like
    // a silent failure. Neither selector is a sensible default for a user who
    // just asked to tune, so select both unless one was named explicitly.
    args.tune = tuneOpts;
    if (doTune) {
      if (tuneOpts.find("fp64") == std::string::npos
          && tuneOpts.find("ntt") == std::string::npos) {
        args.tune = args.tune.empty() ? "fp64,ntt" : args.tune + ",fp64,ntt";
        printf("Tuning both FP64 and NTT transforms (pass 'fp64' or 'ntt' to pick one).\n");
      }
      // gpuowl's default tune window is 75M-350M, which has nothing to do with
      // the job being run: tuning outside the exponent's range yields a
      // tune.txt that bestFit then cannot use for it. Default to the configured
      // exponent so a bare "--tune" produces something actually applicable.
      if (haveConfig && cfg.exponent
          && tuneOpts.find("minexp") == std::string::npos
          && tuneOpts.find("maxexp") == std::string::npos) {
        args.tune += ",minexp=" + std::to_string(cfg.exponent)
                   + ",maxexp=" + std::to_string(cfg.exponent);
        printf("Tuning for M%u (from %s); override with minexp=/maxexp=.\n",
               cfg.exponent, cfg.worktodoFile.c_str());
      }
      printf("\n");
    }
    args.setDefaults();

    cl_device_id devId = getDevice(args.device);
    Context context{devId};
    Queue queue{context, false};
    TrigBufCache bufCache{&context};
    Background background;
    GpuCommon shared{&args, &bufCache, &background};

    printf("Device: %s\n\n", getDeviceName(devId).c_str());

    if (doTune) {
      Tune tune{&queue, shared};
      try {
        tune.tune();
      } catch (const char* s) {
        // Ctrl-C during a tune arrives here. Report it as the interruption it
        // is rather than as a failure, and keep whatever was written: the
        // option search appends its results before the shape sweep starts, so
        // a tune stopped late still leaves something usable behind.
        log("\n  --tune stopped: %s\n"
            "  Anything already written to tune.txt and Mp_p-1_gpu-tune-config.txt is kept.\n", s);
        return 1;
      }
      // Never recommend tune's winner unverified -- see recommendFFT().
      if (haveConfig && cfg.exponent) { recommendFFT(shared, &queue, cfg.exponent); }
      else { printf("\n  (no exponent in worktodo.txt, so tune.txt was not verified)\n"); }
      return 0;
    }

    if (doBench) {
      // Unlike a selftest, a benchmark IS one exponent, so tuning measured for
      // it is exactly what should be in force -- otherwise the number reported
      // here would not be the number a real run of it gets.
      applyTunedOptions(args, benchE);
      extern void benchmarkFFT(GpuCommon, Queue*, u32, u32, double, const std::string&);
      benchmarkFFT(shared, &queue, benchE, benchIters, sizeSlack, args.fftSpec);
      return 0;
    }

    if (doSelftest) {
      int rc = 0;
      if (selftest == "all")                          { rc |= runBigIntTests(); }
      if (selftest == "all")                          { rc |= runStage2PlanTests(); }
      if (selftest == "all")                          { rc |= runBoundsTests(); }
      if (selftest == "all")                          { rc |= runWorktodoTests(); }
      if (selftest == "all")                          { rc |= runResultsTests(); }
      if (selftest == "all" || selftest == "engine")  { rc |= runEngineTests(shared, &queue, args.fftSpec, selftest != "all"); }
      if (selftest == "all" || selftest == "pm1")     { rc |= runPM1Tests(shared, &queue, args.fftSpec); }
      if (selftest == "all" || selftest == "extend")  { rc |= runExtendTests(shared, &queue, args.fftSpec); }
      if (selftest == "all" || selftest == "pp1")     { rc |= runPP1Tests(shared, &queue, args.fftSpec); }
      if (selftest == "all" || selftest == "stage2")  { rc |= runStage2Tests(shared, &queue, args.fftSpec); }
      if (selftest == "all" || selftest == "b2extend") { rc |= runB2ExtendTests(shared, &queue, args.fftSpec); }
      if (selftest == "all" || selftest == "pp1stage2") { rc |= runPp1Stage2Tests(shared, &queue, args.fftSpec); }
      if (selftest != "all" && selftest != "engine" && selftest != "pm1"
          && selftest != "extend" && selftest != "pp1" && selftest != "stage2"
          && selftest != "b2extend" && selftest != "pp1stage2") {
        printf("unknown selftest '%s'\n"
               "  no GPU: gcd, exponent, stage2plan, bounds, worktodo\n"
               "  GPU:    engine, pm1, extend, pp1, stage2, b2extend, pp1stage2\n"
               "  omit =which to run them all\n",
               selftest.c_str());
        return 2;
      }
      return rc;
    }

    // ---- process worktodo.txt as a queue -----------------------------------
    // Each entry runs under config.txt's settings with its own line's values on
    // top (applyEntry). A job that throws is NOT caught here -- it propagates
    // to this function's own try/catch below, which stops the whole queue
    // (the entry stays queued, same as a single-exponent run failing today).
    bool printedWaiting = false;
    for (;;) {
      // A Ctrl-C that lands during a job's final gcd lets the job finish and
      // be consumed; stop here rather than start the next one.
      if (gInterrupted.load()) { return 0; }   // ctrlHandler already printed
      std::vector<WorktodoEntry> entries;
      std::string werr;
      bool loadInterrupted = false;
      if (!loadWorktodo(cfg.worktodoFile, entries, werr, &loadInterrupted)) {
        if (loadInterrupted) { return 0; }    // Ctrl-C while another program held the lock
        printf("worktodo error: %s\n", werr.c_str());
        return 2;
      }
      if (entries.empty()) {
        if (!cfg.waitForWork) {
          printf("worktodo.txt is empty -- nothing to do. "
                 "Add an exponent, one per line, and run again.\n");
          return 0;
        }
        // AutoPrimeNet (or a person) may still be about to append a line --
        // wait_for_work trades the usual clean exit for sitting and
        // rechecking, so an unattended run doesn't have to be relaunched by
        // hand every time the queue runs dry.
        if (!printedWaiting) {
          printf("worktodo.txt is empty -- waiting for a new assignment "
                 "(from AutoPrimeNet or by hand). Ctrl-C to stop.\n");
          printedWaiting = true;
        }
        for (u32 waited = 0; waited < cfg.waitPollSeconds * 1000 && !gInterrupted.load(); waited += 250) {
          Timer::usleep(250000);
        }
        if (gInterrupted.load()) { return 0; }   // ctrlHandler already printed
        continue;
      }
      printedWaiting = false;

      const WorktodoEntry job = entries.front();
      // Where the line carries a value it wins, and config.txt fills in the
      // rest -- applyEntry (Worktodo.h) sets every per-entry field, starting
      // again from `configured` each time, so nothing one entry sets can leak
      // into the next. Self-tested in runWorktodoTests, section W.
      applyEntry(cfg, configured, job);

      printf("\n=== M%u (%zu queued) ===\n\n", job.exponent, entries.size());
      // Say so when the line overrules config.txt -- only then: under
      // `method = pm1` a Pfactor= line running P-1 overrules nothing, and a
      // note on every assignment would be noise.
      if ((job.method == WorktodoEntry::PM1_ONLY && configured.doPP1)
          || (job.method == WorktodoEntry::PP1_ONLY && configured.doPM1)) {
        printf("  %s only, named by the assignment keyword -- config.txt's method\n"
               "  does not apply to this entry\n",
               job.method == WorktodoEntry::PM1_ONLY ? "P-1" : "P+1");
      }
      if (job.hasAssignedBounds && job.assignedB2 > job.assignedB1
          && configured.stage2Mode == STAGE2_OFF) {
        printf("  stage 2 to B2 = %llu, named by the assignment line -- config.txt's\n"
               "  stage-1-only setting does not apply to this entry\n",
               (unsigned long long) job.assignedB2);
      }

      std::unique_ptr<FileLock> consumeLock;
      ReportedRuns reported(reportedPath(cfg.worktodoFile), job.exponent, job.aid);
      const int rc = runOneJob(cfg, job, shared, queue, fftSpec, deviceOverride, consumeLock,
                               reported);
      if (rc == 1) { return 1; }   // interrupted mid-job; entry stays queued

      std::string cerr;
      bool consumeInterrupted = false;
      std::vector<WorktodoEntry> left;
      const bool consumed = consumeWorktodoEntry(cfg.worktodoFile, job, cerr, &consumeInterrupted,
                                                 consumeLock.get(), &left);
      consumeLock.reset();
      if (!consumed && consumeInterrupted) {
        log("\n  M%u is finished and its result is in %s, but Ctrl-C came while another\n"
            "  program held %s.lck, so this line is still in %s:\n"
            "    %s\n"
            "  %s\n",
            job.exponent, cfg.resultsFile.c_str(), cfg.worktodoFile.c_str(),
            cfg.worktodoFile.c_str(), job.line.c_str(),
            reported.allRecorded()
                ? "The next start removes it without redoing or reporting anything."
                : "The next start repeats what is not recorded as reported -- from the\n"
                  "  checkpoints, only the gcds -- and writes that result once more (for an\n"
                  "  assignment's P-1 result, that is what makes AutoPrimeNet report the\n"
                  "  assignment finished).");
        return 1;
      }
      if (!consumed) {
        log("WARNING: could not remove completed exponent %u from worktodo.txt: %s\n",
            job.exponent, cerr.c_str());
        return 2;   // do not risk silently reprocessing forever
      }

      // Finished and out of the queue: its record of reported runs goes (with
      // any left by entries no longer queued), and so do its save files --
      // unless keep_save_files, or the same exponent is queued again, where a
      // larger B1 extends from them. `left` was read under the consume's lock.
      forgetReported(reportedPath(cfg.worktodoFile), job.exponent, job.aid, left);
      if (!cfg.keepSaveFiles) {
        const bool queuedAgain = std::any_of(left.begin(), left.end(),
            [&job](const WorktodoEntry& e) { return e.exponent == job.exponent; });
        if (queuedAgain) {
          log("  keeping M%u's save files: it is queued again\n", job.exponent);
        } else {
          std::vector<std::string> exclude;
          if (!cfg.checkpointFile.empty()) {
            for (const char* suffix : {"", ".s2", ".pp1s2"}) {
              exclude.push_back(cfg.checkpointFile + suffix);
              exclude.push_back(cfg.checkpointFile + suffix + ".tmp");
            }
          }
          const DeletedSaves gone = deleteSaveFiles(job.exponent, exclude);
          if (gone.files) {
            log("  deleted %u save file(s) of M%u (%.1f MB)\n", gone.files, job.exponent,
                double(gone.bytes) / 1e6);
          }
        }
      }
    }
  } catch (const char* s) {
    log("\nFAILED: %s\n", s);
    return 2;
  } catch (const std::exception& e) {
    log("\nFAILED: %s\n", e.what());
    return 2;
  } catch (const ReadError& e) {
    // File.h's own error types are plain structs, not std::exception, and used
    // to reach std::terminate from here -- no message, no pause prompt.
    log("\nFAILED: could not read %s\n", e.name.c_str());
    return 2;
  } catch (const WriteError& e) {
    log("\nFAILED: could not write %s\n", e.name.c_str());
    return 2;
  } catch (const CRCError& e) {
    log("\nFAILED: %s is damaged (CRC mismatch)\n", e.name.c_str());
    return 2;
  } catch (...) {
    log("\nFAILED: unexpected error\n");
    return 2;
  }
}

int main(int argc, char** argv) {
  // The host waits on the GPU with std::this_thread::sleep_for (Queue.cpp), and
  // on Windows 10 2004+ a process that has not asked for a finer timer sleeps in
  // steps of the default ~15.6 ms tick -- whatever other programs requested.
  // Measured here: Sleep(1..3) = 15.7 ms. Below ~10M the GPU finishes its queued
  // work well inside that and idles until the host wakes: M1000003 ran stage 1
  // at 44% GPU utilization, 112 us/squaring. With this call, 55 us (2.0x), stage 2
  // 1.58x faster, identical residues; 15M gains ~3%, a wavefront exponent none.
  timeBeginPeriod(1);
  const int rc = runMain(argc, argv);

  // Wrapping runMain() rather than pausing inside it means every exit path is
  // covered -- early returns, config errors and exceptions included. Those are
  // exactly the cases a double-clicked window would otherwise flash and close.
  const bool hold = (gPauseMode == PAUSE_ALWAYS) ||
                    (gPauseMode == PAUSE_AUTO && launchedByDoubleClick());
  if (hold) {
    printf("\n  Press Enter to close this window . . . ");
    fflush(stdout);
    int c;
    while ((c = getchar()) != '\n' && c != EOF) {}
  }
  timeEndPeriod(1);
  return rc;
}
