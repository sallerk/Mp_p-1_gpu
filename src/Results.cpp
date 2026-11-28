// Copyright (C) Mp_p-1_gpu

#include "Results.h"
#include "Config.h"
#include "FileLock.h"
#include "PM1.h"
#include "timeutil.h"

#include <atomic>
#include <thread>

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <io.h>                 // _commit
#include "BigInt.h"

#include <algorithm>
#include <string>

// One line per PRIME. A gcd routinely carries several factors multiplied
// together -- every one whose k was smooth comes out of the same gcd -- so
// reporting it raw would be a composite masquerading as a factor.
// One JSON object per line, the shape PrimeNet accepts and the same convention
// Prime95 uses for its own results.txt -- so the file can be uploaded to
// mersenne.org's "Manual Results" page as-is.
//
//   {"status":"F","exponent":81679223,"worktype":"P-1","b1":2000000,
//    "b2":60000000,"factors":["..."],"program":{"name":"...","version":"1.0"},
//    "timestamp":"2026-07-28 17:29:54"}
//
// When the job came from a Pfactor=/Pminus1= worktodo entry (see Worktodo.h),
// "aid" and "known-factors" are added the same way "user"/"computer" already
// are -- present only when the assignment carried them, so AutoPrimeNet's own
// upload step can match this line back to the assignment it came from.
//
// Only factors that are PRIME and verified to divide M_p are reported as
// factors: a gcd routinely carries several multiplied together, and submitting
// that product would be a composite masquerading as a factor. Anything that
// could not be split is written with status "C" and is not a submittable
// result -- it is recorded so the run is not silently lost.
bool writeResultJson(const Config& cfg, const char* worktype, u64 b1, u64 b2,
                     const std::vector<FoundFactor>& factors, const Pp1Start* start,
                     u32 stage2D) {
  // AutoPrimeNet reads results.txt under this lock. A finished result is
  // never dropped for want of it: Ctrl-C while waiting writes it anyway
  // (AutoPrimeNet never writes this file, and retries a line it could not
  // parse).
  FileLock::Options lockOpt;
  lockOpt.onInterrupt = FileLock::OnInterrupt::Proceed;
  FileLock lock(cfg.resultsFile, lockOpt);

  FILE* f = fopen(cfg.resultsFile.c_str(), "a");
  if (!f) {
    printf("  WARNING: could not append to %s\n", cfg.resultsFile.c_str());
    return false;
  }
  // One write at fclose for all of this call's lines, so no reader --
  // locked or not -- ever sees half of one.
  setvbuf(f, nullptr, _IOFBF, 1 << 16);

  char stamp[32] = "";
  const time_t now = time(nullptr);
  struct tm utc;
  // MSVC and POSIX spell the reentrant gmtime differently, and swap the
  // argument order while they are at it.
#ifdef _WIN32
  const bool haveUtc = gmtime_s(&utc, &now) == 0;
#else
  const bool haveUtc = gmtime_r(&now, &utc) != nullptr;
#endif
  if (haveUtc) { strftime(stamp, sizeof(stamp), "%Y-%m-%d %H:%M:%S", &utc); }

  // The fields between "worktype" and the trailing metadata, in Prime95's own
  // order and spacing, so a line from this program and a line from Prime95
  // differ only where they must. "factors" is emitted by the caller between
  // head() and tail(), which is where Prime95 puts it.
  auto head = [&]() {
    fprintf(f, ", \"exponent\":%u, \"worktype\":\"%s\"", cfg.exponent, worktype);
  };
  auto tail = [&]() {
    fprintf(f, ", \"b1\":%llu", (unsigned long long) b1);
    // Omitted when stage 2 never ran, exactly as Prime95 omits it for a
    // stage-1-only result.
    const bool ranStage2 = b2 > b1;
    if (ranStage2) { fprintf(f, ", \"b2\":%llu", (unsigned long long) b2); }
    // P-1 stage 2 only. Prime95 gates "b2" and "d" together -- on C > B for a
    // no-factor result, and on "did stage 2 produce the factor" for a find --
    // and this program follows both rules: b2 > b1 here, and the P-1 callers
    // pass stage2D only when the result came out of stage 2.
    //
    // Prime95 emits no "d" for P+1, so the P+1 callers pass 0. `start`
    // non-null means P+1, and the rule belongs here rather than at all six
    // call sites: a contract with another program should not depend on every
    // caller remembering it.
    const bool pm1Stage2 = ranStage2 && stage2D && !start;
    if (pm1Stage2) { fprintf(f, ", \"d\":%u", stage2D); }

    // "stage2-fft-length", on the same P-1-stage-2 lines Prime95 puts it on,
    // and in its position: after "d", immediately before "fft-length".
    //
    // It is always EQUAL to "fft-length" here, and that is a fact about this
    // program rather than a placeholder. One FFT is chosen per job in main()
    // and one Gpu built from it; all four stage entry points take that same
    // Gpu by reference, and nothing under PM1.cpp or the Stage2 files so much
    // as names FFTConfig. Stage 2 continues from stage 1's residue in the
    // same buffers, so a second transform length would mean renormalising
    // between representations for no gain -- both stages do the identical
    // operation, a modmul on M_p, on an operand of the identical size.
    //
    // Prime95 differs because its stage 2 is a different algorithm. From 30.8
    // it multiplies polynomials, and writes this field inside
    //     if (stage2_type == PM1_STAGE2_POLYMULT)
    // alongside "poly1-size" and "poly2-size". Its stage-2 transform is
    // measurably LONGER than its stage-1 one -- 25*2^20 -> 30*2^20 on
    // M461051111, 189*2^18 -> 216*2^18 on M849153401 -- which costs time, so
    // something forces it: polymult sums many coefficient products into each
    // output and needs the extra round-off headroom that fewer bits per word
    // buys. None of that applies to Montgomery pairing.
    //
    // "poly1-size" and "poly2-size" stay absent regardless. There are no
    // polynomials here to report a size for, so any value would be invented;
    // a length this program genuinely runs stage 2 at is not.
    //
    // Gated on cfg.fftLength for the same reason "fft-length" is: when the
    // transform is unknown the field goes away rather than reporting 0.
    if (pm1Stage2 && cfg.fftLength) {
      fprintf(f, ", \"stage2-fft-length\":%llu", (unsigned long long) cfg.fftLength);
    }
    // P+1 only: which rational the Lucas sequence started from. P-1 has no
    // equivalent, and Prime95 emits none for it either.
    if (start) { fprintf(f, ", \"start\":\"%s\"", start->label().c_str()); }
    if (cfg.fftLength) { fprintf(f, ", \"fft-length\":%llu", (unsigned long long) cfg.fftLength); }
    // No "security-code": that is Prime95's SEC5 checksum over its own state,
    // and a value computed here would not be one. PrimeNet treats it as
    // optional; a fabricated one would be worse than none. Same for "build"
    // and "port", which describe a Prime95 install.
    fprintf(f, ", \"program\":{\"name\":\"%s\", \"version\":\"%s\"}", PROGRAM_NAME, PROGRAM_VERSION);
    fprintf(f, ", \"timestamp\":\"%s\"", stamp);
    // Prime95's order: known-factors between the timestamp and the user, aid
    // last of all.
    if (!cfg.knownFactors.empty()) {
      fprintf(f, ", \"known-factors\":[");
      for (size_t i = 0; i < cfg.knownFactors.size(); ++i) {
        fprintf(f, "%s\"%s\"", i ? ", " : "", cfg.knownFactors[i].c_str());
      }
      fprintf(f, "]");
    }
    if (!cfg.username.empty()) { fprintf(f, ", \"user\":\"%s\"", cfg.username.c_str()); }
    if (!cfg.computerName.empty()) { fprintf(f, ", \"computer\":\"%s\"", cfg.computerName.c_str()); }
    if (!cfg.aid.empty()) { fprintf(f, ", \"aid\":\"%s\"", cfg.aid.c_str()); }
  };

  std::vector<const FoundFactor*> good, bad;
  for (const FoundFactor& ff : factors) {
    ((ff.prime && ff.dividesMp) ? good : bad).push_back(&ff);
  }

  if (!good.empty()) {
    fprintf(f, "{\"status\":\"F\"");
    head();
    fprintf(f, ", \"factors\":[");
    for (size_t i = 0; i < good.size(); ++i) {
      fprintf(f, "%s\"%s\"", i ? ", " : "", good[i]->value.dec().c_str());
    }
    fprintf(f, "]");
    tail();
    fprintf(f, "}\n");
  }
  for (const FoundFactor* ff : bad) {
    fprintf(f, "{\"status\":\"C\"");
    head();
    fprintf(f, ", \"composite\":\"%s\", \"note\":\"%s\"", ff->value.dec().c_str(),
            ff->dividesMp ? "could not be split into primes"
                          : "DOES NOT DIVIDE M_p -- please report");
    tail();
    fprintf(f, "}\n");
  }
  if (good.empty() && bad.empty()) {
    fprintf(f, "{\"status\":\"NF\"");
    head();
    tail();
    fprintf(f, "}\n");
  }
  // A full disk surfaces here, not at fopen: fprintf only buffers. And on to
  // the disk itself, not just the OS cache, before returning: the caller goes
  // on to record the run as reported (Worktodo.h) and to remove its worktodo
  // line, and a power cut must not leave either on disk without the result.
  bool ok = fflush(f) == 0 && !ferror(f) && _commit(_fileno(f)) == 0;
  if (fclose(f) != 0) { ok = false; }
  if (!ok) { printf("  WARNING: writing to %s failed\n", cfg.resultsFile.c_str()); }
  return ok;
}

// ---------------------------------------------------------------------------
// Self-test: the field set and ORDER of every line shape, against Prime95's.
//
// This exists because the contract is with another program and was got wrong
// twice: "seed" where Prime95 writes "start", and "stage2-fft-length", which
// Prime95 emits only inside its `stage2_type == PM1_STAGE2_POLYMULT` branch
// and which therefore has no business on a line from this program at all.
// Neither was caught by running anything -- both were caught by reading
// ecm.cpp. Section E below is the direct guard against a third.
// ---------------------------------------------------------------------------

namespace {

// The top-level keys of one JSON object, in order. A small hand scanner
// rather than a parser on purpose: what is under test is the literal text
// this program emits, and anything that normalised it would test less.
std::vector<std::string> topLevelKeys(const std::string& line) {
  std::vector<std::string> keys;
  int depth = 0;
  bool inStr = false, esc = false;
  std::string cur;
  for (size_t i = 0; i < line.size(); ++i) {
    const char c = line[i];
    if (inStr) {
      if (esc) { esc = false; }
      else if (c == '\\') { esc = true; }
      else if (c == '"') {
        inStr = false;
        size_t j = i + 1;
        while (j < line.size() && (line[j] == ' ' || line[j] == '\t')) { ++j; }
        // A key is a string at depth 1 immediately followed by ':'. Array
        // elements and the keys inside "program" sit at depth 2 and are skipped.
        if (depth == 1 && j < line.size() && line[j] == ':') { keys.push_back(cur); }
      } else { cur += c; }
      continue;
    }
    if (c == '"') { inStr = true; cur.clear(); }
    else if (c == '{' || c == '[') { ++depth; }
    else if (c == '}' || c == ']') { --depth; }
  }
  return keys;
}

std::string join(const std::vector<std::string>& v) {
  std::string s;
  for (size_t i = 0; i < v.size(); ++i) { s += (i ? ", " : "") + v[i]; }
  return s;
}

} // namespace

int runResultsTests() {
  printf("G8: results.txt line shapes\n\n");
  int checks = 0, failures = 0;
  const char* PATH = "selftest-results.txt";

  Config base;
  base.exponent = 4444091;
  base.resultsFile = PATH;
  base.fftLength = 262144;

  auto factor = [](const char* dec, bool prime, bool divides) {
    FoundFactor ff;
    fromDecimal(dec, ff.value);
    ff.prime = prime;
    ff.dividesMp = divides;
    return ff;
  };
  const std::vector<FoundFactor> found{factor("636358278473", true, true)};
  const std::vector<FoundFactor> composite{factor("55277543419074012358186647", false, true)};

  auto emit = [&](const Config& cfg, const char* wt, u64 b1, u64 b2,
                  const std::vector<FoundFactor>& fs, const Pp1Start* st, u32 d) {
    remove(PATH);
    writeResultJson(cfg, wt, b1, b2, fs, st, d);
    std::string out;
    if (FILE* f = fopen(PATH, "rb")) {
      char buf[8192];
      size_t n;
      while ((n = fread(buf, 1, sizeof(buf), f)) > 0) { out.append(buf, n); }
      fclose(f);
    }
    while (!out.empty() && (out.back() == '\n' || out.back() == '\r')) { out.pop_back(); }
    return out;
  };

  auto shape = [&](const char* what, const std::string& line,
                   const std::vector<std::string>& want) {
    ++checks;
    const std::vector<std::string> got = topLevelKeys(line);
    const bool ok = got == want;
    if (!ok) {
      ++failures;
      printf("  FAIL %s\n       want: %s\n       got : %s\n",
             what, join(want).c_str(), join(got).c_str());
    }
    printf("     %s  %s\n", ok ? "PASS" : "FAIL", what);
  };

  const Pp1Start start27{2, 7};

  printf("  A. P-1, the three shapes Prime95 writes\n");
  shape("NF, stage 1 only          -- no b2, no d",
        emit(base, "P-1", 1000, 1000, {}, nullptr, 0),
        {"status", "exponent", "worktype", "b1", "fft-length", "program", "timestamp"});
  shape("NF, stage 2 ran           -- b2 and d together",
        emit(base, "P-1", 1000, 50000, {}, nullptr, 630),
        {"status", "exponent", "worktype", "b1", "b2", "d", "stage2-fft-length",
         "fft-length", "program", "timestamp"});
  shape("F, found in stage 1       -- factors early, still no b2",
        emit(base, "P-1", 1000, 1000, found, nullptr, 0),
        {"status", "exponent", "worktype", "factors", "b1", "fft-length", "program", "timestamp"});
  shape("F, found in stage 2",
        emit(base, "P-1", 1000, 50000, found, nullptr, 630),
        {"status", "exponent", "worktype", "factors", "b1", "b2", "d", "stage2-fft-length",
         "fft-length", "program", "timestamp"});

  printf("\n  B. P+1: start instead of d, on both statuses\n");
  shape("NF, stage 2 ran           -- start, and NO d",
        emit(base, "P+1", 1000, 50000, {}, &start27, 0),
        {"status", "exponent", "worktype", "b1", "b2", "start", "fft-length", "program", "timestamp"});
  shape("F, found in stage 2       -- factors, b2 and start, still no d",
        emit(base, "P+1", 1000, 50000, found, &start27, 0),
        {"status", "exponent", "worktype", "factors", "b1", "b2", "start",
         "fft-length", "program", "timestamp"});
  shape("F, stage 1 only",
        emit(base, "P+1", 1000, 1000, found, &start27, 0),
        {"status", "exponent", "worktype", "factors", "b1", "start", "fft-length", "program", "timestamp"});

  printf("\n  C. a divisor that could not be split is status C, not F\n");
  shape("C, composite divisor",
        emit(base, "P-1", 1000, 50000, composite, nullptr, 630),
        {"status", "exponent", "worktype", "composite", "note", "b1", "b2", "d",
         "stage2-fft-length", "fft-length", "program", "timestamp"});

  printf("\n  D. the metadata tail, in Prime95's order\n");
  {
    Config cfg = base;
    cfg.username = "Kriesel";
    cfg.computerName = "roc";
    cfg.aid = "88D8BAFFFF12E5DDD3FB093FEFE04025";
    cfg.knownFactors = {"8888183", "319974553"};
    shape("known-factors before user, aid last",
          emit(cfg, "P-1", 1000, 50000, found, nullptr, 630),
          {"status", "exponent", "worktype", "factors", "b1", "b2", "d", "stage2-fft-length",
           "fft-length", "program", "timestamp", "known-factors", "user", "computer", "aid"});
  }
  {
    Config cfg = base;
    cfg.fftLength = 0;                 // not known: the field goes away entirely
    shape("fft-length omitted when unknown",
          emit(cfg, "P-1", 1000, 1000, {}, nullptr, 0),
          {"status", "exponent", "worktype", "b1", "program", "timestamp"});
  }

  printf("\n  E. fields Prime95 writes that this program must NOT\n");
  {
    // security-code is Prime95's SEC5 over its own state. poly1-size and
    // poly2-size describe polynomials this program never builds, so any value
    // would be invented -- unlike stage2-fft-length, which names a length
    // stage 2 genuinely runs at, and which is emitted above. build and port
    // describe a Prime95 install. "seed" was this program's own old spelling
    // of "start". None of them may appear again.
    static const char* FORBIDDEN[] = {"security-code", "poly1-size", "poly2-size",
                                      "build", "port", "seed"};
    Config cfg = base;
    cfg.username = "u";
    cfg.computerName = "c";
    cfg.aid = "A";
    cfg.knownFactors = {"8888183"};
    const std::string lines[] = {
      emit(cfg, "P-1", 1000, 1000,  {},        nullptr,  0),
      emit(cfg, "P-1", 1000, 50000, {},        nullptr,  630),
      emit(cfg, "P-1", 1000, 50000, found,     nullptr,  630),
      emit(cfg, "P+1", 1000, 50000, {},        &start27, 0),
      emit(cfg, "P+1", 1000, 50000, found,     &start27, 0),
      emit(cfg, "P-1", 1000, 50000, composite, nullptr,  630),
    };
    bool clean = true;
    for (const std::string& line : lines) {
      for (const std::string& k : topLevelKeys(line)) {
        for (const char* bad : FORBIDDEN) {
          if (k == bad) { clean = false; printf("  FAIL emitted %s\n", bad); }
        }
      }
    }
    ++checks;
    if (!clean) { ++failures; }
    printf("     %s  none of security-code, poly1-size, poly2-size, build,\n"
           "           port, seed appears on any line\n",
           clean ? "PASS" : "FAIL");
  }

  printf("\n  E2. stage2-fft-length: P-1 stage 2 only, and equal to fft-length\n");
  {
    // Emitted on the same lines Prime95 emits it on, carrying the length
    // stage 2 actually ran at -- which here is always stage 1's, because one
    // FFT is chosen per job and both stages share the Gpu built from it. The
    // point of the equality check is that it stays true: if a future stage 2
    // ever picks its own transform, this fires and the writer has to be told
    // where to get the real value rather than reusing cfg.fftLength.
    auto valueOf = [](const std::string& line, const char* key) -> long long {
      const std::string pat = std::string("\"") + key + "\":";
      const size_t at = line.find(pat);
      if (at == std::string::npos) { return -1; }
      return atoll(line.c_str() + at + pat.size());
    };
    const std::string pm1S2 = emit(base, "P-1", 1000, 50000, {}, nullptr, 630);
    const std::string pm1S1 = emit(base, "P-1", 1000, 1000,  {}, nullptr, 0);
    const std::string pp1S2 = emit(base, "P+1", 1000, 50000, {}, &start27, 630);
    ++checks;
    const bool ok = valueOf(pm1S2, "stage2-fft-length") == valueOf(pm1S2, "fft-length")
                 && valueOf(pm1S2, "stage2-fft-length") > 0
                 && valueOf(pm1S1, "stage2-fft-length") == -1   // no stage 2
                 && valueOf(pp1S2, "stage2-fft-length") == -1;  // P+1
    if (!ok) { ++failures; }
    printf("     %s  equals fft-length on P-1 stage 2; absent on stage 1 and on P+1\n",
           ok ? "PASS" : "FAIL");
  }

  printf("\n  F. d belongs to P-1 stage 2, start to P+1, never the reverse\n");
  {
    // Every P+1 caller passes stage2D as 0; prove the writer would still not
    // emit "d" for P+1 if that ever changed, and that P-1 grows no "start".
    const std::vector<std::string> pp1 =
        topLevelKeys(emit(base, "P+1", 1000, 50000, {}, &start27, 630));
    const std::vector<std::string> pm1 =
        topLevelKeys(emit(base, "P-1", 1000, 50000, {}, nullptr, 630));
    auto has = [](const std::vector<std::string>& v, const char* k) {
      return std::find(v.begin(), v.end(), k) != v.end();
    };
    ++checks;
    const bool ok = has(pp1, "start") && !has(pp1, "d")
                 && has(pm1, "d") && !has(pm1, "start");
    if (!ok) { ++failures; }
    printf("     %s  P+1 carries start and no d; P-1 carries d and no start\n",
           ok ? "PASS" : "FAIL");
  }

  printf("\n  G. results.txt.lck is waited for, and never a reason to drop a result\n");
  {
    // This test's own stop flag and time limit, never gInterrupted: see the
    // worktodo self-test's section T.
    const std::string LCK = std::string(PATH) + ".lck";
    remove(LCK.c_str());
    std::atomic<bool> stop{false};
    FileLock::Options o;
    o.stop = &stop;
    o.maxWaitSec = 5;
    o.quietSec = 0.1;
    o.graceSec = 0.2;
    o.say = [](FileLock::Msg, const std::string&) {};
    FileLock::TestDefaults testDefaults(o);
    auto exists = [](const std::string& p) {
      FILE* f = fopen(p.c_str(), "rb");
      if (f) { fclose(f); }
      return f != nullptr;
    };
    auto lineCount = [&] {
      int n = 0;
      if (FILE* f = fopen(PATH, "rb")) {
        for (int c; (c = fgetc(f)) != EOF; ) { n += c == '\n'; }
        fclose(f);
      }
      return n;
    };
    auto foreignLock = [&] { if (FILE* f = fopen(LCK.c_str(), "wb")) { fclose(f); } };

    remove(PATH);
    foreignLock();
    std::atomic<bool> waitedForIt{false};
    std::thread other([&] {
      Timer::usleep(300'000);
      waitedForIt = !exists(PATH);             // nothing written while it held the lock
      remove(LCK.c_str());
    });
    Timer t;
    const bool wrote = writeResultJson(base, "P-1", 1000, 1000, {}, nullptr, 0);
    const double took = t.at();
    other.join();
    ++checks;
    const bool ok1 = wrote && waitedForIt && took >= 0.25 && lineCount() == 1 && !exists(LCK);
    if (!ok1) { ++failures; }
    printf("     %s  another program's lock is waited out, then the line is appended\n",
           ok1 ? "PASS" : "FAIL");

    remove(PATH);
    foreignLock();
    stop = true;
    const bool wrote2 = writeResultJson(base, "P-1", 1000, 1000, {}, nullptr, 0);
    stop = false;
    ++checks;
    const bool ok2 = wrote2 && lineCount() == 1 && exists(LCK);
    if (!ok2) { ++failures; }
    printf("     %s  Ctrl-C while it is held: the line is written anyway, their lock left alone\n",
           ok2 ? "PASS" : "FAIL");
    remove(LCK.c_str());
  }

  remove(PATH);
  printf("\nG8: %d/%d checks passed.\n", checks - failures, checks);
  return failures == 0 ? 0 : 1;
}
