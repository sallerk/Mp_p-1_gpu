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
// Status is "F" or "NF", the only two a factoring result has. "factors" lists
// every divisor of M_p the gcd yielded, in the order found: the primes
// splitFactors split off, and whole whatever it could not split. A composite
// in "factors" is what mersenne.org expects -- it splits composites itself.
// Known factors are already gone (main.cpp's dropKnownFactors). Until 1.9.12
// an unsplit divisor got a line of its own with status "C", which mersenne.org
// refused (GitHub issue #1).
bool writeResultJson(const Config& cfg, const char* worktype, u64 b1, u64 b2,
                     const std::vector<FoundFactor>& factors, const Pp1Start* start,
                     u32 stage2D) {
  // A value that fails 2^p == 1 (mod value) is no factor of M_p. The caller
  // refuses it first (main.cpp's requireDivisors); this keeps it out of
  // results.txt whoever calls, before the lock is waited for or the file is
  // created.
  for (const FoundFactor& ff : factors) {
    if (!ff.dividesMp) {
      printf("  ERROR: %s does not divide M%u -- not written to %s\n",
             ff.value.dec().c_str(), cfg.exponent, cfg.resultsFile.c_str());
      return false;
    }
  }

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
  // One write at fclose for the whole line, so no reader -- locked or not --
  // ever sees half of it.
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

  if (!factors.empty()) {
    fprintf(f, "{\"status\":\"F\"");
    head();
    fprintf(f, ", \"factors\":[");
    for (size_t i = 0; i < factors.size(); ++i) {
      fprintf(f, "%s\"%s\"", i ? ", " : "", factors[i].value.dec().c_str());
    }
    fprintf(f, "]");
    tail();
    fprintf(f, "}\n");
  } else {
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
  // 8888183 * 319974553: a real divisor of M4444091 left whole, as a gcd's
  // unsplit composite is.
  const std::vector<FoundFactor> composite{factor("2843992382407199", false, true)};
  // Does not divide M4444091 -- what only a broken gcd could hand the writer.
  const std::vector<FoundFactor> notDivisor{factor("55277543419074012358186647", false, false)};

  // MP_SELFTEST_RESULT_LINES=<file> appends every line emitted below to that
  // file, for tools/apncheck.py to hand to AutoPrimeNet's own parser. These
  // checks can only hold the lines to this program's idea of the format: the
  // status "C" line of 1.9.10 and 1.9.11 passed them all, and mersenne.org
  // refused it and AutoPrimeNet would not send it.
  const char* const linesFile = getenv("MP_SELFTEST_RESULT_LINES");
  int linesKept = 0;

  bool lastWrote = false;                      // what the last emit's writer returned
  auto emit = [&](const Config& cfg, const char* wt, u64 b1, u64 b2,
                  const std::vector<FoundFactor>& fs, const Pp1Start* st, u32 d) {
    remove(PATH);
    lastWrote = writeResultJson(cfg, wt, b1, b2, fs, st, d);
    std::string out;
    if (FILE* f = fopen(PATH, "rb")) {
      char buf[8192];
      size_t n;
      while ((n = fread(buf, 1, sizeof(buf), f)) > 0) { out.append(buf, n); }
      fclose(f);
    }
    while (!out.empty() && (out.back() == '\n' || out.back() == '\r')) { out.pop_back(); }
    if (linesFile && *linesFile && !out.empty()) {
      if (FILE* lf = fopen(linesFile, "ab")) {
        if (fprintf(lf, "%s\n", out.c_str()) > 0) { ++linesKept; }
        fclose(lf);
      }
    }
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

  printf("\n  C. a divisor that could not be split goes into factors, status F\n");
  shape("F, composite divisor      -- in factors, whole",
        emit(base, "P-1", 1000, 50000, composite, nullptr, 630),
        {"status", "exponent", "worktype", "factors", "b1", "b2", "d", "stage2-fft-length",
         "fft-length", "program", "timestamp"});
  auto fileExists = [](const char* p) {
    FILE* f = fopen(p, "rb");
    if (f) { fclose(f); }
    return f != nullptr;
  };
  {
    std::vector<FoundFactor> both = found;
    both.push_back(composite[0]);
    const std::string line = emit(base, "P-1", 1000, 50000, both, nullptr, 630);
    ++checks;
    const bool ok = lastWrote && line.rfind("{\"status\":\"F\"", 0) == 0
                 && line.find("\"factors\":[\"636358278473\", \"2843992382407199\"]")
                        != std::string::npos
                 && line.find('\n') == std::string::npos;
    if (!ok) { ++failures; }
    printf("     %s  a prime and a composite from one gcd: one F line, both in factors\n",
           ok ? "PASS" : "FAIL");
  }
  {
    std::vector<FoundFactor> mixed = found;
    mixed.push_back(notDivisor[0]);
    printf("     the two ERROR lines below are expected: the writer refusing them\n");
    const std::string alone = emit(base, "P-1", 1000, 50000, notDivisor, nullptr, 630);
    const bool okAlone = !lastWrote && alone.empty() && !fileExists(PATH);
    const std::string withPrime = emit(base, "P-1", 1000, 50000, mixed, nullptr, 630);
    const bool okMixed = !lastWrote && withPrime.empty() && !fileExists(PATH);
    ++checks;
    const bool ok = okAlone && okMixed;
    if (!ok) { ++failures; }
    printf("     %s  a value that does not divide M_p, alone or beside a factor: nothing\n"
           "           written, no file created, false returned\n", ok ? "PASS" : "FAIL");
  }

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
    // of "start", and "composite" and "note" came from its old status "C"
    // line, which mersenne.org refused. None of them may appear again, and no
    // status but F and NF.
    static const char* FORBIDDEN[] = {"security-code", "poly1-size", "poly2-size",
                                      "build", "port", "seed", "composite", "note"};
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
      if (line.rfind("{\"status\":\"F\",", 0) != 0 && line.rfind("{\"status\":\"NF\",", 0) != 0) {
        clean = false;
        printf("  FAIL status is neither F nor NF: %.40s\n", line.c_str());
      }
    }
    ++checks;
    if (!clean) { ++failures; }
    printf("     %s  none of security-code, poly1-size, poly2-size, build, port,\n"
           "           seed, composite, note appears on any line; status is F or NF\n",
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

  printf("\n  H. known factors divided out of what a gcd found (M113's real factors)\n");
  {
    // 2^113-1 = 3391 * 23279 * 65993 * 1868569 * 1066818132868207, with k =
    // 15, 103, 292, 8268 and about 4.7e12. A trial-division limit of 10 keeps
    // splitFactors from splitting the middle three: it stands in for a
    // wavefront gcd whose factors all have k above the real limit of 2e7,
    // which is how two known factors and a new one once came out of one gcd
    // as a single composite (GitHub issue #1). Proper divisors of M113 only:
    // a gcd equal to M_p is never split or reported.
    const u32 P = 113;
    auto nat = [](const char* d) { Nat n; fromDecimal(d, n); return n; };
    const Nat a = nat("23279"), b = nat("65993"), c = nat("1868569");
    const Nat abc = mul(mul(a, b), c), bc = mul(b, c);
    Config cfg = base;
    cfg.exponent = P;
    auto expect = [&](const char* what, bool ok) {
      ++checks;
      if (!ok) { ++failures; }
      printf("     %s  %s\n", ok ? "PASS" : "FAIL", what);
    };
    auto hasFactors = [](const std::string& line, const std::string& list) {
      return line.rfind("{\"status\":\"F\"", 0) == 0
          && line.find("\"factors\":[" + list + "]") != std::string::npos;
    };
    using Names = std::vector<std::string>;

    const std::vector<FoundFactor> gcdOut = splitFactors(abc, P, 10);
    expect("with k <= 10 tried, 23279*65993*1868569 stays whole: one composite",
           gcdOut.size() == 1 && gcdOut[0].value == abc && !gcdOut[0].prime
           && gcdOut[0].dividesMp);

    {
      Names divided;
      const std::vector<FoundFactor> left =
          withoutKnownFactors(gcdOut, {"23279", "65993"}, P, &divided);
      Config known = cfg;
      known.knownFactors = {"23279", "65993"};
      const std::string line = emit(known, "P-1", 1000, 50000, left, nullptr, 630);
      expect("two known factors inside it: only the new 1868569 (k = 8268) is reported",
             left.size() == 1 && left[0].value == c && left[0].prime && left[0].dividesMp
             && left[0].k == 8268 && divided == Names{"23279", "65993"}
             && lastWrote && hasFactors(line, "\"1868569\""));
    }
    {
      const std::vector<FoundFactor> left = withoutKnownFactors(gcdOut, {"23279"}, P);
      const std::string line = emit(cfg, "P-1", 1000, 50000, left, nullptr, 630);
      expect("one known factor inside it: the rest is still composite, reported whole",
             left.size() == 1 && left[0].value == bc && !left[0].prime && left[0].dividesMp
             && lastWrote && hasFactors(line, "\"" + bc.dec() + "\""));
    }
    {
      const std::vector<FoundFactor> left =
          withoutKnownFactors(gcdOut, {"1868569", "23279", "65993"}, P);
      const std::string line = emit(cfg, "P-1", 1000, 50000, left, nullptr, 630);
      expect("known factors are all it holds: nothing is left, and the line is NF",
             left.empty() && lastWrote && line.rfind("{\"status\":\"NF\",", 0) == 0);
    }
    {
      const Nat big = nat("1066818132868207");
      const std::vector<FoundFactor> split = splitFactors(mul(nat("3391"), big), P);
      const std::vector<FoundFactor> left = withoutKnownFactors(split, {"3391"}, P);
      expect("a known factor split off on its own goes; the other stays as it was",
             split.size() == 2 && left.size() == 1 && left[0].value == big && left[0].prime
             && left[0].k == split[1].k);
    }
    {
      const std::vector<FoundFactor> left = withoutKnownFactors(gcdOut, {"0023279", "065993"}, P);
      expect("known factors written with leading zeros divide out all the same",
             left.size() == 1 && left[0].value == c);
    }
    {
      const std::vector<FoundFactor> left =
          withoutKnownFactors(gcdOut, {mul(a, nat("3391")).dec()}, P);
      expect("a known entry that is itself composite divides out the part it shares",
             left.size() == 1 && left[0].value == bc);
    }
    {
      Names divided;
      const std::vector<FoundFactor> left =
          withoutKnownFactors(gcdOut, {"23279", "23279", "65993"}, P, &divided);
      expect("the same known factor twice: divided out once, named once",
             left.size() == 1 && left[0].value == c && divided == Names{"23279", "65993"});
    }
    {
      Names divided;
      const std::vector<FoundFactor> left = withoutKnownFactors(gcdOut, {"3391"}, P, &divided);
      expect("a known factor that is not in the gcd changes nothing",
             left.size() == 1 && left[0].value == abc && !left[0].prime && divided.empty());
    }
    {
      // Not a divisor of M113. Left for the caller to refuse (requireDivisors),
      // never quietly dropped: the gcd thread and the reporting path must see
      // the same list.
      FoundFactor odd = factor("1000003", true, false);
      const std::vector<FoundFactor> left = withoutKnownFactors({odd}, {"23279"}, P);
      expect("a value that does not divide M_p is passed through untouched",
             left.size() == 1 && left[0].value == odd.value && !left[0].dividesMp);
    }
  }

  remove(PATH);
  if (linesFile && *linesFile) {
    printf("\n  %d result line(s) appended to %s (MP_SELFTEST_RESULT_LINES)\n",
           linesKept, linesFile);
  }
  printf("\nG8: %d/%d checks passed.\n", checks - failures, checks);
  return failures == 0 ? 0 : 1;
}
