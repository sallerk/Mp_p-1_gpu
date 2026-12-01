// Copyright (C) Mp_p-1_gpu

#include "Worktodo.h"
#include "BigInt.h"
#include "Config.h"
#include "Bounds.h"
#include "FileLock.h"
#include "Save.h"
#include "Stage2Plan.h"
#include "log.h"
#include "timeutil.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <mutex>
#include <system_error>
#include <thread>

#include <fcntl.h>
#include <io.h>
#include <share.h>
#include <sys/stat.h>

// For the lock self-test's third program (section T). Lean, as in FileLock.cpp:
// common.h (via timeutil.h) says `using namespace std`, and the full windows.h
// would see std::byte clash with its own byte.
#define WIN32_LEAN_AND_MEAN
#include <windows.h>

using namespace std;

namespace {

// A private copy of Config.cpp's own trim() -- not worth sharing a header
// over five lines, and this file has no other reason to depend on Config.cpp.
string trim(const string& s) {
  size_t a = 0, b = s.size();
  while (a < b && isspace((unsigned char) s[a])) { ++a; }
  while (b > a && isspace((unsigned char) s[b - 1])) { --b; }
  return s.substr(a, b - a);
}

string lower(string s) {
  for (char& c : s) { c = (char) tolower((unsigned char) c); }
  return s;
}

// Deliberately NOT File's range-for line iterator (used by
// TuneEntry::readTuneFile and the vendored, currently-unused
// deleteLine()/copyWithout() in fs.cpp): File::readLine() throws if a line
// does not end in '\n', which is fine for a machine-written file like
// tune.txt but wrong here -- worktodo.txt is hand-edited, and a text editor
// not adding a trailing newline to the last line is routine, not an error.
//
// One WHOLE line, terminator and all, however long. A plain
// fgets(buf, 1024, f) stops at its buffer and hands the remainder back as
// though it were the next line, which both loops below then parsed as an
// entry in its own right: a comment longer than 1023 bytes whose tail
// happened to be digits queued an exponent that appears nowhere in the file
// and wrote its result to results.txt under that exponent. Consuming the
// phantom was worse -- the truncated head went back without the newline it
// never had, gluing the next real entry onto the end of a comment and
// dropping it from the queue with nothing said. Both loops share this, so
// their line numbering and what consume copies through cannot disagree.
bool readRawLine(FILE* f, string& raw) {
  raw.clear();
  char buf[1024];
  while (fgets(buf, sizeof(buf), f)) {
    raw += buf;
    if (!raw.empty() && raw.back() == '\n') { return true; }
  }
  return !raw.empty();   // last line, no trailing newline: still a line
}

string stripEol(const string& line) {
  string raw = line;
  while (!raw.empty() && (raw.back() == '\n' || raw.back() == '\r')) { raw.pop_back(); }
  return raw;
}

// ---- Pfactor=/Pminus1= assignment-line parsing -----------------------------
//
// Ground truth verified against Prime95's own C parser (primesearch/Prime95,
// commonc.c, parseWorkToDoLine) rather than assumed -- both keywords, and the
// optional assignment-ID prefix, follow that file's exact field order and
// positional-optional-field quirks. AutoPrimeNet writes this same shape.

// A field is one comma-separated token, EXCEPT that a comma inside a "..."
// quoted span (the known-factors list) does not split -- that quoted field
// is one token with its quotes still attached, unwrapped separately below.
vector<string> splitTopLevel(const string& s) {
  vector<string> out;
  string cur;
  bool inQuotes = false;
  for (char c : s) {
    if (c == '"') { inQuotes = !inQuotes; cur += c; }
    else if (c == ',' && !inQuotes) { out.push_back(cur); cur.clear(); }
    else { cur += c; }
  }
  out.push_back(cur);
  return out;
}

bool parseDoubleField(const string& s, double& out) {
  if (s.empty()) { return false; }
  char* end = nullptr;
  out = strtod(s.c_str(), &end);
  return end == s.c_str() + s.size();
}

bool isQuoted(const string& s) { return !s.empty() && s[0] == '"'; }

// "12345,67890" (quotes included, as splitTopLevel leaves them) -> the two
// factor strings, trimmed, validated as decimal integers that actually
// divide M_p.
bool parseKnownFactors(const string& field, u32 exponent, vector<string>& out, string& what) {
  if (field.size() < 2 || field.back() != '"') { what = "unterminated known-factors quote"; return false; }
  const string inner = field.substr(1, field.size() - 2);
  size_t pos = 0;
  while (pos <= inner.size()) {
    const size_t comma = inner.find(',', pos);
    const string one = trim(inner.substr(pos, comma == string::npos ? string::npos : comma - pos));
    if (one.empty() || one.find_first_not_of("0123456789") != string::npos) {
      what = "known-factors entry '" + one + "' is not a decimal integer";
      return false;
    }
    // Being made of digits is not enough. This list is echoed verbatim into
    // results.txt as "known-factors", where it is a CLAIM about M_p that
    // PrimeNet reads, and nothing downstream would notice a typo: dividing it
    // out of what a gcd finds (PM1.cpp's withoutKnownFactors) would just find
    // nothing to divide. 2^p == 1 (mod f) is exactly "f divides 2^p - 1"; it
    // costs microseconds, and it is the same test PM1.cpp's describe() already
    // applies to every factor this program reports on its own account.
    Nat f;
    if (!fromDecimal(one, f) || f < Nat(3) || !powMod(Nat(2), Nat(exponent), f).isOne()) {
      what = "known factor " + one + " does not divide M" + to_string(exponent);
      return false;
    }
    out.push_back(one);
    if (comma == string::npos) { break; }
    pos = comma + 1;
  }
  return !out.empty();
}

// Strips a leading assignment ID (immediately followed by ',') from `value`
// if present -- generic to ANY worktodo keyword in Prime95, not specific to
// Pfactor=/Pminus1=. The 32-hex-char form is ported from commonc.c's own loop.
//
// Two more spellings mean "no assignment ID", and both come from AutoPrimeNet
// rather than from Prime95. Its own worktodo regexes accept the field as
//
//     (?:([0-9A-F]{32}|[Nn]/[Aa]|0),)?
//
// and `output_assignment` WRITES "N/A" whenever registering the assignment
// with PrimeNet failed:
//
//     if assignment.uid:      temp.append(assignment.uid)
//     elif assignment.ra_failed:  temp.append("N/A")
//
// That is the normal case for a Pplus1= line, because PrimeNet has no work
// type for P+1 at all, so there is nothing to register. Refusing "N/A" meant
// refusing a queue AutoPrimeNet had just written -- the whole run would stop
// on `malformed k,b,n,c`, naming the wrong field, for a line that is correct.
//
// Neither spelling is an ID, so both return "" and nothing is echoed into
// results.txt: an aid of "N/A" would be a claim about an assignment that
// does not exist.
string stripAid(string& value) {
  // "N/A" in any case, and a bare "0", both meaning "no assignment ID".
  auto skipPlaceholder = [&value](const char* lit, size_t n) {
    if (value.size() <= n || value[n] != ',') { return false; }
    for (size_t j = 0; j < n; ++j) {
      if (toupper((unsigned char) value[j]) != toupper((unsigned char) lit[j])) { return false; }
    }
    value = value.substr(n + 1);
    return true;
  };
  if (skipPlaceholder("N/A", 3) || skipPlaceholder("0", 1)) { return ""; }

  size_t i = 0;
  for (; i < value.size(); ++i) {
    const char c = value[i];
    const bool hex = (c >= '0' && c <= '9')
                   || (toupper((unsigned char) c) >= 'A' && toupper((unsigned char) c) <= 'F');
    if (!hex) { break; }
    if (i == 31) {
      if (value.size() > 32 && value[32] == ',') {
        const string aid = value.substr(0, 32);
        value = value.substr(33);
        return aid;
      }
      break;
    }
  }
  return "";
}

// value is everything after "PFACTOR=" or "PMINUS1=", with any AID already
// stripped. Parses the shared k,b,n,c prefix both keywords require, validates
// it describes a Mersenne number (this program factors nothing else), and
// returns the remaining fields for the caller's keyword-specific tail.
// A plain decimal integer, for the fields where strtod's flexibility is a
// hazard rather than a convenience. Before 1.9.1 every numeric field went
// through strtod, which accepts far more than the format specifies:
// "1000099.7" rounded to a DIFFERENT exponent (M1000100) and ran, "0x10"
// became M16, "1e9" became M1000000000, and "nan" defeated every range check
// (NaN compares false against everything) to arrive as M0. Underscores are
// tolerated as digit separators, matching config.txt's own convention;
// nothing else is. Prime95 and AutoPrimeNet always write plain integers here,
// so this is stricter without being incompatible.
bool parseExactU64(const string& s, u64& out) {
  string d;
  for (char c : s) { if (c != '_') { d += c; } }
  if (d.empty() || d.find_first_not_of("0123456789") != string::npos) { return false; }
  u64 v = 0;
  for (char c : d) {
    const u64 digit = u64(c - '0');
    if (v > (~0ull - digit) / 10) { return false; }   // would overflow u64
    v = v * 10 + digit;
  }
  out = v;
  return true;
}

// M_p is only a GIMPS candidate for prime p, and config.txt has always said
// so -- but nothing enforced it until 1.9.1, so a typo'd composite exponent
// ran to completion. That is not merely wasted time: for composite p every
// d | p contributes an algebraic factor 2^d - 1 of 2^p - 1, so such a run can
// "find" a factor and write it to results.txt as though it were a discovery.
// Trial division is instant at u32 range (at most ~65536 steps).
bool isPrimeExponent(u64 n) {
  if (n < 2) { return false; }
  if (n % 2 == 0) { return n == 2; }
  for (u64 d = 3; d * d <= n; d += 2) {
    if (n % d == 0) { return false; }
  }
  return true;
}

// Shared by both entry shapes: the exponent must be a plain integer, in range,
// and prime. `what` is the raw token, quoted back in every message so a bad
// line names itself.
bool validateExponent(const string& what, u32 lineNo, u64 n, u32& exponent, string& err) {
  const string where = "worktodo.txt line " + to_string(lineNo) + ": exponent " + what;
  if (n < 3) { err = where + " is too small"; return false; }
  if (n > 4294967295ull) {
    err = where + " is above this program's limit of 4294967295";
    return false;
  }
  if (!isPrimeExponent(n)) {
    err = where + " is not prime (M_p = 2^p - 1 is only a candidate for prime p)";
    return false;
  }
  exponent = u32(n);
  return true;
}

bool parseKbnc(const vector<string>& f, u32 lineNo, u32& exponent, string& err) {
  if (f.size() < 4) {
    err = "worktodo.txt line " + to_string(lineNo) + ": expected k,b,n,c fields";
    return false;
  }
  // k, b and c stay on the strtod path -- they are compared against exact
  // constants below, so a surprising parse is rejected rather than acted on.
  // n does NOT: it is the one field whose value is used rather than checked,
  // so it gets the strict integer parse. See parseExactU64.
  double k = 0, b = 0, c = 0;
  u64 n = 0;
  if (!parseDoubleField(f[0], k) || !parseDoubleField(f[1], b)
      || !parseDoubleField(f[3], c)) {
    err = "worktodo.txt line " + to_string(lineNo) + ": malformed k,b,n,c";
    return false;
  }
  if (!parseExactU64(f[2], n)) {
    err = "worktodo.txt line " + to_string(lineNo) + ": exponent " + f[2]
        + " is not a plain decimal integer";
    return false;
  }
  // Written as a range test, not "b + 0.5 != 2": u64(b + 0.5) accepted
  // anything in [1.5, 2.5) as base 2, and NaN reached the cast at all.
  if (k != 1.0 || !(b >= 2.0 && b <= 2.0) || c != -1.0) {
    err = "worktodo.txt line " + to_string(lineNo) + ": k=" + f[0] + " b=" + f[1]
        + " c=" + f[3] + " is not a Mersenne number (this program only factors M_p = 2^p - 1)";
    return false;
  }
  return validateExponent(f[2], lineNo, n, exponent, err);
}

bool parsePfactor(string value, u32 lineNo, WorktodoEntry& out, string& err) {
  out.aid = stripAid(value);
  const vector<string> f = splitTopLevel(value);
  if (!parseKbnc(f, lineNo, out.exponent, err)) { return false; }
  // New style only (k,b,n,c,how_far_factored,tests_saved[,"known_factors"]) --
  // the pre-k,b,n,c old style predates AutoPrimeNet and PrimeNet's own API by
  // years and is not something it emits.
  if (f.size() < 6) {
    err = "worktodo.txt line " + to_string(lineNo)
        + ": Pfactor= needs k,b,n,c,how_far_factored,tests_saved";
    return false;
  }
  // A P-1 assignment: only P-1 runs, whatever config.txt's `method` says.
  // See Worktodo.h.
  out.method = WorktodoEntry::PM1_ONLY;
  double howFar = 0, testsSaved = 0;
  if (!parseDoubleField(f[4], howFar) || !parseDoubleField(f[5], testsSaved)) {
    err = "worktodo.txt line " + to_string(lineNo) + ": malformed how_far_factored/tests_saved";
    return false;
  }
  // Positive form, so NaN is refused rather than compared away: "howFar < 1"
  // and "howFar > 127" are BOTH false for NaN, which let it through to
  // u32(floor(NaN)) and a trial-factoring depth of nothing in particular.
  // 1.9.1 rewrote the exponent and B1/B2 tests this way and missed this one;
  // the acceptance matrix found it.
  if (!(howFar >= 1 && howFar <= 127)) {
    err = "worktodo.txt line " + to_string(lineNo)
        + ": how_far_factored " + f[4] + " must be 1..127 bits";
    return false;
  }
  out.hasFactoredTo = true;
  out.factoredTo = u32(floor(howFar));
  // Validated only since it began driving the bounds: tests_saved is the same
  // coefficient as config.txt's `bias` (see Config.h), so an unchecked value
  // here would be an unchecked multiplier on the cost of a failed run.
  // Positive-form test, so NaN is refused rather than compared away. Prime95
  // clamps at 100 rather than refusing; this program refuses, as it does for
  // every other out-of-range field on the line.
  if (!(testsSaved >= 0 && testsSaved <= 100)) {
    err = "worktodo.txt line " + to_string(lineNo) + ": tests_saved " + f[5]
        + " must be 0..100";
    return false;
  }
  out.testsSaved = testsSaved;
  if (f.size() > 6) {
    if (!isQuoted(f[6])) {
      err = "worktodo.txt line " + to_string(lineNo) + ": expected \"known_factors\" after tests_saved";
      return false;
    }
    string what;
    if (!parseKnownFactors(f[6], out.exponent, out.knownFactors, what)) {
      err = "worktodo.txt line " + to_string(lineNo) + ": " + what;
      return false;
    }
  }
  return true;
}

// Fields 4 and 5, the B1/B2 pair Pminus1= and Pplus1= share, validated
// identically for both. k,b,n,c has already been consumed by parseKbnc.
bool parseAssignedBounds(const vector<string>& f, u32 lineNo, const char* keyword,
                         WorktodoEntry& out, string& err) {
  const string where = "worktodo.txt line " + to_string(lineNo) + ": ";
  // B2 is REQUIRED, as it is in Prime95: its reader does
  //     if ((q = strchr (q+1, ',')) == NULL) goto illegal_line;
  // before reading B2, so a line that stops after B1 is not a Prime95 line at
  // all. Write 0 instead -- Prime95 clamps B2 up to B1
  //     if (pm1data.C < pm1data.B) pm1data.C = pm1data.B;
  // and then gates every stage-2 field on C > B, so B2 = 0, B2 = B1 and any
  // B2 below B1 all mean "stage 1 alone" there, and mean it here too. The
  // line's B2 decides either way, whatever config.txt's `stages` says (see
  // applyEntry): a line naming B1 alone has asked for stage 1 alone, and one
  // with B2 above B1 has asked for a stage 2.
  if (f.size() < 6) {
    err = where + keyword + " needs k,b,n,c,B1,B2 (B2 = 0 for stage 1 only)";
    return false;
  }
  double b1 = 0, b2 = 0;
  // An UPPER bound as well, and not only to keep out absurd values: "b1 >= 2"
  // alone admits +inf, which reaches u64(inf + 0.5) and is undefined. The
  // positive form was added to refuse NaN and does; infinity satisfies every
  // >= test there is, so it needed the other end. B2 was already safe because
  // it has the machine-word cap; B1 had nothing above it at all.
  if (!parseDoubleField(f[4], b1) || !(b1 >= 2 && b1 <= STAGE2_B2_MAX)) {
    err = where + "B1 " + f[4] + " must be 2.."
        + to_string(u64(STAGE2_B2_MAX));
    return false;
  }
  {
    // !(b2 >= 0) rather than b2 < 0, so NaN is refused rather than sliding
    // through as it once did: NaN compares false against everything.
    if (!parseDoubleField(f[5], b2) || !(b2 >= 0)) {
      err = where + "malformed B2";
      return false;
    }
    // The cap applies to a B2 that will actually be walked. Stage 2 forms
    // (m*D)^2 as a machine word, and chooseBounds discards every candidate
    // above the cap -- which used to leave its candidate list empty and hand
    // back B1 = 0, a run that did no stage 1 at all and reported "no factor".
    if (!(b2 <= STAGE2_B2_MAX)) {
      err = where + "B2 " + f[5] + " is above this program's limit of "
          + to_string(u64(STAGE2_B2_MAX))
          + " (stage 2's setup exponents must fit a machine word)";
      return false;
    }
  }

  out.assignedB1 = u64(b1 + 0.5);
  // B2 == B1 is this program's spelling of "no stage 2", the same one
  // chooseBounds and writeResultJson already read: bounds with b2 == b1 give
  // runStage2 == false, and results.txt omits "b2" exactly as Prime95 does
  // for a stage-1-only result.
  const u64 rawB2 = u64(b2 + 0.5);
  out.assignedB2 = rawB2 > out.assignedB1 ? rawB2 : out.assignedB1;
  out.hasAssignedBounds = true;

  // Only a line that actually asks for stage 2 has to clear stage 2's floor.
  // Stage 2's pairing needs every prime it walks to exceed w*D/2, and with the
  // smallest shape available -- D = 210, w = 1 -- that floor is 105. An
  // assigned B1 under it is not a small stage 2 but an impossible one:
  // buildStage2Plan throws, and only once stage 1 has already run to
  // completion, leaving the entry queued to fail the same way on every
  // restart. A stage-1-only line has no such constraint, so B1 = 10 is a
  // perfectly good (if tiny) job when no stage 2 follows it.
  if (out.assignedB2 > out.assignedB1 && out.assignedB1 < STAGE2_MIN_B1) {
    err = where + "B1 " + f[4] + " is below " + to_string(STAGE2_MIN_B1)
        + ", the smallest B1 stage 2 can pair against"
          " (set B2 to 0 to run stage 1 alone at this B1)";
    return false;
  }
  return true;
}

// The known-factors quote, when the positional walk has reached it. Shared
// tail of Pminus1= and Pplus1=.
bool parseTrailingKnownFactors(const vector<string>& f, size_t cursor, u32 lineNo,
                               WorktodoEntry& out, string& err) {
  if (cursor >= f.size()) { return true; }
  if (!isQuoted(f[cursor])) {
    err = "worktodo.txt line " + to_string(lineNo) + ": unexpected extra field '" + f[cursor] + "'";
    return false;
  }
  string what;
  if (!parseKnownFactors(f[cursor], out.exponent, out.knownFactors, what)) {
    err = "worktodo.txt line " + to_string(lineNo) + ": " + what;
    return false;
  }
  // The known-factors quote is the LAST field there is. Anything after it was
  // silently ignored until the acceptance matrix asked what happened to it --
  // and a field nobody reads is a field somebody meant.
  if (cursor + 1 < f.size()) {
    err = "worktodo.txt line " + to_string(lineNo) + ": unexpected field '"
        + f[cursor + 1] + "' after the known-factors list";
    return false;
  }
  return true;
}

bool parsePminus1(string value, u32 lineNo, WorktodoEntry& out, string& err) {
  out.aid = stripAid(value);
  const vector<string> f = splitTopLevel(value);
  if (!parseKbnc(f, lineNo, out.exponent, err)) { return false; }
  if (!parseAssignedBounds(f, lineNo, "Pminus1=", out, err)) { return false; }
  // The keyword names the method, so only that method runs. See Worktodo.h.
  out.method = WorktodoEntry::PM1_ONLY;

  // The optional tail (sieve_depth, B2_start, known_factors) is POSITIONAL,
  // not tagged -- each of the first two slots is consumed whether or not its
  // value passes its own sanity check, which is what lets Prime95 (and this
  // parser) tell "this is a number" from "this is the known-factors quote"
  // apart. Ported verbatim, including sieve_depth's own >300-is-discarded
  // rule -- that is not a bug, it is how a real line disambiguates a TF-depth
  // field from a B2_start field without either being tagged.
  size_t cursor = 6;
  if (cursor < f.size() && !isQuoted(f[cursor])) {
    double sieve = 0;
    if (parseDoubleField(f[cursor], sieve) && sieve >= 1 && sieve <= 127) {
      out.hasFactoredTo = true;
      out.factoredTo = u32(floor(sieve));
    }
    ++cursor;
  }
  if (cursor < f.size() && !isQuoted(f[cursor])) {
    double start = 0;
    if (parseDoubleField(f[cursor], start) && start > double(out.assignedB1)) {
      out.b2Start = u64(start + 0.5);
    }
    ++cursor;
  }
  return parseTrailingKnownFactors(f, cursor, lineNo, out, err);
}

// Pplus1=[aid,]k,b,n,c,B1,B2,nth_run[,how_far_factored][,"known_factors"]
// -- Prime95's own shape again, with nth_run REQUIRED where Pminus1='s whole
// tail is optional. See Worktodo.h's pp1NthRun for how nth_run is read here.
bool parsePplus1(string value, u32 lineNo, WorktodoEntry& out, string& err) {
  out.aid = stripAid(value);
  const vector<string> f = splitTopLevel(value);
  if (!parseKbnc(f, lineNo, out.exponent, err)) { return false; }
  if (!parseAssignedBounds(f, lineNo, "Pplus1=", out, err)) { return false; }
  out.method = WorktodoEntry::PP1_ONLY;

  // nth_run is positional and sits after B2, which parseAssignedBounds has
  // already required -- B2 = 0 says "no stage 2", as on a Pminus1= line.
  if (f.size() < 7) {
    err = "worktodo.txt line " + to_string(lineNo) + ": Pplus1= needs k,b,n,c,B1,B2,nth_run"
        + " (B2 = 0 for stage 1 only)";
    return false;
  }
  // 1, 2 and 3 exhaust the distinct behaviours: 2/7, 6/5, and a random start.
  // Prime95 accepts higher numbers, each drawing another random pair, but this
  // program DERIVES its random start from (exponent, run) so that a resumed run
  // recomputes it -- and a derived start makes run 4 no more independent of
  // run 3 than a second roll of a fixed die. Refusing them says so, rather than
  // quietly accepting a line whose extra runs would add nothing.
  u64 nth = 0;
  if (!parseExactU64(f[6], nth) || nth < 1 || nth > 3) {
    err = "worktodo.txt line " + to_string(lineNo) + ": nth_run " + f[6]
        + " must be 1, 2 or 3 (2/7, 6/5, or a random start)";
    return false;
  }
  out.pp1NthRun = u32(nth);

  size_t cursor = 7;
  if (cursor < f.size() && !isQuoted(f[cursor])) {
    double sieve = 0;
    if (parseDoubleField(f[cursor], sieve) && sieve >= 1 && sieve <= 127) {
      out.hasFactoredTo = true;
      out.factoredTo = u32(floor(sieve));
    }
    ++cursor;
  }
  return parseTrailingKnownFactors(f, cursor, lineNo, out, err);
}

// Parses one non-empty, non-comment worktodo.txt line: either a bare
// exponent (this program's own shorthand) or a Pfactor=/Pminus1= assignment
// line (AutoPrimeNet's/Prime95's own format). Shared by loadWorktodo and
// consumeWorktodoEntry's re-validation guard, so the two can never drift.
bool parseWorktodoLine(const string& t, u32 lineNo, WorktodoEntry& out, string& err) {
  out = WorktodoEntry{};
  out.lineNo = lineNo;

  const size_t eq = t.find('=');
  if (eq == string::npos) {
    u64 n = 0;
    if (!parseExactU64(t, n)) {
      err = "worktodo.txt line " + to_string(lineNo) + ": '" + t
          + "' is not a plain decimal integer";
      return false;
    }
    return validateExponent(t, lineNo, n, out.exponent, err);
  }

  const string key = lower(trim(t.substr(0, eq)));
  const string value = trim(t.substr(eq + 1));
  if (key == "pfactor") { return parsePfactor(value, lineNo, out, err); }
  if (key == "pminus1") { return parsePminus1(value, lineNo, out, err); }
  if (key == "pplus1")  { return parsePplus1(value, lineNo, out, err); }
  err = "worktodo.txt line " + to_string(lineNo) + ": keyword '" + key
      + "' is not supported -- this program only factors (use Pfactor= or Pminus1=)";
  return false;
}

} // namespace

namespace {

bool loadLocked(const string& path, vector<WorktodoEntry>& out, string& err) {
  out.clear();
  FILE* f = fopen(path.c_str(), "r");
  if (!f) { return true; }   // no file yet == empty queue, not an error

  string raw;
  u32 lineNo = 0;
  while (readRawLine(f, raw)) {
    ++lineNo;
    const string t = trim(stripEol(raw));
    if (t.empty() || t[0] == '#') { continue; }

    WorktodoEntry entry;
    if (!parseWorktodoLine(t, lineNo, entry, err)) {
      fclose(f);
      return false;
    }
    entry.line = t;
    out.push_back(entry);
  }
  fclose(f);
  return true;
}

// For both public functions: false when the wait for the lock ended without
// it -- Ctrl-C, or a self-test's time limit.
bool lockOrExplain(const FileLock& lock, string& err, bool* interrupted) {
  if (lock.state() == FileLock::State::Interrupted) {
    err = "interrupted while waiting for " + lock.lockPath();
    if (interrupted) { *interrupted = true; }
    return false;
  }
  if (lock.state() == FileLock::State::TimedOut) {
    err = "timed out waiting for " + lock.lockPath();
    return false;
  }
  return true;                 // Held, or Unlocked (carrying on without it)
}

} // namespace

bool loadWorktodo(const string& path, vector<WorktodoEntry>& out, string& err,
                  bool* interrupted) {
  if (interrupted) { *interrupted = false; }
  FileLock lock(path);
  if (!lockOrExplain(lock, err, interrupted)) { out.clear(); return false; }
  return loadLocked(path, out, err);
}

ResolvedBounds resolveBounds(const WorktodoEntry& entry, u64 configuredB1, u64 configuredB2) {
  if (entry.hasAssignedBounds) { return {entry.assignedB1, entry.assignedB2}; }
  return {configuredB1, configuredB2};
}

void applyEntry(Config& cfg, const Config& configured, const WorktodoEntry& e) {
  cfg.exponent = e.exponent;

  // The line first, config second, DEFAULT_FACTORED_TO last. factored_to used
  // to invert the first two, on the reasoning that an explicit value was a
  // deliberate statement -- but it is ONE number applied to a whole queue of
  // different exponents, and how_far_factored is per-exponent and current.
  cfg.factoredTo = e.hasFactoredTo        ? e.factoredTo
                  : configured.factoredTo ? configured.factoredTo
                                          : DEFAULT_FACTORED_TO;

  // The keyword names the method, and then only that one runs. A Pplus1=
  // line also names its one run: one line, one run, one result. nth_run means
  // what it means in Prime95 -- 1 is 2/7, 2 is 6/5, 3 a random pair.
  cfg.doPM1 = configured.doPM1;
  cfg.doPP1 = configured.doPP1;
  cfg.pp1Runs = configured.pp1Runs;
  if (e.method == WorktodoEntry::PM1_ONLY) {
    cfg.doPM1 = true;
    cfg.doPP1 = false;
  } else if (e.method == WorktodoEntry::PP1_ONLY) {
    cfg.doPM1 = false;
    cfg.doPP1 = true;
    if (e.pp1NthRun) { cfg.pp1Runs = {e.pp1NthRun}; }
  }

  const ResolvedBounds rb = resolveBounds(e, configured.b1, configured.b2);
  cfg.b1 = rb.b1;
  cfg.b2 = rb.b2;
  // A line with its own B1/B2 has said whether it wants a stage 2: B2 above
  // B1 asks for one, B2 == B1 does not. STAGE2_AUTO runs exactly that -- with
  // both bounds pinned, chooseBounds and choosePP1Bounds have one candidate,
  // the line's own -- so neither `stages = 1` nor `stages = both` can overrule
  // it. Until 1.9.11, `stages = 1` dropped the stage 2 of a line whose B2 was
  // above its B1.
  cfg.stage2Mode = e.hasAssignedBounds ? STAGE2_AUTO : configured.stage2Mode;

  cfg.aid = e.aid;
  cfg.knownFactors = e.knownFactors;
  cfg.testsSaved = e.testsSaved;
  // tests_saved and bias are the same coefficient -- "how many primality
  // tests a factor would save" (Config.h). PrimeNet knows whether THIS
  // exponent still needs two tests or one; config.txt holds a standing
  // preference. tests_saved == 0 is Prime95's "P-1 already done", not a low
  // value to honour, so it leaves the configured bias in place.
  cfg.bias = e.testsSaved > 0 ? e.testsSaved : configured.bias;
  cfg.b2StartIgnored = e.b2Start != 0;
  cfg.ignoredB2Start = e.b2Start;
}

namespace {

// Whether t, the trimmed text of physical line lineNo, is still `entry` --
// the file may have been hand-edited since it was loaded, or the line
// reissued by AutoPrimeNet under a new assignment: its own line, the same
// exponent, and the same ID if the entry had one. A line that had no ID and
// has one now still is: AutoPrimeNet registered it with PrimeNet and wrote in
// the ID it got. On true, `now` is the line as it reads. The consume and
// rereadEntryLocked share this, so the line a result takes its ID from is the
// line the consume removes.
bool stillSameEntry(const string& t, u32 lineNo, const WorktodoEntry& entry,
                    WorktodoEntry& now) {
  string perr;
  return lineNo == entry.lineNo && !t.empty() && t[0] != '#'
      && parseWorktodoLine(t, lineNo, now, perr)
      && now.exponent == entry.exponent
      && (entry.aid.empty() || now.aid == entry.aid);
}

bool consumeLocked(const string& path, const WorktodoEntry& entry, string& err,
                   vector<WorktodoEntry>* left) {
  FILE* fi = fopen(path.c_str(), "r");
  if (!fi) { err = "worktodo.txt disappeared"; return false; }

  const string tmp = path + ".tmp";
  FILE* fo = fopen(tmp.c_str(), "w");
  if (!fo) { fclose(fi); err = "cannot open " + tmp; return false; }

  vector<WorktodoEntry> kept;
  string raw;
  u32 lineNo = 0;
  bool removed = false;
  bool ok = true;
  while (readRawLine(fi, raw)) {
    ++lineNo;
    const string t = trim(stripEol(raw));
    // Dropped only if it is still the entry we loaded; on a mismatch the line
    // is copied through unchanged, and the consume fails below.
    WorktodoEntry now;
    if (stillSameEntry(t, lineNo, entry, now)) {
      removed = true;
      continue;
    }
    if (left && !t.empty() && t[0] != '#') {
      WorktodoEntry e;
      string perr;
      if (parseWorktodoLine(t, lineNo - (removed ? 1 : 0), e, perr)) {
        e.line = t;
        kept.push_back(e);
      }
    }
    if (fwrite(raw.data(), 1, raw.size(), fo) != raw.size()) { ok = false; }
  }
  fclose(fi);
  if (fclose(fo) != 0) { ok = false; }

  if (!ok || !removed) {
    remove(tmp.c_str());
    err = !ok ? "write failed"
              : "worktodo.txt changed since it was read -- exponent "
                + to_string(entry.exponent) + " was not removed";
    return false;
  }

  // filesystem::rename replaces the existing file. When it fails anyway it is
  // a sharing violation -- a program holding worktodo.txt open without delete
  // sharing, as AutoPrimeNet's status display does while it reads it without
  // the lock -- which clears in moments. Never delete worktodo.txt to make
  // room: until the rename landed there would be no queue at all.
  std::error_code ec;
  for (Timer t;;) {
    filesystem::rename(tmp, path, ec);
    if (!ec || t.at() >= 5.0) { break; }
    Timer::usleep(50'000);
  }
  if (ec) { remove(tmp.c_str()); err = "rename failed: " + ec.message(); return false; }
  if (left) { *left = std::move(kept); }
  return true;
}

} // namespace

bool consumeWorktodoEntry(const string& path, const WorktodoEntry& entry, string& err,
                          bool* interrupted, const FileLock* alreadyHeld,
                          vector<WorktodoEntry>* left) {
  if (interrupted) { *interrupted = false; }
  if (alreadyHeld && alreadyHeld->held() && alreadyHeld->lockPath() == path + ".lck") {
    return consumeLocked(path, entry, err, left);
  }
  FileLock lock(path);
  if (!lockOrExplain(lock, err, interrupted)) { return false; }
  return consumeLocked(path, entry, err, left);
}

std::optional<WorktodoEntry> rereadEntryLocked(const string& path, const WorktodoEntry& entry) {
  FILE* f = fopen(path.c_str(), "r");
  if (!f) { return std::nullopt; }
  std::optional<WorktodoEntry> out;
  string raw;
  for (u32 lineNo = 1; readRawLine(f, raw); ++lineNo) {
    if (lineNo < entry.lineNo) { continue; }
    WorktodoEntry now;
    const string t = trim(stripEol(raw));
    if (stillSameEntry(t, lineNo, entry, now)) {
      now.line = t;
      out = now;
    }
    break;
  }
  fclose(f);
  return out;
}

// ---- runs already reported for an unfinished entry (see Worktodo.h) --------

namespace {

bool sameAid(const string& a, const string& b) {
  if (a.size() != b.size()) { return false; }
  for (size_t i = 0; i < a.size(); ++i) {
    if (toupper((unsigned char) a[i]) != toupper((unsigned char) b[i])) { return false; }
  }
  return true;
}

string runKey(const string& run, u64 b1, u64 b2) {
  return run + ' ' + to_string(b1) + ' ' + to_string(b2);
}

struct ReportedLine {
  u32 exponent = 0;
  string aid;               // "" == none
  string run;
  u64 b1 = 0, b2 = 0;
  bool factor = false;
};

// False for a comment, a blank line, or a damaged one -- a crash in the middle
// of an append leaves at most one, and it is simply not a record.
bool parseReported(const string& raw, ReportedLine& out) {
  const string t = trim(stripEol(raw));
  if (t.empty() || t[0] == '#') { return false; }
  char aid[64], run[32], outcome[8], extra[8];
  unsigned long long b1 = 0, b2 = 0;
  u32 exponent = 0;
  if (sscanf(t.c_str(), "%u %63s %31s %llu %llu %7s %7s", &exponent, aid, run, &b1, &b2,
             outcome, extra) != 6) {
    return false;
  }
  const string o = outcome;
  if (!exponent || (o != "F" && o != "NF")) { return false; }
  out.exponent = exponent;
  out.aid = string(aid) == "-" ? "" : aid;
  out.run = run;
  out.b1 = b1;
  out.b2 = b2;
  out.factor = o == "F";
  return true;
}

const char* REPORTED_HEADER =
    "# Mp_p-1_gpu: runs whose result is already in the results file, for queue\n"
    "# entries that are not finished yet. A restart skips them rather than redo\n"
    "# and report them twice; a line goes when its entry leaves the queue.\n"
    "# exponent  assignment-ID  run  B1  B2  F(actor)/NF\n";

// Replaces path with content, or deletes it when content is empty. Retried for
// a few seconds like consumeLocked's rename: a sharing violation clears soon.
bool replaceOrRemove(const string& path, const string& content) {
  std::error_code ec;
  if (content.empty()) {
    for (Timer t;;) {
      filesystem::remove(path, ec);
      if (!ec || t.at() >= 5.0) { break; }
      Timer::usleep(50'000);
    }
    return !ec;
  }
  const string tmp = path + ".tmp";
  FILE* f = fopen(tmp.c_str(), "w");
  if (!f) { return false; }
  bool ok = fputs(REPORTED_HEADER, f) >= 0 && fputs(content.c_str(), f) >= 0;
  if (fclose(f) != 0) { ok = false; }
  if (!ok) { remove(tmp.c_str()); return false; }
  for (Timer t;;) {
    filesystem::rename(tmp, path, ec);
    if (!ec || t.at() >= 5.0) { break; }
    Timer::usleep(50'000);
  }
  if (ec) { remove(tmp.c_str()); }
  return !ec;
}

} // namespace

string reportedPath(const string& worktodoFile) { return worktodoFile + ".reported"; }

ReportedRuns::ReportedRuns(string path_, u32 exponent_, string aid_)
    : path(std::move(path_)), exponent(exponent_), aid(std::move(aid_)) {
  FILE* f = fopen(path.c_str(), "r");
  if (!f) { return; }        // nothing reported yet
  string raw;
  while (readRawLine(f, raw)) {
    ReportedLine r;
    if (parseReported(raw, r) && r.exponent == exponent && sameAid(r.aid, aid)) {
      done[runKey(r.run, r.b1, r.b2)] = r.factor;
    }
  }
  fclose(f);
}

std::optional<bool> ReportedRuns::find(const string& run, u64 b1, u64 b2) const {
  const auto it = done.find(runKey(run, b1, b2));
  if (it == done.end()) { return std::nullopt; }
  return it->second;
}

bool ReportedRuns::add(const string& run, u64 b1, u64 b2, bool factor) {
  done[runKey(run, b1, b2)] = factor;
  std::error_code ec;
  const bool fresh = !filesystem::exists(path, ec);
  FILE* f = fopen(path.c_str(), "a");
  bool ok = f != nullptr;
  if (f) {
    if (fresh) { fputs(REPORTED_HEADER, f); }
    fprintf(f, "%u %s %s %llu %llu %s\n", exponent, aid.empty() ? "-" : aid.c_str(),
            run.c_str(), (unsigned long long) b1, (unsigned long long) b2, factor ? "F" : "NF");
    ok = !ferror(f);
    if (fclose(f) != 0) { ok = false; }
  }
  if (!ok) {
    incomplete = true;
    log("  WARNING: could not record in %s that %s of M%u is reported --\n"
        "  if this entry is restarted before it finishes, that result is sent again\n",
        path.c_str(), run.c_str(), exponent);
  }
  return ok;
}

void forgetReported(const string& path, u32 exponent, const string& aid,
                    const vector<WorktodoEntry>& left) {
  FILE* f = fopen(path.c_str(), "r");
  if (!f) { return; }
  string keep, raw;
  bool changed = false;
  while (readRawLine(f, raw)) {
    ReportedLine r;
    if (!parseReported(raw, r)) {
      const string t = trim(stripEol(raw));
      if (!t.empty() && t[0] != '#') { changed = true; }   // a damaged line goes too
      continue;
    }
    bool live = !(r.exponent == exponent && sameAid(r.aid, aid));
    if (live) {
      live = std::any_of(left.begin(), left.end(), [&r](const WorktodoEntry& e) {
        return e.exponent == r.exponent && sameAid(e.aid, r.aid);
      });
    }
    if (live) {
      keep += trim(stripEol(raw)) + "\n";
    } else {
      changed = true;
    }
  }
  fclose(f);
  if (!changed) { return; }
  if (!replaceOrRemove(path, keep)) {
    log("  WARNING: could not update %s; what is left there can only skip work\n"
        "  already in the results file\n", path.c_str());
  }
}

namespace {

// "cannot collide with a real worktodo.txt" -- same reasoning as the
// checkpoint round-trip self-test's choice of exponent 1.
const char* TEST_FILE = "selftest-worktodo.txt";

bool writeRaw(const string& path, const string& content) {
  FILE* f = fopen(path.c_str(), "wb");
  if (!f) { return false; }
  const bool ok = fwrite(content.data(), 1, content.size(), f) == content.size();
  fclose(f);
  return ok;
}

} // namespace

int runWorktodoTests() {
  printf("worktodo self-test\n");
  int fails = 0;
  filesystem::remove(TEST_FILE);
  filesystem::remove(string(TEST_FILE) + ".tmp");

  printf("\n  A. round-trip parse: entries, comments, blank lines, order\n");
  {
    writeRaw(TEST_FILE,
             "# leading comment\n"
             "786613\n"
             "\n"
             "   # indented comment\n"
             "7873417\n"
             "28733813\n");
    vector<WorktodoEntry> out;
    string err;
    const bool ok = loadWorktodo(TEST_FILE, out, err);
    const bool shapeOk = ok && out.size() == 3
        && out[0].exponent == 786613  && out[0].lineNo == 2
        && out[1].exponent == 7873417 && out[1].lineNo == 5
        && out[2].exponent == 28733813 && out[2].lineNo == 6;
    if (!shapeOk) { ++fails; printf("  FAIL round-trip: got ok=%d size=%zu\n", ok, out.size()); }
    printf("     %s  %zu entries, comments/blanks skipped, line numbers preserved\n",
           shapeOk ? "PASS" : "FAIL", out.size());
  }

  printf("\n  B. consumeWorktodoEntry removes exactly one line\n");
  {
    vector<WorktodoEntry> out;
    string err;
    loadWorktodo(TEST_FILE, out, err);
    const bool consumed = consumeWorktodoEntry(TEST_FILE, out[1], err);   // the 7873417 entry

    vector<WorktodoEntry> after;
    loadWorktodo(TEST_FILE, after, err);
    const bool ok = consumed && after.size() == 2
        && after[0].exponent == 786613 && after[1].exponent == 28733813;
    if (!ok) { ++fails; printf("  FAIL consume: %s\n", err.c_str()); }
    printf("     %s  removed the targeted entry, left the other two in order\n", ok ? "PASS" : "FAIL");
  }

  printf("\n  C. malformed line is a hard error, not a silent skip\n");
  {
    writeRaw(TEST_FILE, "786613\nnot-a-number\n28733813\n");
    vector<WorktodoEntry> out;
    string err;
    const bool ok = loadWorktodo(TEST_FILE, out, err);
    const bool rejected = !ok && err.find("line 2") != string::npos;
    if (!rejected) { ++fails; printf("  FAIL malformed: ok=%d err='%s'\n", ok, err.c_str()); }
    printf("     %s  rejected with '%s'\n", rejected ? "PASS" : "FAIL", err.c_str());
  }

  printf("\n  D. missing file is an empty queue, not an error\n");
  {
    filesystem::remove(TEST_FILE);
    vector<WorktodoEntry> out;
    string err;
    const bool ok = loadWorktodo(TEST_FILE, out, err);
    const bool empty = ok && out.empty();
    if (!empty) { ++fails; printf("  FAIL missing file: ok=%d size=%zu\n", ok, out.size()); }
    printf("     %s  %s\n", empty ? "PASS" : "FAIL", ok ? "empty queue" : err.c_str());
  }

  printf("\n  E. last line without a trailing newline still parses and consumes\n");
  {
    // Deliberately no '\n' after the last entry -- the routine case a text
    // editor produces, and the reason File's throwing line iterator was not
    // reused here (see the comment on stripEol above).
    writeRaw(TEST_FILE, "786613\n28733813");
    vector<WorktodoEntry> out;
    string err;
    const bool loaded = loadWorktodo(TEST_FILE, out, err)
                      && out.size() == 2 && out[1].exponent == 28733813;
    const bool consumed = loaded && consumeWorktodoEntry(TEST_FILE, out[1], err);
    vector<WorktodoEntry> after;
    const bool afterOk = consumed && loadWorktodo(TEST_FILE, after, err)
                       && after.size() == 1 && after[0].exponent == 786613;
    if (!afterOk) { ++fails; printf("  FAIL no-trailing-newline: %s\n", err.c_str()); }
    printf("     %s  parsed and consumed without a trailing newline\n", afterOk ? "PASS" : "FAIL");
  }

  printf("\n  F. Pfactor= round-trip (AID, known-factors, both, neither)\n");
  {
    // The exponent here used to be 86243 -- which is a Mersenne PRIME, so
    // every known-factors fixture written against it was necessarily made
    // up. That was harmless while nothing checked them and wrong the moment
    // something did. M4444091 is composite and these are real factors of it.
    struct Case { const char* line; bool wantAid; bool wantKF; };
    const Case cases[] = {
      {"Pfactor=1,2,4444091,-1,74.5,1.30", false, false},
      {"Pfactor=AABBCCDD00112233445566778899AABB,1,2,4444091,-1,74.5,1.30", true, false},
      {"Pfactor=1,2,4444091,-1,74.5,1.30,\"636358278473\"", false, true},
      {"Pfactor=AABBCCDD00112233445566778899AABB,1,2,4444091,-1,74.5,1.30,\"8888183,319974553\"", true, true},
    };
    bool allOk = true;
    for (const Case& c : cases) {
      writeRaw(TEST_FILE, string(c.line) + "\n");
      vector<WorktodoEntry> out;
      string err;
      const bool ok = loadWorktodo(TEST_FILE, out, err) && out.size() == 1
          && out[0].exponent == 4444091 && out[0].hasFactoredTo && out[0].factoredTo == 74
          && out[0].testsSaved > 1.29 && out[0].testsSaved < 1.31
          && (!c.wantAid || out[0].aid == "AABBCCDD00112233445566778899AABB")
          && (c.wantAid  || out[0].aid.empty())
          && (!c.wantKF  || !out[0].knownFactors.empty())
          && (c.wantKF   || out[0].knownFactors.empty());
      if (!ok) { allOk = false; printf("  FAIL Pfactor case '%s': %s\n", c.line, err.c_str()); }
    }
    if (!allOk) { ++fails; }
    printf("     %s  AID/known-factors present or absent, both parse correctly\n", allOk ? "PASS" : "FAIL");
  }

  printf("\n  G. Pminus1= round-trip (bare, sieve_depth, B2_start, both+known-factors, B2_start<=B1)\n");
  {
    bool allOk = true;

    writeRaw(TEST_FILE, "Pminus1=1,2,4444091,-1,50000,3000000\n");
    { vector<WorktodoEntry> out; string err;
      const bool ok = loadWorktodo(TEST_FILE, out, err) && out.size() == 1
          && out[0].hasAssignedBounds && out[0].assignedB1 == 50000 && out[0].assignedB2 == 3000000
          && !out[0].hasFactoredTo && out[0].b2Start == 0;
      if (!ok) { allOk = false; printf("  FAIL Pminus1 bare: %s\n", err.c_str()); } }

    writeRaw(TEST_FILE, "Pminus1=1,2,4444091,-1,50000,3000000,74.0\n");
    { vector<WorktodoEntry> out; string err;
      const bool ok = loadWorktodo(TEST_FILE, out, err) && out.size() == 1
          && out[0].hasFactoredTo && out[0].factoredTo == 74 && out[0].b2Start == 0;
      if (!ok) { allOk = false; printf("  FAIL Pminus1 sieve_depth only: %s\n", err.c_str()); } }

    // B2_start present with NO preceding sieve_depth -- the field-shift edge
    // case. Prime95's own positional walk means this value lands in the
    // sieve_depth SLOT first; it is > 300 so it is discarded there, then the
    // walk's second slot is never reached (only 7 fields total), so
    // b2Start stays 0. This is upstream's real, if surprising, behavior --
    // an AutoPrimeNet-written line never omits sieve_depth while giving
    // B2_start, so this shape should not occur in practice.
    writeRaw(TEST_FILE, "Pminus1=1,2,4444091,-1,50000,3000000,3100000\n");
    { vector<WorktodoEntry> out; string err;
      const bool ok = loadWorktodo(TEST_FILE, out, err) && out.size() == 1
          && !out[0].hasFactoredTo && out[0].b2Start == 0;
      if (!ok) { allOk = false; printf("  FAIL Pminus1 B2_start-in-sieve-slot: %s\n", err.c_str()); } }

    // Same slot, but a value a real typo could plausibly produce (200, not
    // an astronomical B2_start-shaped number) -- still > 127, still fails
    // sieve_depth, still discarded rather than misread as something else.
    writeRaw(TEST_FILE, "Pminus1=1,2,4444091,-1,50000,3000000,200\n");
    { vector<WorktodoEntry> out; string err;
      const bool ok = loadWorktodo(TEST_FILE, out, err) && out.size() == 1
          && !out[0].hasFactoredTo && out[0].b2Start == 0;
      if (!ok) { allOk = false; printf("  FAIL Pminus1 mid-range value in sieve-slot: %s\n", err.c_str()); } }

    writeRaw(TEST_FILE,
             "Pminus1=AABBCCDD00112233445566778899AABB,1,2,4444091,-1,50000,3000000,74.0,3100000,\"636358278473\"\n");
    { vector<WorktodoEntry> out; string err;
      const bool ok = loadWorktodo(TEST_FILE, out, err) && out.size() == 1
          && out[0].aid == "AABBCCDD00112233445566778899AABB"
          && out[0].hasFactoredTo && out[0].factoredTo == 74
          && out[0].b2Start == 3100000 && out[0].knownFactors.size() == 1
          && out[0].knownFactors[0] == "636358278473";
      if (!ok) { allOk = false; printf("  FAIL Pminus1 full: %s\n", err.c_str()); } }

    writeRaw(TEST_FILE, "Pminus1=1,2,4444091,-1,50000,3000000,74.0,40000\n");
    { vector<WorktodoEntry> out; string err;
      const bool ok = loadWorktodo(TEST_FILE, out, err) && out.size() == 1 && out[0].b2Start == 0;
      if (!ok) { allOk = false; printf("  FAIL Pminus1 B2_start<=B1 discarded: %s\n", err.c_str()); } }

    if (!allOk) { ++fails; }
    printf("     %s  every optional-field shape matches Prime95's own positional walk\n", allOk ? "PASS" : "FAIL");
  }

  printf("\n  H. AID-strip boundary: 32 hex chars strip, 31 do not\n");
  {
    writeRaw(TEST_FILE, "Pminus1=AABBCCDD00112233445566778899AABB,1,2,86243,-1,50000,3000000\n");
    vector<WorktodoEntry> out32; string err;
    const bool ok32 = loadWorktodo(TEST_FILE, out32, err) && out32.size() == 1
        && out32[0].aid == "AABBCCDD00112233445566778899AABB" && out32[0].exponent == 86243;

    // 31 hex chars: the AID-strip loop must NOT fire (needs exactly 32 then
    // a comma) -- this line is then a malformed k,b,n,c (k would swallow
    // the extra digit) and correctly rejected rather than silently
    // misparsed with a truncated AID.
    writeRaw(TEST_FILE, "Pminus1=AABBCCDD00112233445566778899AAB,1,2,86243,-1,50000,3000000\n");
    vector<WorktodoEntry> out31;
    const bool rejected31 = !loadWorktodo(TEST_FILE, out31, err);

    const bool ok = ok32 && rejected31;
    if (!ok) { ++fails; printf("  FAIL AID boundary: ok32=%d rejected31=%d err='%s'\n", ok32, rejected31, err.c_str()); }
    printf("     %s  32 hex chars + comma strips as AID, 31 does not\n", ok ? "PASS" : "FAIL");
  }

  printf("\n  H2. AutoPrimeNet's placeholder AIDs: N/A in any case, and 0\n");
  {
    // AutoPrimeNet writes "N/A" into the AID slot whenever registering the
    // assignment with PrimeNet failed -- the normal case for Pplus1=, since
    // PrimeNet has no work type for P+1 to register. Its own worktodo regexes
    // spell the field  (?:([0-9A-F]{32}|[Nn]/[Aa]|0),)?  so a bare 0 means the
    // same thing. Refusing either meant refusing a queue AutoPrimeNet had just
    // written, and refusing it with "malformed k,b,n,c", which names the wrong
    // field entirely.
    struct Case { const char* line; bool accept; const char* what; };
    static const Case CASES[] = {
      {"Pminus1=N/A,1,2,86243,-1,50000,3000000",  true,  "N/A upper"},
      {"Pminus1=n/a,1,2,86243,-1,50000,3000000",  true,  "n/a lower"},
      {"Pminus1=N/a,1,2,86243,-1,50000,3000000",  true,  "N/a mixed"},
      {"Pplus1=N/A,1,2,86243,-1,50000,3000000,1", true,  "N/A on Pplus1="},
      {"Pfactor=N/A,1,2,86243,-1,70,2",           true,  "N/A on Pfactor="},
      {"Pminus1=0,1,2,86243,-1,50000,3000000",    true,  "bare 0"},
      {"Pminus1=1,2,86243,-1,50000,3000000",      true,  "no AID field at all"},
      // Must still parse as a real AID, not be eaten by the 0 placeholder.
      {"Pminus1=0ABBCCDD00112233445566778899AABB,1,2,86243,-1,50000,3000000", true, "32-hex AID starting 0"},
      // Near misses: neither is a placeholder, so the AID strip must not fire.
      {"Pminus1=N/B,1,2,86243,-1,50000,3000000",  false, "N/B is not a placeholder"},
      {"Pminus1=N/A1,2,86243,-1,50000,3000000",   false, "N/A without its comma"},
    };
    bool allOk = true;
    for (const Case& c : CASES) {
      writeRaw(TEST_FILE, (string(c.line) + "\n").c_str());
      vector<WorktodoEntry> out; string err;
      const bool got = loadWorktodo(TEST_FILE, out, err) && out.size() == 1;
      // A placeholder is NOT an ID: it must leave aid empty, or results.txt
      // would carry "aid":"N/A" -- a claim about an assignment that does not
      // exist. Only the real 32-hex case may set it.
      const bool aidOk = !got || out[0].aid.empty() || out[0].aid.size() == 32;
      if (got != c.accept || !aidOk) {
        allOk = false;
        printf("  FAIL %s: %s (aid='%s') %s\n", c.what,
               got ? "accepted" : "refused", got ? out[0].aid.c_str() : "",
               got ? "" : err.c_str());
      }
    }
    if (!allOk) { ++fails; }
    printf("     %s  N/A (any case) and 0 parse as \"no AID\"; near misses still refused\n",
           allOk ? "PASS" : "FAIL");
  }

  printf("\n  I. rejected shapes: wrong k/b/c, malformed known-factors\n");
  {
    bool allOk = true;
    const char* bad[] = {
      "Pminus1=2,2,86243,-1,50000,3000000",              // k != 1
      "Pminus1=1,3,86243,-1,50000,3000000",               // b != 2
      "Pminus1=1,2,86243,1,50000,3000000",                // c != -1
      "Pfactor=1,2,4444091,-1,74.0,1.3,\"8888183",       // unterminated quote
      "Pfactor=1,2,4444091,-1,74.0,1.3,\"8888183,abc\"",  // non-decimal entry
      "Pfactor=1,2,4444091,-1,74.0,1.3,\"8888183,,319974553\"",  // empty entry between two real ones
    };
    for (const char* line : bad) {
      writeRaw(TEST_FILE, string(line) + "\n");
      vector<WorktodoEntry> out; string err;
      if (loadWorktodo(TEST_FILE, out, err)) { allOk = false; printf("  FAIL accepted bad line '%s'\n", line); }
    }
    if (!allOk) { ++fails; }
    printf("     %s  non-Mersenne k/b/c and malformed known-factors are hard errors\n", allOk ? "PASS" : "FAIL");
  }

  printf("\n  J. unsupported worktodo keyword is a hard error naming it\n");
  {
    writeRaw(TEST_FILE, "PRP=1,2,86243,-1,74,1\n");
    vector<WorktodoEntry> out; string err;
    const bool ok = !loadWorktodo(TEST_FILE, out, err) && err.find("prp") != string::npos;
    if (!ok) { ++fails; printf("  FAIL unsupported keyword: err='%s'\n", err.c_str()); }
    printf("     %s  rejected with '%s'\n", ok ? "PASS" : "FAIL", err.c_str());
  }

  printf("\n  K. mixed file: bare + Pfactor= + Pminus1=, consume removes the right one\n");
  {
    writeRaw(TEST_FILE,
             "786613\n"
             "Pfactor=1,2,7873417,-1,72.0,1.0\n"
             "Pminus1=1,2,28733813,-1,50000,3000000\n");
    vector<WorktodoEntry> out; string err;
    const bool loaded = loadWorktodo(TEST_FILE, out, err) && out.size() == 3
        && out[0].exponent == 786613   && !out[0].hasAssignedBounds
        && out[1].exponent == 7873417  && out[1].hasFactoredTo
        && out[2].exponent == 28733813 && out[2].hasAssignedBounds;
    const bool consumed = loaded && consumeWorktodoEntry(TEST_FILE, out[1], err);
    vector<WorktodoEntry> after;
    const bool ok = consumed && loadWorktodo(TEST_FILE, after, err) && after.size() == 2
        && after[0].exponent == 786613 && after[1].exponent == 28733813;
    if (!ok) { ++fails; printf("  FAIL mixed file: %s\n", err.c_str()); }
    printf("     %s  three line shapes coexist, consume targets the right physical line\n", ok ? "PASS" : "FAIL");
  }

  // Real bug this guards: the queue loop's bounds precedence has already
  // changed direction twice in one session (gated behind a config switch
  // that defaulted to ignoring the assignment, then that switch removed in
  // favor of always honoring it) and, before this test existed, had zero
  // automated coverage either way -- a regression here would silently run
  // the wrong B1/B2 against a real assignment and ship undetected.
  printf("\n  L. resolveBounds: assignment wins when present, config.txt wins otherwise\n");
  {
    WorktodoEntry withBounds; withBounds.hasAssignedBounds = true;
    withBounds.assignedB1 = 700; withBounds.assignedB2 = 10500;
    WorktodoEntry bare;   // hasAssignedBounds == false, the bare-exponent/Pfactor= shape

    const ResolvedBounds a = resolveBounds(withBounds, /*configuredB1=*/999, /*configuredB2=*/999);
    const ResolvedBounds b = resolveBounds(bare, /*configuredB1=*/12345, /*configuredB2=*/67890);
    const ResolvedBounds c = resolveBounds(bare, /*configuredB1=*/0, /*configuredB2=*/0);

    const bool ok = a.b1 == 700 && a.b2 == 10500      // assignment wins even though config differs
        && b.b1 == 12345 && b.b2 == 67890             // no assignment -> config.txt's own value
        && c.b1 == 0 && c.b2 == 0;                    // no assignment, config is "auto" -> stays auto
    if (!ok) {
      ++fails;
      printf("  FAIL resolveBounds: a={%llu,%llu} b={%llu,%llu} c={%llu,%llu}\n",
             (unsigned long long) a.b1, (unsigned long long) a.b2,
             (unsigned long long) b.b1, (unsigned long long) b.b2,
             (unsigned long long) c.b1, (unsigned long long) c.b2);
    }
    printf("     %s  assignment bounds override config.txt; a bare/Pfactor= entry falls back to it\n",
           ok ? "PASS" : "FAIL");
  }

  filesystem::remove(TEST_FILE);
  filesystem::remove(string(TEST_FILE) + ".tmp");

  printf("\n  M. Pfactor= corpus: a real assignment sweep, and out-of-range refused\n");
  {
    // A PrimeNet-shaped sweep: 60 assignments spanning 1e6 to 1e10 and TF 67
    // to 96 bits. Section F covers the SHAPE of a Pfactor= line (AID, known
    // factors); this covers its RANGE, which is where the parser was actually
    // wrong -- before 1.9 every exponent above 2^32-1 wrapped into a
    // different, entirely plausible exponent and ran. The five over-range
    // entries are the point of this corpus, not an afterthought: they must be
    // REFUSED, with an error, never silently reinterpreted.
    struct C { u64 exponent; u32 tf; };
    static const C CORPUS[] = {
      { 1000099u,    67 },
      { 3000077u,    67 },
      { 4444091u,    70 },
      { 10000831u,   68 },
      { 24000577u,   70 },
      { 30000853u,   67 },
      { 50001781u,   74 },
      { 51558151u,   74 },
      { 54447193u,   74 },
      { 58610467u,   74 },
      { 61012769u,   74 },
      { 81229789u,   75 },
      { 100000081u,  76 },
      { 110505011u,  76 },
      { 120002191u,  77 },
      { 150000713u,  77 },
      { 200001187u,  79 },
      { 230086243u,  79 },
      { 249500501u,  79 },
      { 290001377u,  80 },
      { 300008497u,  80 },
      { 301000159u,  80 },
      { 332230189u,  81 },
      { 353466917u,  81 },
      { 407363239u,  81 },
      { 423000089u,  82 },
      { 464000021u,  82 },
      { 490000003u,  82 },
      { 502000027u,  82 },
      { 563021377u,  81 },
      { 640402457u,  84 },
      { 654036583u,  84 },
      { 745964951u,  84 },
      { 840859433u,  83 },
      { 901000031u,  85 },
      { 940216091u,  85 },
      { 980000521u,  78 },
      { 1100000081u, 68 },
      { 1138000001u, 80 },
      { 1199999579u, 68 },
      { 1299999919u, 68 },
      { 1414000001u, 87 },
      { 1552999957u, 87 },
      { 1553000003u, 87 },
      { 1553000143u, 87 },
      { 1708000339u, 88 },
      { 1862000159u, 88 },
      { 2000000089u, 89 },
      { 3321928601u, 91 },
      { 3321928619u, 91 },
      { 3321928703u, 91 },
      { 3321928787u, 91 },
      { 3330000293u, 91 },
      { 4000000229u, 92 },
      { 4294967111u, 92 },
      { 4294967357u, 92 },
      { 6330000829u, 94 },
      { 8230000949u, 96 },
      { 8883334777u, 96 },
      { 9993000001u, 96 },
    };
    constexpr u64 MAX_EXP = 4294967295ull;
    bool allOk = true;
    u32 accepted = 0, refused = 0;
    for (const C& c : CORPUS) {
      const string line = "Pfactor=1,2," + to_string(c.exponent) + ",-1,"
                        + to_string(c.tf) + ",2";
      writeRaw(TEST_FILE, line + "\n");
      vector<WorktodoEntry> out;
      string err;
      const bool parsed = loadWorktodo(TEST_FILE, out, err) && out.size() == 1;
      const bool inRange = c.exponent <= MAX_EXP;
      bool ok;
      if (inRange) {
        ok = parsed && out[0].exponent == u32(c.exponent)
             && out[0].hasFactoredTo && out[0].factoredTo == c.tf;
        if (ok) { ++accepted; }
      } else {
        // Refused is the ONLY acceptable outcome here. Parsing "successfully"
        // into some other exponent is precisely the bug this catches.
        ok = !parsed;
        if (ok) {
          ++refused;
        } else if (out.size() == 1) {
          printf("  FAIL exponent %llu silently became M%u\n",
                 (unsigned long long) c.exponent, out[0].exponent);
        }
      }
      if (!ok) {
        allOk = false;
        printf("  FAIL Pfactor corpus '%s': %s\n", line.c_str(),
               err.empty() ? "unexpected outcome" : err.c_str());
      }
    }
    if (!allOk) { ++fails; }
    printf("     %s  %u in-range parsed, %u over-range refused (of %zu)\n",
           allOk ? "PASS" : "FAIL", accepted, refused,
           sizeof(CORPUS) / sizeof(CORPUS[0]));
  }

  printf("\n  N. inputs that must be REFUSED, not reinterpreted\n");
  {
    // Every entry here was, at some point, accepted and silently turned into a
    // different job. The bare-integer shape is listed alongside the assignment
    // shape on purpose: 1.9 guarded parseKbnc and shipped with the bare path
    // still wrapping, because the corpus above only ever exercised Pfactor=.
    struct Bad { const char* line; const char* why; };
    static const Bad BAD[] = {
      // over-range exponent -- used to wrap modulo 2^32
      { "9993000001",                              "bare: 9993000001 -> M1403065409" },
      { "Pfactor=1,2,9993000001,-1,96,2",          "Pfactor: same wrap" },
      { "Pminus1=1,2,4294967357,-1,100000,2000000","Pminus1: 4294967357 -> M61" },
      // non-integer exponent -- used to round to a different exponent
      { "1000099.7",                               "bare: rounds to M1000100" },
      { "Pfactor=1,2,1000099.7,-1,74,2",           "Pfactor: rounds to M1000100" },
      { "1e9",                                     "bare: strtod exponent form" },
      { "0x10",                                    "bare: strtod hex form" },
      { "Pfactor=1,2,0x10,-1,74,2",                "Pfactor: strtod hex form" },
      // NaN -- compares false against every bound, so every range test missed it
      { "Pfactor=1,2,nan,-1,74,2",                 "NaN exponent -> M0" },
      { "Pminus1=1,2,1000099,-1,nan,2000000",      "NaN B1" },
      { "Pminus1=1,2,1000099,-1,100000,nan",       "NaN B2 -> B1 = 0 run" },
      // composite exponent -- 2^p-1 has algebraic factors, so a run can
      // "find" one and report it as a discovery
      { "1000100",                                 "bare: composite exponent" },
      { "Pfactor=1,2,1000100,-1,74,2",             "Pfactor: composite exponent" },
      { "Pfactor=1,2,86244,-1,74,2",               "Pfactor: composite exponent" },
      // B2 the stage-2 engine cannot represent -- used to yield B1 = 0 and a
      // completed "no factor" result for an assignment that asked for work
      { "Pminus1=1,2,1000099,-1,100000,1e18",      "B2 above the machine-word cap" },
      { "Pminus1=1,2,1000099,-1,100000,5000000000","B2 just above the cap" },
      // base that is not 2 -- u64(b + 0.5) accepted anything in [1.5, 2.5)
      { "Pfactor=1,2.4,1000099,-1,74,2",           "b=2.4 rounded to base 2" },
      { "Pfactor=1,1.6,1000099,-1,74,2",           "b=1.6 rounded to base 2" },
    };
    bool allOk = true;
    for (const Bad& b : BAD) {
      writeRaw(TEST_FILE, string(b.line) + "\n");
      vector<WorktodoEntry> out;
      string err;
      const bool parsed = loadWorktodo(TEST_FILE, out, err) && !out.empty();
      // Refusal must also SAY something -- a silently dropped line is how
      // several of these hid for as long as they did.
      const bool ok = !parsed && !err.empty();
      if (!ok) {
        allOk = false;
        if (parsed) {
          printf("  FAIL accepted '%s' as M%u (%s)\n", b.line, out[0].exponent, b.why);
        } else {
          printf("  FAIL refused '%s' with no diagnostic (%s)\n", b.line, b.why);
        }
      }
    }
    if (!allOk) { ++fails; }
    printf("     %s  %zu malformed/out-of-range inputs each refused with a reason\n",
           allOk ? "PASS" : "FAIL", sizeof(BAD) / sizeof(BAD[0]));
  }

  printf("\n  O. lines longer than the read buffer\n");
  {
    // Both loops used to read with fgets(buf, 1024, f), which hands back the
    // tail of a longer line as though it were the next line -- and the tail of
    // this comment is digits, so it queued M1000003, an exponent that appears
    // nowhere in the file, and wrote its result to results.txt under it.
    const string longComment = "# " + string(2000, 'x') + "1000003";
    writeRaw(TEST_FILE, longComment + "\n786613\n");
    vector<WorktodoEntry> out;
    string err;
    const bool loaded = loadWorktodo(TEST_FILE, out, err);
    const bool oneEntry = loaded && out.size() == 1 && out[0].exponent == 786613;
    if (!oneEntry) {
      ++fails;
      printf("  FAIL long comment: ok=%d size=%zu first=%u\n", loaded, out.size(),
             out.empty() ? 0 : out[0].exponent);
    }
    printf("     %s  a %zu-byte comment is one comment, not a comment plus M1000003\n",
           oneEntry ? "PASS" : "FAIL", longComment.size());

    // The consume half had the worse end of the same bug: the truncated head
    // went back to disk without the newline it never had, so the next real
    // entry was glued onto the end of a comment and left the queue silently.
    bool consumeOk = false;
    if (oneEntry) {
      string cerr;
      vector<WorktodoEntry> after;
      string aerr;
      consumeOk = consumeWorktodoEntry(TEST_FILE, out[0], cerr)
               && loadWorktodo(TEST_FILE, after, aerr) && after.empty();
      // ... and the comment it left behind is still exactly one line.
      size_t newlines = 0;
      if (FILE* fp = fopen(TEST_FILE, "rb")) {
        char c;
        while (fread(&c, 1, 1, fp) == 1) { if (c == '\n') { ++newlines; } }
        fclose(fp);
      }
      consumeOk = consumeOk && newlines == 1;
    }
    if (!consumeOk) { ++fails; }
    printf("     %s  consuming the entry after it leaves the long line whole\n",
           consumeOk ? "PASS" : "FAIL");

    // The shape that makes this reachable in a real file is a Pminus1= line
    // whose known-factors list runs past the buffer. These three are genuine
    // factors of M4444091; the padding between them stands in for the dozens
    // more a heavily-factored exponent carries, without inventing any.
    const string many = "Pminus1=1,2,4444091,-1,100000,3000000,70,0,"
                        "\"8888183," + string(400, ' ')
                        + "319974553," + string(400, ' ')
                        + "636358278473" + string(300, ' ') + "\"";
    writeRaw(TEST_FILE, many + "\n");
    vector<WorktodoEntry> big;
    string berr;
    const bool bigOk = loadWorktodo(TEST_FILE, big, berr) && big.size() == 1
                    && big[0].exponent == 4444091 && big[0].knownFactors.size() == 3;
    if (!bigOk) {
      ++fails;
      printf("  FAIL long Pminus1: size=%zu err=%s\n", big.size(), berr.c_str());
    }
    printf("     %s  a %zu-byte Pminus1= line is one entry with all its known factors\n",
           bigOk ? "PASS" : "FAIL", many.size());
  }

  printf("\n  P. known factors are checked against M_p, not just against the digits\n");
  {
    // This list is echoed verbatim into results.txt as "known-factors", where
    // PrimeNet reads it as a claim about M_p -- and it was the only thing the
    // program ever did with it, so a typo had nothing downstream to catch it.
    struct KF { const char* line; bool want; const char* why; };
    static const KF KFS[] = {
      { "Pfactor=1,2,11,-1,10,1.0,\"23,89\"",                              true,
        "2047 = 23 * 89" },
      { "Pfactor=1,2,11,-1,10,1.0,\"23,91\"",                              false,
        "91 does not divide 2047" },
      { "Pfactor=1,2,1000099,-1,67,1.6,\"155058493988826487335266033969\"", true,
        "a real 30-digit factor of M1000099" },
      { "Pfactor=1,2,1000099,-1,67,1.6,\"155058493988826487335266033967\"", false,
        "the same factor with its last digit typed wrong" },
      { "Pfactor=1,2,11,-1,10,1.0,\"1\"",                                  false,
        "1 divides everything and factors nothing" },
      { "Pfactor=1,2,11,-1,10,1.0,\"0\"",                                  false,
        "0 would have been a modulus of zero" },
      { "Pminus1=1,2,11,-1,100000,3000000,10,0,\"89\"",                    true,
        "Pminus1= reaches the same check through its positional tail" },
      { "Pminus1=1,2,11,-1,100000,3000000,10,0,\"87\"",                    false,
        "and refuses there too" },
    };
    bool allOk = true;
    for (const KF& k : KFS) {
      writeRaw(TEST_FILE, string(k.line) + "\n");
      vector<WorktodoEntry> out;
      string err;
      const bool got = loadWorktodo(TEST_FILE, out, err) && !out.empty();
      if (got != k.want || (!got && err.empty())) {
        allOk = false;
        printf("  FAIL '%s': %s (%s)\n", k.line,
               got ? "accepted, should be refused" : "refused, should be accepted", k.why);
      }
    }
    if (!allOk) { ++fails; }
    printf("     %s  %zu known-factor lists, each accepted or refused on divisibility\n",
           allOk ? "PASS" : "FAIL", sizeof(KFS) / sizeof(KFS[0]));
  }

  printf("\n  Q. an assigned B1 stage 2 cannot pair against\n");
  {
    // A Pminus1= line always asks for a stage 2, and the smallest shape
    // (D=210, w=1) cannot walk primes at or below 105. Below that,
    // buildStage2Plan throws -- but only once stage 1 has already run, and
    // again on every restart, because the entry is still in the queue.
    struct B1C { const char* line; bool want; };
    static const B1C B1S[] = {
      { "Pminus1=1,2,1000099,-1,10,1000",     false },
      { "Pminus1=1,2,1000099,-1,104,200000",  false },
      { "Pminus1=1,2,1000099,-1,105,200000",  true  },
      { "Pminus1=1,2,1000099,-1,100000,3000000", true },
    };
    bool allOk = true;
    for (const B1C& b : B1S) {
      writeRaw(TEST_FILE, string(b.line) + "\n");
      vector<WorktodoEntry> out;
      string err;
      const bool got = loadWorktodo(TEST_FILE, out, err) && !out.empty();
      if (got != b.want || (!got && err.empty())) {
        allOk = false;
        printf("  FAIL '%s': %s\n", b.line,
               got ? "accepted, should be refused" : "refused, should be accepted");
      }
    }
    if (!allOk) { ++fails; }
    printf("     %s  B1 below %llu refused at parse time, not an hour into stage 2\n",
           allOk ? "PASS" : "FAIL", (unsigned long long) STAGE2_MIN_B1);
  }

  filesystem::remove(TEST_FILE);
  filesystem::remove(string(TEST_FILE) + ".tmp");

  printf("\n  R. the assignment keyword decides the method, not config.txt\n");
  {
    // Until 1.9.3 the keyword was parsed and then thrown away: with
    // `method = both` in config.txt, a Pminus1= assignment ran a P+1 attempt
    // first -- work the assignment never asked for, and a "worktype":"P+1"
    // line in results.txt for a P-1 assignment. Pfactor= kept deferring to
    // config.txt until 1.9.11.
    struct M { const char* line; WorktodoEntry::Method want; const char* why; };
    static const M CASES[] = {
      { "Pminus1=1,2,1000099,-1,100000,3000000",     WorktodoEntry::PM1_ONLY,
        "Pminus1= means P-1 and nothing else" },
      { "Pplus1=1,2,1000099,-1,100000,3000000,1",    WorktodoEntry::PP1_ONLY,
        "Pplus1= means P+1 and nothing else" },
      { "Pfactor=1,2,1000099,-1,67,1.6",             WorktodoEntry::PM1_ONLY,
        "Pfactor= is a P-1 assignment" },
      { "1000099",                                   WorktodoEntry::FROM_CONFIG,
        "a bare exponent names no method at all" },
    };
    bool allOk = true;
    for (const M& c : CASES) {
      writeRaw(TEST_FILE, string(c.line) + "\n");
      vector<WorktodoEntry> out;
      string err;
      const bool ok = loadWorktodo(TEST_FILE, out, err) && out.size() == 1
                   && out[0].method == c.want;
      if (!ok) {
        allOk = false;
        printf("  FAIL '%s': method %d, wanted %d (%s) %s\n", c.line,
               out.empty() ? -1 : int(out[0].method), int(c.want), c.why, err.c_str());
      }
    }
    if (!allOk) { ++fails; }
    printf("     %s  Pfactor=/Pminus1= force P-1, Pplus1= forces P+1; a bare exponent defers to config\n",
           allOk ? "PASS" : "FAIL");

    // Pplus1='s own shape: nth_run is required where Pminus1='s whole tail is
    // optional, and the B1/B2 rules are shared with Pminus1= rather than
    // reimplemented -- these two refusals prove the sharing.
    writeRaw(TEST_FILE,
             "Pplus1=AABBCCDD00112233445566778899AABB,1,2,4444091,-1,100000,3000000,3,70,\"8888183\"\n");
    { vector<WorktodoEntry> out; string err;
      const bool ok = loadWorktodo(TEST_FILE, out, err) && out.size() == 1
          && out[0].method == WorktodoEntry::PP1_ONLY
          && out[0].aid == "AABBCCDD00112233445566778899AABB"
          && out[0].assignedB1 == 100000 && out[0].assignedB2 == 3000000
          && out[0].pp1NthRun == 3
          && out[0].hasFactoredTo && out[0].factoredTo == 70
          && out[0].knownFactors.size() == 1 && out[0].knownFactors[0] == "8888183";
      if (!ok) { ++fails; printf("  FAIL Pplus1 full: %s\n", err.c_str()); }
      printf("     %s  Pplus1= with AID, nth_run, how_far_factored and known factors\n",
             ok ? "PASS" : "FAIL"); }

    struct Bad { const char* line; const char* why; };
    static const Bad BADPP1[] = {
      { "Pplus1=1,2,1000099,-1,100000,3000000",      "nth_run is not optional" },
      { "Pplus1=1,2,1000099,-1,100000,3000000,0",    "nth_run 0 is not a run" },
      { "Pplus1=1,2,1000099,-1,100000,3000000,4",    "nth_run 4: only 1, 2, 3 exist" },
      { "Pplus1=1,2,1000099,-1,100000,3000000,99",   "nth_run 99" },
      { "Pplus1=1,2,1000099,-1,100000,3000000,x",    "nth_run must be an integer" },
      { "Pplus1=1,2,1000099,-1,10,3000000,1",        "B1 floor, shared with Pminus1=" },
      { "Pplus1=1,2,1000099,-1,100000,1e18,1",       "B2 cap, shared with Pminus1=" },
      { "Pplus1=1,2,1000100,-1,100000,3000000,1",    "composite exponent, shared" },
    };
    bool badOk = true;
    for (const Bad& b : BADPP1) {
      writeRaw(TEST_FILE, string(b.line) + "\n");
      vector<WorktodoEntry> out;
      string err;
      if ((loadWorktodo(TEST_FILE, out, err) && !out.empty()) || err.empty()) {
        badOk = false;
        printf("  FAIL accepted '%s' (%s)\n", b.line, b.why);
      }
    }
    if (!badOk) { ++fails; }
    printf("     %s  %zu malformed Pplus1= lines refused, each with a reason\n",
           badOk ? "PASS" : "FAIL", sizeof(BADPP1) / sizeof(BADPP1[0]));
  }

  filesystem::remove(TEST_FILE);
  filesystem::remove(string(TEST_FILE) + ".tmp");

  printf("\n  S. B2 at or below B1: stage 1 alone, overriding config.txt\n");
  {
    // Prime95's own idiom: B2 <= B1 means "no stage 2" (it clamps C up to B,
    // then gates every stage-2 field on C > B). All the spellings below mean
    // the same thing, and this program stores that as assignedB2 == assignedB1
    // -- which is what chooseBounds already reads as "no stage 2" and what
    // writeResultJson already reads as "omit b2".
    struct S { const char* line; u64 b1; const char* why; };
    static const S STAGE1[] = {
      { "Pminus1=1,2,1000099,-1,100000,0",        100000, "B2 = 0" },
      { "Pminus1=1,2,1000099,-1,100000,100000",   100000, "B2 = B1" },
      { "Pminus1=1,2,1000099,-1,100000,50000",    100000, "B2 below B1, clamped up" },
      // The stage-2 B1 floor does not apply when no stage 2 follows: a tiny
      // B1 is a small job, not an impossible one.
      { "Pminus1=1,2,1000099,-1,10,0",                 10, "B1 under the stage-2 floor is fine alone" },
      { "Pplus1=1,2,1000099,-1,100000,0,1",       100000, "Pplus1= says it with B2 = 0" },
    };
    bool allOk = true;
    for (const S& c : STAGE1) {
      writeRaw(TEST_FILE, string(c.line) + "\n");
      vector<WorktodoEntry> out;
      string err;
      const bool ok = loadWorktodo(TEST_FILE, out, err) && out.size() == 1
                   && out[0].hasAssignedBounds
                   && out[0].assignedB1 == c.b1
                   && out[0].assignedB2 == c.b1;   // B2 == B1 == "stage 1 only"
      if (!ok) {
        allOk = false;
        printf("  FAIL '%s' (%s): b1=%llu b2=%llu %s\n", c.line, c.why,
               out.empty() ? 0ull : (unsigned long long) out[0].assignedB1,
               out.empty() ? 0ull : (unsigned long long) out[0].assignedB2, err.c_str());
      }
    }
    if (!allOk) { ++fails; }
    printf("     %s  %zu spellings of \"B1 only\", all giving B2 == B1\n",
           allOk ? "PASS" : "FAIL", sizeof(STAGE1) / sizeof(STAGE1[0]));

    // A line that really does ask for stage 2 keeps every rule it had.
    struct Bad { const char* line; const char* why; };
    static const Bad STILLBAD[] = {
      { "Pminus1=1,2,1000099,-1,10,200000",   "B1 under the floor WITH a stage 2" },
      { "Pminus1=1,2,1000099,-1,104,200000",  "B1 = 104, one under the floor" },
      { "Pminus1=1,2,1000099,-1,100000,1e18", "B2 over the machine-word cap" },
      { "Pminus1=1,2,1000099,-1,1",           "B1 = 1 is below any B1" },
      { "Pminus1=1,2,1000099,-1,nan",         "NaN B1" },
      { "Pminus1=1,2,1000099,-1,100000,nan",  "NaN B2" },
      { "Pminus1=1,2,1000099,-1,100000,-5",   "negative B2" },
      { "Pplus1=1,2,1000099,-1,100000",       "Pplus1= still needs nth_run after B2" },
      // B2 is not optional, exactly as in Prime95, whose reader rejects a
      // line that stops after B1. Write 0 there instead.
      { "Pminus1=1,2,1000099,-1,100000",      "B2 field omitted entirely" },
      { "Pminus1=1,2,1000099,-1,10",          "B2 omitted, small B1" },
    };
    bool badOk = true;
    for (const Bad& b : STILLBAD) {
      writeRaw(TEST_FILE, string(b.line) + "\n");
      vector<WorktodoEntry> out;
      string err;
      if ((loadWorktodo(TEST_FILE, out, err) && !out.empty()) || err.empty()) {
        badOk = false;
        printf("  FAIL accepted '%s' (%s)\n", b.line, b.why);
      }
    }
    if (!badOk) { ++fails; }
    printf("     %s  %zu lines that DO ask for stage 2 keep every rule\n",
           badOk ? "PASS" : "FAIL", sizeof(STILLBAD) / sizeof(STILLBAD[0]));

    // resolveBounds must carry B2 == B1 through untouched, whatever config
    // says: this is the half that makes it override config.txt.
    writeRaw(TEST_FILE, "Pminus1=1,2,1000099,-1,100000,0\n");
    { vector<WorktodoEntry> out; string err;
      const bool loaded = loadWorktodo(TEST_FILE, out, err) && out.size() == 1;
      const ResolvedBounds rb = loaded ? resolveBounds(out[0], 7777, 88888888)
                                       : ResolvedBounds{0, 0};
      const bool ok = loaded && rb.b1 == 100000 && rb.b2 == 100000;
      if (!ok) { ++fails; }
      printf("     %s  config.txt b1=7777 b2=88888888 does not leak in (got %llu/%llu)\n",
             ok ? "PASS" : "FAIL",
             (unsigned long long) rb.b1, (unsigned long long) rb.b2); }
  }

  printf("\n  T. the .lck convention shared with AutoPrimeNet (FileLock)\n");
  {
    // Every wait here has a limit, so a broken lock fails the test instead of
    // hanging it, and every stop flag is this test's own: gInterrupted is
    // never touched (the GPU tests that follow would all read as interrupted).
    const string LCK = string(TEST_FILE) + ".lck";
    filesystem::remove(LCK);
    std::atomic<bool> stop{false};
    std::mutex msgMutex;
    vector<FileLock::Msg> msgs;
    FileLock::Options o;
    o.stop = &stop;
    o.maxWaitSec = 5;
    o.quietSec = 0.1;
    o.graceSec = 0.2;
    o.say = [&](FileLock::Msg m, const string&) { lock_guard<mutex> g(msgMutex); msgs.push_back(m); };
    auto count = [&](FileLock::Msg m) {
      lock_guard<mutex> g(msgMutex);
      return (int) std::count(msgs.begin(), msgs.end(), m);
    };
    auto clearMsgs = [&] { lock_guard<mutex> g(msgMutex); msgs.clear(); };
    // What AutoPrimeNet, mfaktc and the rest do: create exclusively, close.
    auto foreignCreate = [&]() -> int {
      int fd = -1;
      const errno_t e = _sopen_s(&fd, LCK.c_str(), _O_CREAT | _O_EXCL | _O_WRONLY, _SH_DENYNO,
                                 _S_IREAD | _S_IWRITE);
      if (e == 0) { _close(fd); }
      return e;
    };
    auto result = [&](bool ok, const char* what) {
      if (!ok) { ++fails; }
      printf("     %s  %s\n", ok ? "PASS" : "FAIL", what);
    };

    { // T1
      bool ok;
      { FileLock l(TEST_FILE, o); ok = l.held() && filesystem::exists(LCK); }
      ok = ok && !filesystem::exists(LCK);
      { FileLock l(TEST_FILE, o); ok = ok && l.held(); }
      ok = ok && !filesystem::exists(LCK);
      result(ok, "T1 taking the lock creates the .lck, letting go removes it, and again");
    }
    { // T2
      try { FileLock l(TEST_FILE, o); throw 1; } catch (int) {}
      result(!filesystem::exists(LCK), "T2 an exception unwinding past the lock still removes it");
    }
    { // T3 -- the contract everything else rests on.
      int whileHeld = 0, afterRelease = 0;
      {
        FileLock l(TEST_FILE, o);
        whileHeld = l.held() ? foreignCreate() : -1;
      }
      afterRelease = foreignCreate();
      filesystem::remove(LCK);
      result(whileHeld == EEXIST && afterRelease == 0,
             "T3 while held, another program's exclusive create gets EEXIST; after, it succeeds");
    }
    { // T4
      clearMsgs();
      writeRaw(LCK, "");
      FileLock::Options o4 = o;
      o4.staleHintSec = 0.15;
      std::atomic<bool> got{false};
      FileLock::State st = FileLock::State::Unlocked;
      std::thread waiter([&] { FileLock l(TEST_FILE, o4); st = l.state(); got = l.held(); });
      Timer::usleep(300'000);
      const bool blocked = !got.load() && filesystem::exists(LCK);
      filesystem::remove(LCK);                 // the other program lets go
      waiter.join();
      const bool ok = blocked && st == FileLock::State::Held && !filesystem::exists(LCK)
          && count(FileLock::Msg::Waiting) == 1 && count(FileLock::Msg::StaleHint) == 1
          && count(FileLock::Msg::Acquired) == 1;
      result(ok, "T4 another program's lock blocks until it is deleted; one message of each kind");
    }
    { // T5
      writeRaw(LCK, "");
      stop = true;
      Timer t;
      FileLock::Options give = o;
      FileLock g(TEST_FILE, give);
      const double gaveUpAfter = t.at();
      FileLock::Options go = o;
      go.onInterrupt = FileLock::OnInterrupt::Proceed;
      FileLock p(TEST_FILE, go);
      const bool foreignKept = filesystem::exists(LCK);
      filesystem::remove(LCK);
      FileLock freeLock(TEST_FILE, o);         // stop still set, but nobody holds it
      const bool ok = g.state() == FileLock::State::Interrupted && gaveUpAfter >= 0.15
          && gaveUpAfter < 2.0 && p.state() == FileLock::State::Unlocked && foreignKept
          && freeLock.held();
      stop = false;
      result(ok, "T5 Ctrl-C: GiveUp gives up, Proceed goes on unlocked, a free lock is still taken");
    }
    FileLock::Options quick = o;               // for the functions that lock internally
    FileLock::TestDefaults testDefaults(quick);
    { // T6
      writeRaw(TEST_FILE, "1000003\n1000033\n");
      vector<WorktodoEntry> before;
      string err;
      loadWorktodo(TEST_FILE, before, err);
      writeRaw(LCK, "");
      bool untouched = false;
      std::thread other([&] {
        Timer::usleep(300'000);
        vector<WorktodoEntry> now;
        string e2;
        untouched = loadLocked(TEST_FILE, now, e2) && now.size() == 2;
        filesystem::remove(LCK);
      });
      Timer t;
      const bool consumed = before.size() == 2 && consumeWorktodoEntry(TEST_FILE, before[0], err);
      const double waitedFor = t.at();
      other.join();
      vector<WorktodoEntry> after;
      const bool loaded = loadWorktodo(TEST_FILE, after, err);
      const bool ok = consumed && untouched && waitedFor >= 0.25 && loaded && after.size() == 1
          && after[0].exponent == 1000033 && !filesystem::exists(LCK);
      result(ok, "T6 consume waits for another program's lock, then removes exactly its line");
    }
    { // T7
      writeRaw(TEST_FILE, "1000003\n");
      writeRaw(LCK, "");
      stop = true;
      vector<WorktodoEntry> out;
      string err;
      bool intrLoad = false, intrConsume = false;
      const bool loaded = loadWorktodo(TEST_FILE, out, err, &intrLoad);
      WorktodoEntry e;
      e.exponent = 1000003;
      e.lineNo = 1;
      const bool consumed = consumeWorktodoEntry(TEST_FILE, e, err, &intrConsume);
      stop = false;
      filesystem::remove(LCK);
      vector<WorktodoEntry> still;
      const bool ok = !loaded && intrLoad && out.empty() && !consumed && intrConsume
          && loadWorktodo(TEST_FILE, still, err) && still.size() == 1;
      result(ok, "T7 Ctrl-C while waiting: load and consume report it and change nothing");
    }
    { // T8
      clearMsgs();
      Timer t;
      FileLock a(TEST_FILE, o);
      FileLock b(TEST_FILE, o);
      const bool ok = a.held() && b.state() == FileLock::State::Unlocked && t.at() < 1.0
          && count(FileLock::Msg::Unlocked) == 1;
      result(ok, "T8 locking a file this program already holds does not wait on itself");
    }
    { // T9
      writeRaw(TEST_FILE, "1000003\n1000033\n");
      vector<WorktodoEntry> entries;
      string err;
      loadWorktodo(TEST_FILE, entries, err);
      FileLock pre(TEST_FILE, o);
      Timer t;
      bool intr = false;
      const bool consumed = entries.size() == 2
          && consumeWorktodoEntry(TEST_FILE, entries[0], err, &intr, &pre);
      const bool quickly = t.at() < 1.0;
      const int othersWhileHeld = foreignCreate();
      pre.release();
      const int othersAfter = foreignCreate();
      filesystem::remove(LCK);
      const bool ok = consumed && quickly && othersWhileHeld == EEXIST && othersAfter == 0;
      result(ok, "T9 consume under a lock the caller already holds; others wait until it is let go");
    }
    { // T10
      writeRaw(TEST_FILE, "1000003\n1000033\n");
      vector<WorktodoEntry> entries;
      string err;
      loadWorktodo(TEST_FILE, entries, err);
      // A reader holding the file open without delete sharing -- which is how
      // both the CRT and Python open files -- makes the replacing rename fail
      // until it closes.
      std::atomic<bool> opened{false};
      std::thread reader([&] {
        FILE* f = fopen(TEST_FILE, "r");
        opened = true;
        Timer::usleep(300'000);
        if (f) { fclose(f); }
      });
      while (!opened.load()) { Timer::usleep(1000); }
      Timer t;
      const bool consumed = entries.size() == 2 && consumeWorktodoEntry(TEST_FILE, entries[0], err);
      const double took = t.at();
      reader.join();
      vector<WorktodoEntry> after;
      const bool ok = consumed && took >= 0.25 && loadWorktodo(TEST_FILE, after, err)
          && after.size() == 1 && after[0].exponent == 1000033;
      result(ok, "T10 a reader holding worktodo.txt open delays the consume instead of failing it");
    }
    { // T11
      const string AID = "0123456789ABCDEF0123456789ABCDEF";
      writeRaw(TEST_FILE, "1000003\n# note\nPfactor=" + AID + ",1,2,1000033,-1,75,2\n\n1000037\n");
      vector<WorktodoEntry> entries, left;
      string err;
      loadWorktodo(TEST_FILE, entries, err);
      const bool consumed = entries.size() == 3
          && consumeWorktodoEntry(TEST_FILE, entries[0], err, nullptr, nullptr, &left);
      const bool shape = consumed && left.size() == 2
          && left[0].exponent == 1000033 && left[0].aid == AID && left[0].lineNo == 2
          && left[1].exponent == 1000037 && left[1].aid.empty() && left[1].lineNo == 4;
      // Their line numbers are the file's as it now stands: consuming by them works.
      vector<WorktodoEntry> after;
      const bool usable = shape && consumeWorktodoEntry(TEST_FILE, left[1], err)
          && loadWorktodo(TEST_FILE, after, err) && after.size() == 1
          && after[0].exponent == 1000033;
      // A consume that fails leaves `left` as it was.
      vector<WorktodoEntry> untouched(1);
      WorktodoEntry gone;
      gone.exponent = 1000003;
      gone.lineNo = 1;
      const bool failedClean = !consumeWorktodoEntry(TEST_FILE, gone, err, nullptr, nullptr, &untouched)
          && untouched.size() == 1 && untouched[0].exponent == 0;
      result(shape && usable && failedClean,
             "T11 a consume hands back the entries still queued, as they now stand in the file");
    }
    { // T12
      // A third program -- an antivirus scanner or the search indexer, say --
      // has the .lck open as it is let go. (It can open it at all only by
      // sharing everything: the holder has delete access.) The name must go
      // at once anyway. A create against a name that is "delete pending" gets
      // EACCES, not EEXIST, and AutoPrimeNet treats that as an error rather
      // than as a lock that is busy. Needs POSIX delete, which NTFS has and
      // FAT32 and exFAT do not.
      DWORD fsFlags = 0;
      if (!GetVolumeInformationA(nullptr, nullptr, 0, nullptr, nullptr, &fsFlags, nullptr, 0)
          || !(fsFlags & FILE_SUPPORTS_POSIX_UNLINK_RENAME)) {
        printf("     SKIP  T12 (this volume has no POSIX delete)\n");
      } else {
        HANDLE reader = INVALID_HANDLE_VALUE;
        {
          FileLock l(TEST_FILE, o);
          if (l.held()) {
            reader = CreateFileA(LCK.c_str(), GENERIC_READ,
                                 FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE, nullptr,
                                 OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, nullptr);
          }
        }
        const int afterRelease = foreignCreate();
        const bool opened = reader != INVALID_HANDLE_VALUE;
        if (opened) { CloseHandle(reader); }
        filesystem::remove(LCK);
        result(opened && afterRelease == 0,
               "T12 a third program holding the .lck open as it is let go does not keep others out");
        if (!opened || afterRelease != 0) {
          printf("           (reader %s; another program's exclusive create then got errno %d)\n",
                 opened ? "opened it" : "could not open it", afterRelease);
        }
      }
    }
    { // T13
      // AutoPrimeNet registers a line that has no ID with PrimeNet and rewrites
      // the file -- CRLF, the ID written in, comments and blank lines kept --
      // also while this program runs that entry. Read again (under the lock,
      // in runOneJob), the entry's line carries the ID, and the consume still
      // removes it.
      const string ID = "AABBCCDD00112233445566778899AABB";
      const string OTHER = "FEDCBA9876543210FEDCBA9876543210";
      writeRaw(TEST_FILE, "# queue\n1000003\n\nPfactor=1,2,1000033,-1,75,2\n");
      vector<WorktodoEntry> entries;
      string err;
      const bool loaded = loadWorktodo(TEST_FILE, entries, err) && entries.size() == 2
          && entries[1].lineNo == 4 && entries[1].aid.empty();
      const WorktodoEntry e = loaded ? entries[1] : WorktodoEntry{};
      const std::optional<WorktodoEntry> unchanged = rereadEntryLocked(TEST_FILE, e);
      writeRaw(TEST_FILE, "# queue\r\n1000003\r\n\r\nPfactor=" + ID + ",1,2,1000033,-1,75,2\r\n");
      const std::optional<WorktodoEntry> registered = rereadEntryLocked(TEST_FILE, e);
      vector<WorktodoEntry> after;
      const bool consumed = consumeWorktodoEntry(TEST_FILE, e, err)
          && loadWorktodo(TEST_FILE, after, err) && after.size() == 1
          && after[0].exponent == 1000003;
      // Another exponent on that line now, or another ID where the entry had
      // one, is not the entry -- the consume refuses both too -- and no file
      // is no line. An entry that had no ID takes whichever ID its line has.
      writeRaw(TEST_FILE, "# queue\n1000003\n\nPfactor=" + ID + ",1,2,1000037,-1,75,2\n");
      const bool otherExponent = !rereadEntryLocked(TEST_FILE, e);
      writeRaw(TEST_FILE, "# queue\n1000003\n\nPfactor=" + OTHER + ",1,2,1000033,-1,75,2\n");
      WorktodoEntry withId = e;
      withId.aid = ID;
      const bool otherId = !rereadEntryLocked(TEST_FILE, withId)
          && rereadEntryLocked(TEST_FILE, e).value_or(WorktodoEntry{}).aid == OTHER;
      filesystem::remove(TEST_FILE);
      const bool noFile = !rereadEntryLocked(TEST_FILE, e);
      const bool ok = loaded && unchanged && unchanged->aid.empty() && registered
          && registered->aid == ID && registered->exponent == 1000033 && consumed
          && otherExponent && otherId && noFile;
      result(ok, "T13 the entry's line read again carries the ID AutoPrimeNet wrote in mid-job,\n"
                 "           and is nothing once it names another exponent or ID");
    }
    filesystem::remove(LCK);
  }

  printf("\n  U. runs already reported: a restart does not report them again (ReportedRuns)\n");
  {
    const string RP = reportedPath(TEST_FILE);
    filesystem::remove(RP);
    filesystem::remove(RP + ".tmp");
    auto result = [&](bool ok, const char* what) {
      if (!ok) { ++fails; }
      printf("     %s  %s\n", ok ? "PASS" : "FAIL", what);
    };
    // The file's record lines, without its header comment.
    auto records = [](const string& path) {
      string out, raw;
      FILE* f = fopen(path.c_str(), "r");
      if (!f) { return out; }
      while (readRawLine(f, raw)) {
        const string t = trim(stripEol(raw));
        if (!t.empty() && t[0] != '#') { out += t + "\n"; }
      }
      fclose(f);
      return out;
    };
    const string AID = "0123456789ABCDEF0123456789ABCDEF";
    const string aid = "0123456789abcdef0123456789abcdef";
    const string OTHER = "FEDCBA9876543210FEDCBA9876543210";

    { // U1
      ReportedRuns r(RP, 1000003, "");
      bool ok = !r.find("P-1", 20000, 400000) && r.allRecorded() && !filesystem::exists(RP);
      r.leftUnrecorded();
      ok = ok && !r.allRecorded();
      result(ok, "U1 no file is an empty record, and looking does not create one");
    }
    { // U2
      bool added;
      {
        ReportedRuns r(RP, 1000003, "");
        added = r.add("P+1/1", 20000, 400000, false) && r.add("P+1/2", 20000, 20000, true)
             && r.add("P-1", 20000, 400000, false) && r.allRecorded();
      }
      const ReportedRuns again(RP, 1000003, "");
      const std::optional<bool> a = again.find("P+1/1", 20000, 400000);
      const std::optional<bool> b = again.find("P+1/2", 20000, 20000);
      const std::optional<bool> c = again.find("P-1", 20000, 400000);
      const bool ok = added && a && !*a && b && *b && c && !*c
          && !again.find("P-1", 20000, 400001) && !again.find("P-1", 40000, 400000)
          && !again.find("P+1/3", 20000, 400000) && !again.find("P+1/1", 20000, 20000)
          && records(RP) == "1000003 - P+1/1 20000 400000 NF\n"
                            "1000003 - P+1/2 20000 20000 F\n"
                            "1000003 - P-1 20000 400000 NF\n";
      result(ok, "U2 a recorded run is found again only at its exact bounds, with its outcome");
    }
    { // U3
      // Pfactor=N/A and Pfactor=0 parse to no ID -- the same entry as a bare line.
      WorktodoEntry na, zero;
      string err;
      const bool none = parseWorktodoLine("Pfactor=N/A,1,2,1000003,-1,75,2", 1, na, err)
          && parseWorktodoLine("Pfactor=0,1,2,1000003,-1,75,2", 1, zero, err)
          && ReportedRuns(RP, 1000003, na.aid).find("P-1", 20000, 400000)
          && ReportedRuns(RP, 1000003, zero.aid).find("P-1", 20000, 400000);
      // A real ID is an entry of its own: it does not see the records without
      // one, they do not see it, nor does another ID. Case does not matter.
      bool own;
      {
        ReportedRuns r(RP, 1000003, AID);
        own = !r.find("P-1", 20000, 400000) && r.add("P-1", 20000, 400000, true);
      }
      own = own && ReportedRuns(RP, 1000003, aid).find("P-1", 20000, 400000).value_or(false)
          && !ReportedRuns(RP, 1000003, OTHER).find("P-1", 20000, 400000)
          && !ReportedRuns(RP, 1000003, "").find("P-1", 20000, 400000).value_or(true)
          && !ReportedRuns(RP, 1000033, "").find("P-1", 20000, 400000);
      result(none && own, "U3 N/A, 0 and no ID are one key; a real ID matches only itself, in any case");
    }
    { // U4
      writeRaw(RP, string(REPORTED_HEADER)
               + "1000003 - P-1 20000\n"                       // too few fields
               + "garbage\n"
               + "1000003 - P-1 20000 400000 MAYBE\n"          // no such outcome
               + "1000003 - P-1 20000 400000 NF extra\n"       // too many fields
               + "0 - P-1 20000 400000 NF\n"                   // no exponent
               + "1000033 - P+1/1 20000 400000 NF\n"
               + "1000003 - P+1/1 20000 400000 F");            // last line, no newline
      const ReportedRuns r(RP, 1000003, "");
      const bool loaded = r.find("P+1/1", 20000, 400000).value_or(false)
          && !r.find("P-1", 20000, 400000) && !r.find("P-1", 20000, 20000);
      vector<WorktodoEntry> left(2);
      left[0].exponent = 1000003;
      left[1].exponent = 1000033;
      forgetReported(RP, 1000037, "", left);
      const bool cleaned = records(RP) == "1000033 - P+1/1 20000 400000 NF\n"
                                          "1000003 - P+1/1 20000 400000 F\n";
      result(loaded && cleaned, "U4 damaged lines are not records, and the next cleanup drops them");
    }
    { // U5
      writeRaw(RP, string(REPORTED_HEADER)
               + "1000003 - P+1/1 20000 400000 NF\n"
               + "1000003 " + AID + " P+1/1 20000 400000 NF\n"
               + "1000033 - P+1/1 20000 400000 NF\n"
               + "1000037 " + OTHER + " P-1 20000 400000 NF\n");
      vector<WorktodoEntry> left(3);
      left[0].exponent = 1000003;                    // the same line, queued again
      left[1].exponent = 1000003;
      left[1].aid = aid;                             // lower case: still that ID
      left[2].exponent = 1000033;
      forgetReported(RP, 1000003, "", left);
      const bool ok = records(RP) == "1000003 " + AID + " P+1/1 20000 400000 NF\n"
                                     "1000033 - P+1/1 20000 400000 NF\n";
      result(ok, "U5 cleanup drops the finished entry's runs, even if it is queued again, and those\n"
                 "           of entries no longer queued; the rest stay");
    }
    { // U6
      forgetReported(RP, 1000033, "", {});
      result(!filesystem::exists(RP) && !filesystem::exists(RP + ".tmp"),
             "U6 the file is deleted once nothing in it is still queued");
    }
    { // U7
      writeRaw(RP, REPORTED_HEADER);
      _chmod(RP.c_str(), _S_IREAD);
      printf("     (one WARNING expected:)\n");
      ReportedRuns r(RP, 1000003, "");
      const bool wrote = r.add("P+1/1", 20000, 400000, true);
      const bool ok = !wrote && r.find("P+1/1", 20000, 400000).value_or(false) && !r.allRecorded();
      _chmod(RP.c_str(), _S_IREAD | _S_IWRITE);
      filesystem::remove(RP);
      result(ok, "U7 a record that cannot be written: warned, still skipped within this job,\n"
                 "           and not claimed as recorded");
    }
    { // U8
      // Given an ID while it ran (runOneJob), the entry's later records carry
      // it, as its results do: a restart loads the line with that ID and looks
      // for its runs under it.
      filesystem::remove(RP);
      {
        ReportedRuns r(RP, 1000003, "");
        r.add("P+1/1", 20000, 400000, false);
        r.adoptAid(AID);
        r.add("P-1", 20000, 400000, true);
      }
      const ReportedRuns withId(RP, 1000003, AID);
      const ReportedRuns without(RP, 1000003, "");
      const bool ok = records(RP) == "1000003 - P+1/1 20000 400000 NF\n"
                                     "1000003 " + AID + " P-1 20000 400000 F\n"
          && withId.find("P-1", 20000, 400000).value_or(false)
          && !withId.find("P+1/1", 20000, 400000)
          && without.find("P+1/1", 20000, 400000) && !without.find("P-1", 20000, 400000);
      result(ok, "U8 an ID given mid-job is on the entry's later records, where a restart\n"
                 "           under that ID finds them");
    }
    filesystem::remove(RP);
    filesystem::remove(RP + ".tmp");
  }

  printf("\n  V. a finished job's save files are deleted, and nothing else (deleteSaveFiles)\n");
  {
    const string DIR = "selftest-saves";
    std::error_code ec;
    filesystem::remove_all(DIR, ec);
    filesystem::create_directory(DIR, ec);
    auto result = [&](bool ok, const char* what) {
      if (!ok) { ++fails; }
      printf("     %s  %s\n", ok ? "PASS" : "FAIL", what);
    };
    auto at = [&DIR](const string& name) { return DIR + "/" + name; };

    { // V1
      const vector<string> doomed = {
        "pm1_1000003_b1_20000.save",              // P-1 stage 1
        "pm1_1000003_b1_40000.save",              // ... extended to a larger B1
        "pm1_1000003_s2_20000_400000.save",       // P-1 stage 2
        "pp1_1000003_b1_20000_n2d7.save",         // P+1 stage 1
        "pp1_1000003_s2_20000_400000_s1.save",    // P+1 stage 2
        "pp1_1000003_b1_20000_s3.save",           // P+1 stage 1, named as before 1.9.4
        "pm1_1000003_b1_80000.save.tmp",          // left by an interrupted write
      };
      const vector<string> spared = {
        "pm1_10000039_b1_20000.save",             // other exponents
        "pm1_100000_b1_20000.save",
        "pp1_1000033_b1_20000_n2d7.save",
        "pm1_1000003.save",                       // not names this program writes
        "pm1_1000003_b1_20000.save.bak",
        "pm1_1000003_b1_20000.saved",
        "old_pm1_1000003_b1_20000.save",
        "pm1_1000003_mine.save",                  // a configured checkpoint_file
        "pm1_1000003_mine.save.tmp",              // ... and its temporary
      };
      bool made = true;
      for (const string& n : doomed) { made = writeRaw(at(n), "x") && made; }
      for (const string& n : spared) { made = writeRaw(at(n), "x") && made; }
      made = filesystem::create_directory(at("pm1_1000003_x.save"), ec) && made;
      // Spelled differently from how the directory listing names them.
      const vector<string> exclude = {at("pm1_1000003_mine.save"),
                                      "./" + DIR + "/../" + DIR + "/pm1_1000003_mine.save.tmp"};
      const DeletedSaves d = deleteSaveFiles(1000003, exclude, DIR);
      bool ok = made && d.files == doomed.size() && d.bytes == doomed.size() && d.failed == 0;
      for (const string& n : doomed) { ok = ok && !filesystem::exists(at(n)); }
      for (const string& n : spared) { ok = ok && filesystem::exists(at(n)); }
      ok = ok && filesystem::is_directory(at("pm1_1000003_x.save"));
      result(ok, "V1 every save-file name of the exponent goes; other exponents, other names,\n"
                 "           a directory and checkpoint_file stay");
    }
    { // V2
      const DeletedSaves none = deleteSaveFiles(1000039, {}, DIR);
      const DeletedSaves one = deleteSaveFiles(1000033, {}, DIR);
      const bool ok = none.files == 0 && none.failed == 0 && one.files == 1
          && !filesystem::exists(at("pp1_1000033_b1_20000_n2d7.save"))
          && filesystem::exists(at("pm1_10000039_b1_20000.save"));
      result(ok, "V2 nothing to delete is not an error; another exponent's turn takes only its own");
    }
    { // V3
      const string name = at("pm1_1000039_b1_20000.save");
      writeRaw(name, "x");
      FILE* held = fopen(name.c_str(), "rb");      // shares read and write, not delete
      printf("     (one WARNING expected:)\n");
      Timer t;
      const DeletedSaves h = deleteSaveFiles(1000039, {}, DIR);
      const double took = t.at();
      if (held) { fclose(held); }
      const bool ok = held && h.files == 0 && h.failed == 1 && filesystem::exists(name)
          && took >= 0.9 && took < 3.0;
      result(ok, "V3 a file another program holds open is retried for a second, then kept with a warning");
    }
    filesystem::remove_all(DIR, ec);
  }

  printf("\n  W. line or config.txt: the line wins wherever it carries a value (applyEntry)\n");
  {
    // Every setting is tested against a config.txt value that CONFLICTS with
    // the line -- a config that agrees with the line cannot tell which one won.
    // That is how the acceptance matrix, pinned to method = pm1 and
    // stages = both, passed through 1.9.10 while `method` still decided what a
    // Pfactor= line ran and `stages = 1` still dropped a line's stage 2.
    Config configured;
    configured.doPM1 = true;                 // method = both
    configured.doPP1 = true;
    configured.pp1Runs = {1, 2, 3};
    configured.b1 = 12345;
    configured.b2 = 0;                       // auto
    configured.stage2Mode = STAGE2_OFF;      // stages = 1
    configured.factoredTo = 70;
    configured.bias = 1.5;

    auto load1 = [](const char* line, WorktodoEntry& out) {
      writeRaw(TEST_FILE, string(line) + "\n");
      vector<WorktodoEntry> v;
      string err;
      const bool ok = loadWorktodo(TEST_FILE, v, err) && v.size() == 1;
      if (ok) { out = v[0]; } else { printf("  FAIL could not load '%s': %s\n", line, err.c_str()); }
      return ok;
    };
    auto result = [&](bool ok, const char* what) {
      if (!ok) { ++fails; }
      printf("     %s  %s\n", ok ? "PASS" : "FAIL", what);
    };

    // One cfg carried from entry to entry, as the queue loop carries it, so a
    // value one entry sets and the next fails to reset shows up as a failure.
    Config cfg = configured;
    WorktodoEntry e;

    bool ok = load1("Pfactor=AABBCCDD00112233445566778899AABB,1,2,4444091,-1,67,1.6,\"8888183\"", e);
    applyEntry(cfg, configured, e);
    result(ok && cfg.exponent == 4444091 && cfg.doPM1 && !cfg.doPP1
              && cfg.b1 == 12345 && cfg.b2 == 0 && cfg.stage2Mode == STAGE2_OFF
              && cfg.factoredTo == 67 && cfg.bias == 1.6 && cfg.testsSaved == 1.6
              && cfg.aid == "AABBCCDD00112233445566778899AABB"
              && cfg.knownFactors == vector<string>{"8888183"},
           "W1 Pfactor= under method = both: P-1 only; its TF depth and tests_saved win;"
           " config.txt's b1/b2/stages fill in the bounds it does not carry");

    ok = load1("Pminus1=1,2,4444091,-1,100000,3000000", e);
    applyEntry(cfg, configured, e);
    result(ok && cfg.doPM1 && !cfg.doPP1
              && cfg.b1 == 100000 && cfg.b2 == 3000000 && cfg.stage2Mode == STAGE2_AUTO
              && cfg.factoredTo == 70 && cfg.bias == 1.5 && cfg.testsSaved == 0
              && cfg.aid.empty() && cfg.knownFactors.empty(),
           "W2 Pminus1= with B2 > B1 under stages = 1: its own bounds, stage 2 left to them;"
           " nothing kept from W1");

    ok = load1("Pplus1=1,2,4444091,-1,100000,3000000,2,72", e);
    applyEntry(cfg, configured, e);
    result(ok && !cfg.doPM1 && cfg.doPP1 && cfg.pp1Runs == vector<u32>{2}
              && cfg.b1 == 100000 && cfg.b2 == 3000000 && cfg.stage2Mode == STAGE2_AUTO
              && cfg.factoredTo == 72,
           "W3 Pplus1= under method = both, stages = 1: P+1 only, its nth_run the one run,"
           " stage 2 left to its bounds");

    Config both = configured;
    both.stage2Mode = STAGE2_ON;             // stages = both
    ok = load1("Pminus1=1,2,4444091,-1,100000,0", e);
    applyEntry(cfg, both, e);
    result(ok && cfg.b1 == 100000 && cfg.b2 == 100000 && cfg.stage2Mode == STAGE2_AUTO,
           "W4 Pminus1= with B2 = 0 under stages = both: B2 == B1, stage 1 alone");

    ok = load1("4444091", e);
    applyEntry(cfg, configured, e);
    result(ok && cfg.doPM1 && cfg.doPP1 && cfg.pp1Runs == vector<u32>{1, 2, 3}
              && cfg.b1 == 12345 && cfg.b2 == 0 && cfg.stage2Mode == STAGE2_OFF
              && cfg.factoredTo == 70 && cfg.bias == 1.5 && cfg.testsSaved == 0
              && cfg.aid.empty() && cfg.knownFactors.empty() && !cfg.b2StartIgnored,
           "W5 bare exponent after those: config.txt's method, runs, bounds, stages,"
           " TF depth and bias, all back");

    ok = load1("Pminus1=1,2,4444091,-1,100000,3000000,73,200000", e);
    applyEntry(cfg, configured, e);
    result(ok && cfg.factoredTo == 73 && cfg.b2StartIgnored && cfg.ignoredB2Start == 200000,
           "W6 Pminus1='s sieve_depth wins; its B2_start is carried, to be warned about");

    ok = load1("Pfactor=1,2,4444091,-1,67,0", e);
    applyEntry(cfg, configured, e);
    const bool zeroSaved = ok && cfg.bias == 1.5 && cfg.testsSaved == 0;
    Config autoTf = configured;
    autoTf.factoredTo = 0;                   // factored_to = auto
    ok = load1("4444091", e);
    applyEntry(cfg, autoTf, e);
    result(zeroSaved && ok && cfg.factoredTo == DEFAULT_FACTORED_TO,
           "W7 tests_saved 0 leaves config.txt's bias; factored_to = auto falls to the default");

    // The other value that counts as not given: a sieve_depth (or a Pplus1=
    // line's how_far_factored) outside 1..127 or not a number. The line is
    // still accepted, and config.txt's factored_to fills in.
    bool notGiven = true;
    for (const char* line : {"Pminus1=1,2,4444091,-1,100000,3000000,0",
                             "Pminus1=1,2,4444091,-1,100000,3000000,128",
                             "Pminus1=1,2,4444091,-1,100000,3000000,abc",
                             "Pplus1=1,2,4444091,-1,100000,3000000,1,200"}) {
      notGiven = load1(line, e) && notGiven;
      applyEntry(cfg, configured, e);
      notGiven = notGiven && cfg.factoredTo == 70;
    }
    result(notGiven, "W8 a TF depth outside 1..127, or not a number, counts as not given:"
                     " config.txt's factored_to");
  }

  filesystem::remove(TEST_FILE);
  filesystem::remove(string(TEST_FILE) + ".tmp");

  printf("\n%s\n", fails ? "worktodo: FAILED" : "worktodo: all tests passed");
  return fails ? 1 : 0;
}
