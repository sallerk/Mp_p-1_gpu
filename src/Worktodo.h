// Copyright (C) Mp_p-1_gpu
//
// worktodo.txt: the exponent queue. One entry per line, top to bottom,
// processed in order; a line starting with '#' is a comment and blank lines
// are ignored. Unlike in config.txt, a '#' after an entry does not start a
// comment: the line is malformed. A bare integer is this program's own
// shorthand for "factor M_p, everything else from config.txt".
//
// A line can also be a Pfactor=, Pminus1= or Pplus1= assignment, the shape
// AutoPrimeNet (https://github.com/tdulcet/AutoPrimeNet) and Prime95 itself
// write. Such a line carries its own k,b,n,c (validated as a Mersenne
// number: k=1, b=2, c=-1), and Pminus1=/Pplus1= carry their own B1/B2, used
// whenever present -- a Pfactor= line or a bare exponent has none and falls
// back to config.txt's own b1/b2 (auto by default). Any of them may also
// carry an assignment ID and known factors, echoed back into results.txt so
// AutoPrimeNet's own upload step stays consistent with what PrimeNet expects.
//
// Where a line carries a value -- the method its keyword names, B1/B2, the
// trial-factoring depth, tests_saved, nth_run -- THE LINE WINS over
// config.txt, without exception; config.txt fills in only what the line
// leaves out. A bare exponent carries nothing but itself and runs entirely on
// config.txt. See applyEntry below.
//
// This program never talks to PrimeNet itself; AutoPrimeNet is a separate
// process that reads/writes these same two files.

#pragma once

#include "common.h"

#include <map>
#include <optional>
#include <string>
#include <vector>

class FileLock;
struct Config;

struct WorktodoEntry {
  u32 exponent = 0;
  u32 lineNo = 0;   // physical line in the file, used to remove exactly this entry
  std::string line; // its text, trimmed -- for messages that ask a person to act on it

  // Which method this entry demands. Every assignment keyword names one --
  // Pfactor= and Pminus1= mean P-1, Pplus1= means P+1 -- and then ONLY that
  // one runs, whatever config.txt's `method` says: the assignment is an
  // instruction, not a hint. Before 1.9.3 the keyword was parsed and then
  // ignored, so `method = both` ran a P+1 attempt against a Pminus1=
  // assignment: work the assignment never asked for, and a "worktype":"P+1"
  // line written to results.txt for a P-1 assignment. Pfactor= went on
  // deferring to config.txt until 1.9.11, on the reasoning that it asks for
  // "enough factoring", not for one method -- but PrimeNet issues it as a P-1
  // assignment, and `method = both` ran three P+1 runs ahead of the P-1 it
  // asked for.
  //
  // Only a bare exponent names no method, and it uses config.txt's.
  enum Method { FROM_CONFIG, PM1_ONLY, PP1_ONLY };
  Method method = FROM_CONFIG;

  // Set only by an assignment line; a bare-integer line leaves every field
  // below at its default.
  std::string aid;                        // "" == none (32 hex chars in the file)

  bool hasAssignedBounds = false;         // true for Pminus1= and Pplus1=
  u64 assignedB1 = 0;
  u64 assignedB2 = 0;

  // Pminus1='s optional B2_start: stage 2 was already walked up to this point
  // elsewhere. Not honored (see Stage2Save.h's extend path -- it needs a
  // local checkpoint to seed from, and there isn't one for externally
  // declared progress); kept only so runOneJob can warn instead of silently
  // redoing work AutoPrimeNet/PrimeNet believe is already covered.
  u64 b2Start = 0;

  bool hasFactoredTo = false;             // how_far_factored (Pfactor) or
                                          // sieve_depth (Pminus1) was present
  u32 factoredTo = 0;                     // bits, floored; same range as Config::factoredTo

  // Pplus1='s nth_run, which selects the starting point exactly as it does
  // in Prime95: 1 is 2/7, 2 is 6/5, 3 and above a random pair. See Pp1Start
  // in PM1.h. 0 = absent.
  u32 pp1NthRun = 0;

  double testsSaved = 0;                  // Pfactor= only; FYI, see Config.h's note
  std::vector<std::string> knownFactors;  // decimal strings, echoed back verbatim
};

// Every valid entry, in file order. A missing file is an EMPTY queue, not an
// error -- there is nothing malformed about not having started a queue yet.
// A malformed non-comment, non-blank line is a hard error (out is left in
// whatever state it reached, but should not be used) -- same fail-fast
// philosophy as loadConfig: a typo (or an unsupported worktodo keyword, e.g.
// PRP= -- this program only factors) should stop the run, not silently
// vanish from the queue.
//
// Both functions below hold path + ".lck" while they touch the file (see
// FileLock.h), as AutoPrimeNet does whenever it edits it. If Ctrl-C ends the
// wait for that lock they return false with *interrupted set, having done
// nothing.
bool loadWorktodo(const std::string& path, std::vector<WorktodoEntry>& out,
                  std::string& err, bool* interrupted = nullptr);

// Removes exactly this entry's line, atomically (temp file + rename). Before
// removing, re-reads that physical line and confirms it still parses to the
// same exponent (and, if the original entry had one, the same aid) --
// guards against the file having been hand-edited, or reissued by
// AutoPrimeNet under a new assignment, between load and consume. On any
// mismatch or I/O failure, returns false with err set and the file is left
// untouched. `alreadyHeld`, if it holds path's lock, is used instead of
// taking it again. `left`, on success, receives the entries still queued,
// read under the same lock -- fresher than anything loaded before the job.
bool consumeWorktodoEntry(const std::string& path, const WorktodoEntry& entry,
                          std::string& err, bool* interrupted = nullptr,
                          const FileLock* alreadyHeld = nullptr,
                          std::vector<WorktodoEntry>* left = nullptr);

// The entry's own line as it reads now -- the line consumeWorktodoEntry would
// remove: the same physical line, the same exponent, and the same ID if the
// entry had one -- or nullopt if it has become something else, or the file
// cannot be read. The caller holds path's lock. A line that had no ID may have
// one now: AutoPrimeNet registers such a Pfactor=/Pminus1= line with PrimeNet
// and writes the ID it got into the line, under that lock, also while the
// entry's job runs. runOneJob reads the line before writing each result, so
// the result carries that ID.
std::optional<WorktodoEntry> rereadEntryLocked(const std::string& path,
                                               const WorktodoEntry& entry);

// ---- runs already reported for an unfinished entry -------------------------
// One entry can write several result lines: one per P+1 run, then P-1's. A
// restart used to replay the whole entry, and every run that had already
// finished skipped to its gcd from the complete checkpoint and wrote its line
// AGAIN -- new timestamp, so AutoPrimeNet sent it to PrimeNet a second time.
// The same happened after Ctrl-C while waiting to remove a finished line.
//
// reportedPath(worktodo_file), normally worktodo.txt.reported, records each
// run the moment its line is in the results file, and a restart skips what is
// recorded. One line per run:
//     <exponent> <assignment ID, or -> <run> <B1> <B2> <F|NF>
// run being "P-1" or "P+1/<n>", the bounds its targets (B2 = B1 without a
// stage 2). Keyed on the bounds and the exact ID, a line left behind -- a
// crash before the entry's cleanup -- can only ever skip a computation whose
// result is already in the results file.
std::string reportedPath(const std::string& worktodoFile);

class ReportedRuns {
public:
  // Loads the recorded runs of one entry (exponent + aid, "" = none). A
  // missing file is an empty record.
  ReportedRuns(std::string path, u32 exponent, std::string aid);

  // nullopt if the run was not reported at these bounds; otherwise whether
  // its result was a factor.
  std::optional<bool> find(const std::string& run, u64 b1, u64 b2) const;

  // Records a reported run: in memory first, so a run listed twice in one
  // job is skipped even if the file cannot be written, then appended to the
  // file. Never throws; false, after a warning, if the file write failed.
  bool add(const std::string& run, u64 b1, u64 b2, bool factor);

  // For a result deliberately left unrecorded (see runOneJob's mustAppend).
  void leftUnrecorded() { incomplete = true; }

  // Records added from now on carry this ID, as the results they stand for
  // do: for an entry that had none and was given one while it ran
  // (rereadEntryLocked). A restart loads the line with its ID and looks for
  // its runs under it.
  void adoptAid(std::string id) { aid = std::move(id); }

  // Whether every result written so far is recorded, i.e. a restart would
  // skip all of them.
  bool allRecorded() const { return !incomplete; }

private:
  std::string path;
  u32 exponent;
  std::string aid;
  std::map<std::string, bool> done;   // "<run> <b1> <b2>" -> factor
  bool incomplete = false;
};

// After an entry is consumed: drops its own recorded runs (even if an
// identical entry is still queued -- that one has to run for itself), and any
// whose exponent + ID no longer appears in `left`. Deletes the file once it
// holds nothing. A failure is only a warning: what is left behind can only
// skip work already reported.
void forgetReported(const std::string& path, u32 exponent, const std::string& aid,
                    const std::vector<WorktodoEntry>& left);

// Which B1/B2 a queued entry actually runs at: the entry's own assigned
// bounds (Pminus1=, Pplus1=) whenever it has them, else whatever config.txt
// says (configuredB1/B2 -- 0 means "auto", same meaning it always has).
// Pulled out of the queue loop in main.cpp so this precedence decision --
// changed twice already in one session -- has one place to test instead of
// none.
struct ResolvedBounds { u64 b1, b2; };
ResolvedBounds resolveBounds(const WorktodoEntry& entry, u64 configuredB1, u64 configuredB2);

// The settings one queued entry runs under: config.txt's, as loaded
// (`configured`), with everything the line itself carries taking precedence.
// THE LINE ALWAYS WINS; config.txt fills in only what the line leaves out:
//   method       Pfactor= and Pminus1= run P-1 only, Pplus1= P+1 only
//   pp1_runs     a Pplus1= line's nth_run replaces the list
//   b1, b2       a Pminus1=/Pplus1= line's own (resolveBounds)
//   stages       a line with its own B1/B2 runs stage 2 exactly when B2 > B1
//   factored_to  the line's how_far_factored or sieve_depth, when in range
//   bias         a Pfactor= line's tests_saved, when non-zero
// and the entry's identity: exponent, AID, known factors, B2_start. Every one
// of those fields is set afresh from `configured` or the line, never left
// over from the previous entry. The queue loop and the --bounds/--tune peek
// both call this, so both work from the same settings (and --bounds then plans
// with the run's own code, planJob in main.cpp).
void applyEntry(Config& cfg, const Config& configured, const WorktodoEntry& entry);

// Self-test: round-trip parsing (bare entries, Pfactor=/Pminus1= assignments,
// comments, blank lines, order), consumeWorktodoEntry and rereadEntryLocked
// correctness, malformed-
// line and missing-file handling, the no-trailing-newline-on-the-last-line
// edge case, the lock shared with AutoPrimeNet, the reported-runs record,
// deleting a finished job's save files, and which of line and config.txt
// wins for each setting (applyEntry). No GPU.
int runWorktodoTests();
