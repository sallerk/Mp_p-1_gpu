// Copyright (C) Mp_p-1_gpu
//
// Stage-1 checkpointing.
//
// A stage-1 run is hours long, so losing it to a crash, a reboot or a Ctrl-C is
// the single worst failure mode. The state needed to resume is just the current
// residue plus how far through the exponent's bits we are.
//
// The metadata exists to make a WRONG resume impossible. A residue is only
// meaningful for one (exponent, B1, base, E-construction) combination, and
// reusing one across a change is not a crash -- it silently produces a
// plausible answer that misses factors. That is not hypothetical: the stage-1
// exponent gained its 2*p factor partway through this project's development,
// and any residue saved before that change is worthless after it. So every
// field is compared on load and a mismatch is rejected rather than adapted.

#pragma once

#include "common.h"

#include <string>
#include <vector>

// Bump when the meaning of the residue changes -- a different base, a different
// E construction, anything that makes an old file wrong rather than merely old.
//   1: E = prod q^floor(log_q B1)                 (WRONG: no 2p; never shipped)
//   2: E = 2*p * prod q^floor(log_q B1)           (current)
// The on-disk header also gained a second residue for P+1; the magic was bumped
// with it so older files are rejected cleanly rather than misparsed.
inline constexpr u32 E_FORMAT_VERSION = 2;

struct SaveState {
  u32 exponent = 0;
  u64 b1 = 0;
  u64 eBits = 0;        // bit length of E; cross-checks that E rebuilt identically
  // The bit the ladder last folded in: bits below it are still to do. Counted
  // in E for a fresh stage 1, in R = E(b1)/E(baseB1) for an extension.
  u64 nextBit = 0;
  // 0 means the ladder started from base 3 (a fresh stage 1). Non-zero means
  // an EXTENSION of the completed residue for that B1. A PARTIAL file with
  // this set is a point on R's ladder, not E's, and resuming it needs that
  // base residue too -- so loadState refuses it unless the caller says it
  // will resume it as an extension (runPM1Stage1 does, after checking that
  // the base file still exists and validates).
  u64 baseB1 = 0;
  bool complete = false;  // stage 1 finished for this (exponent, b1)
  u32 base = 3;
  u32 eVersion = E_FORMAT_VERSION;
  Words residue;
  // P+1's Lucas ladder carries the PAIR (V_k, V_{k+1}); both are needed to
  // resume. Empty for P-1.
  Words residue2;
  u32 seed = 0;         // P+1 seed; 0 for P-1
};

// Default path when none is configured.
std::string defaultSavePath(u32 exponent, u64 b1);

// Written via a temp file and rename, so an interrupted write cannot leave a
// corrupt checkpoint in place of a good one.
bool saveState(const std::string& path, const SaveState& s, std::string& err);

// Returns false (with a reason) if the file is missing, corrupt, or describes a
// different job. `want` supplies the values that must match. A partial
// extension (see baseB1) is refused unless acceptPartialExtension is set.
bool loadState(const std::string& path, const SaveState& want, SaveState& out,
               std::string& err, bool acceptPartialExtension = false);

// Once a worktodo entry is finished and its line is gone: deletes every save
// file this program writes for that exponent in `dir` -- pm1_<p>_*.save (stage
// 1 at any B1, extensions included; stage 2 at any B1/B2) and pp1_<p>_*.save
// (every P+1 start, pre-1.9.4 names too), plus any .save.tmp an interrupted
// write left. <p> must match exactly: M1000 never touches M10000's files.
// Regular files only, no recursion, and nothing named in `exclude` (a
// configured checkpoint_file). A file another program holds open is retried
// for a second, then left with a warning.
struct DeletedSaves {
  u32 files = 0;
  u64 bytes = 0;
  u32 failed = 0;
};
DeletedSaves deleteSaveFiles(u32 exponent, const std::vector<std::string>& exclude,
                             const std::string& dir = ".");
