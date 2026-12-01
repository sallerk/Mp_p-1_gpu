// Copyright (C) Mp_p-1_gpu
//
// results.txt: one JSON object per line, the shape PrimeNet accepts and
// Prime95 writes, so the file can be uploaded to mersenne.org's "Manual
// Results" page as-is and read side by side with Prime95's own.
//
// This lives apart from main.cpp for one reason: the exact set of fields, and
// their order, is a compatibility contract with another program, and it has
// been got wrong before -- "seed" where Prime95 writes "start", caught by
// reading Prime95's source rather than by this program noticing anything. In
// its own translation unit the writer can be called by a self-test, which is
// what runResultsTests does: field set, field order, and the values that must
// agree across fields.

#pragma once

#include "common.h"

#include <vector>

struct Config;
struct FoundFactor;
struct Pp1Start;

// Appends one line to cfg.resultsFile describing the outcome of one job.
//
//   worktype  "P-1" or "P+1", verbatim into the line
//   b1, b2    b2 is omitted when it does not exceed b1, which is how a
//             stage-1-only result is spelled
//   factors   what the gcd yielded, known factors already divided out: every
//             one goes into "factors" of one status "F" line, primes and
//             unsplit composites alike (mersenne.org splits composites).
//             Empty means "NF". No other status is ever written.
//   start     P+1's rational starting point, null for P-1
//   stage2D   the stage-2 pairing modulus, 0 when stage 2 did not produce
//             this result (which is how Prime95 decides to omit "d" too).
//             Non-zero on a P-1 line also emits "stage2-fft-length": the
//             two fields mark the same thing, that stage 2 is what ran.
//
// Returns false, after a WARNING, when the file could not be opened, written
// or closed. The job's worktodo entry must then stay queued: consuming it
// would lose the result. Also returns false, after an ERROR and before taking
// the lock or creating the file, when a factor does not divide M_p -- only
// broken gcd code could produce one, and the caller (main.cpp's
// requireDivisors) refuses it first.
bool writeResultJson(const Config& cfg, const char* worktype, u64 b1, u64 b2,
                     const std::vector<FoundFactor>& factors, const Pp1Start* start,
                     u32 stage2D);

// Self-test: the field set and field ORDER of every line shape this program
// can emit, checked against Prime95's. No GPU.
int runResultsTests();
