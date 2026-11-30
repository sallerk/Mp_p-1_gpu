// Copyright (C) Mp_p-1_gpu

#include "Config.h"

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <string>

using namespace std;

namespace {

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

// True when `v` is a spelling of `want`. Used where the two truth values need
// separate tests rather than one out-parameter.
bool parseBoolValue(const string& v, bool want) {
  bool got = false;
  const string t = lower(v);
  if (t == "1" || t == "true"  || t == "yes" || t == "on")  { got = true; }
  else if (t == "0" || t == "false" || t == "no" || t == "off") { got = false; }
  else { return false; }
  return got == want;
}

bool parseBool(const string& v, bool& out) {
  const string t = lower(v);
  if (t == "1" || t == "true"  || t == "yes" || t == "on")  { out = true;  return true; }
  if (t == "0" || t == "false" || t == "no"  || t == "off") { out = false; return true; }
  return false;
}

} // namespace

bool parseNumber(const string& in, u64& out) {
  string s;
  for (char c : in) { if (c != '_' && c != ',') { s += c; } }
  if (s.empty()) { return false; }

  u64 mult = 1;
  const char last = (char) toupper((unsigned char) s.back());
  if (last == 'K') { mult = 1000; s.pop_back(); }
  else if (last == 'M') { mult = 1000000; s.pop_back(); }
  else if (last == 'G') { mult = 1000000000ull; s.pop_back(); }
  if (s.empty()) { return false; }

  char* end = nullptr;
  const double v = strtod(s.c_str(), &end);
  if (end != s.c_str() + s.size() || v < 0) { return false; }
  out = u64(v * double(mult) + 0.5);
  return true;
}

bool loadConfig(const string& path, Config& cfg, string& err) {
  FILE* f = fopen(path.c_str(), "r");
  if (!f) { err = "cannot open '" + path + "'"; return false; }

  char buf[1024];
  int lineNo = 0;
  while (fgets(buf, sizeof(buf), f)) {
    ++lineNo;
    string line = buf;
    const size_t hash = line.find('#');
    if (hash != string::npos) { line = line.substr(0, hash); }
    line = trim(line);
    if (line.empty()) { continue; }

    const size_t eq = line.find('=');
    if (eq == string::npos) {
      err = "line " + to_string(lineNo) + ": expected key = value";
      fclose(f);
      return false;
    }
    const string key = lower(trim(line.substr(0, eq)));
    const string val = trim(line.substr(eq + 1));
    const string lval = lower(val);

    auto bad = [&](const string& what) {
      err = "line " + to_string(lineNo) + ": " + key + " " + what;
      fclose(f);
      return false;
    };

    u64 n = 0;
    if (key == "exponent") {
      err = "line " + to_string(lineNo)
          + ": exponent moved to worktodo.txt in 1.4 -- put p there instead, one per line";
      fclose(f);
      return false;
    } else if (key == "method") {
      if      (lval == "pm1")  { cfg.doPM1 = true;  cfg.doPP1 = false; }
      else if (lval == "pp1" || lval == "p+1") { cfg.doPM1 = false; cfg.doPP1 = true; }
      else if (lval == "both") { cfg.doPM1 = true;  cfg.doPP1 = true; }
      else { return bad("must be pm1, pp1 or both"); }
    } else if (key == "pp1_runs" || key == "pp1_seeds" || key == "seeds") {
      // "pp1_seeds" is kept as an alias, but the values mean run NUMBERS:
      // 1 = 2/7, 2 = 6/5, 3 = a random pair, and nothing else. An old
      // "pp1_seeds = 3,5,7" is now refused rather than silently meaning
      // something different from what it used to.
      cfg.pp1Runs.clear();
      size_t pos = 0;
      while (pos <= val.size()) {
        const size_t comma = val.find(',', pos);
        const string one = trim(val.substr(pos, comma == string::npos ? string::npos : comma - pos));
        if (!one.empty()) {
          u64 sv = 0;
          if (!parseNumber(one, sv) || sv < 1 || sv > 3) {
            return bad("run numbers must be 1, 2 or 3 (2/7, 6/5, or a random start)");
          }
          cfg.pp1Runs.push_back(u32(sv));
        }
        if (comma == string::npos) { break; }
        pos = comma + 1;
      }
      if (cfg.pp1Runs.empty()) { return bad("needs at least one run number"); }
    } else if (key == "b1") {
      if (lval == "auto") { cfg.b1 = 0; }
      else if (!parseNumber(val, n) || n < 2) { return bad("must be >= 2 or 'auto'"); }
      else { cfg.b1 = n; }
    } else if (key == "b2") {
      if (lval == "auto") { cfg.b2 = 0; }
      else if (!parseNumber(val, n) || n < 2) { return bad("must be >= 2 or 'auto'"); }
      else { cfg.b2 = n; }
    } else if (key == "stages") {
      // Counts a number of stages, so "1" means stage 1 only and "2"/"both"
      // means run both.
      if      (lval == "auto") { cfg.stage2Mode = STAGE2_AUTO; }
      else if (lval == "both" || lval == "2" || lval == "12" || lval == "1+2") {
        cfg.stage2Mode = STAGE2_ON;
      } else if (lval == "1" || lval == "one") {
        cfg.stage2Mode = STAGE2_OFF;
      } else { return bad("must be auto, both, or 1"); }
    } else if (key == "stage2") {
      // A yes/no switch on stage 2, so "1" means ON -- the opposite of what it
      // means to `stages`. Kept as separate keys precisely so neither reads
      // backwards.
      if      (lval == "auto") { cfg.stage2Mode = STAGE2_AUTO; }
      else if (parseBoolValue(lval, true))  { cfg.stage2Mode = STAGE2_ON; }
      else if (parseBoolValue(lval, false)) { cfg.stage2Mode = STAGE2_OFF; }
      else { return bad("must be auto, yes or no"); }
    } else if (key == "stage2_d") {
      if (lval == "auto") { cfg.stage2D = 0; }
      else if (!parseNumber(val, n) || n < 2 || n > 100000 || (n & 1)) {
        return bad("must be an even number 2..100000 or 'auto'");
      } else { cfg.stage2D = u32(n); }
    } else if (key == "stage2_w" || key == "stage2_window") {
      if (lval == "auto") { cfg.stage2W = 0; }
      else if (!parseNumber(val, n) || n < 1 || n > 99) { return bad("must be 1..99 or 'auto'"); }
      else { cfg.stage2W = u32(n); }
    } else if (key == "factored_to" || key == "factoredto") {
      // 0 is the "unset" sentinel, not a value anyone can ask for: telling the
      // bounds model nothing has been trial-factored is a claim, and a false one
      // for any real exponent. "auto" resolves to DEFAULT_FACTORED_TO instead.
      if (lval == "auto") { cfg.factoredTo = 0; }
      else if (!parseNumber(val, n) || n < 1 || n > 127) { return bad("must be 1..127 or 'auto'"); }
      else { cfg.factoredTo = u32(n); }
    } else if (key == "bias") {
      cfg.bias = atof(val.c_str());
      if (!(cfg.bias > 0)) { return bad("must be > 0"); }
    } else if (key == "bounds_tolerance") {
      cfg.boundsTolerance = atof(val.c_str());
      if (!(cfg.boundsTolerance >= 0) || cfg.boundsTolerance > 1) {
        return bad("must be 0..1 (a fraction of expected cost)");
      }
    } else if (key == "fft") {
      cfg.fftSpec = (lval == "auto") ? "" : val;
    } else if (key == "device") {
      cfg.device = (lval == "auto") ? -1 : atoi(val.c_str());
    } else if (key == "worktodo_file") {
      cfg.worktodoFile = val;
    } else if (key == "results_file") {
      cfg.resultsFile = val;
    } else if (key == "username" || key == "user") {
      cfg.username = val;
    } else if (key == "computer_name" || key == "computer") {
      cfg.computerName = val;
    } else if (key == "checkpoint") {
      if (!parseBool(val, cfg.checkpoint)) { return bad("must be 0/1"); }
    } else if (key == "checkpoint_file") {
      cfg.checkpointFile = (lval == "auto") ? "" : val;
    } else if (key == "checkpoint_seconds") {
      if (!parseNumber(val, n)) { return bad("must be a number"); }
      cfg.checkpointSeconds = u32(n);
    } else if (key == "gcd_threads" || key == "cpus" || key == "threads") {
      if (lval == "auto") { cfg.gcdThreads = 0; }
      else if (!parseNumber(val, n) || n > 256) { return bad("must be 0..256 or 'auto'"); }
      else { cfg.gcdThreads = u32(n); }
    } else if (key == "extend") {
      if (!parseBool(val, cfg.extend)) { return bad("must be 0/1"); }
    } else if (key == "keep_save_files") {
      if (!parseBool(val, cfg.keepSaveFiles)) { return bad("must be 0/1"); }
    } else if (key == "wait_for_work") {
      if (!parseBool(val, cfg.waitForWork)) { return bad("must be 0/1"); }
    } else if (key == "wait_poll_seconds") {
      if (!parseNumber(val, n) || n == 0) { return bad("must be > 0"); }
      cfg.waitPollSeconds = u32(n);
    } else if (key == "verify_fft") {
      if (!parseBool(val, cfg.verifyFft)) { return bad("must be 0/1"); }
    } else if (key == "pause_on_exit" || key == "pause") {
      if      (lval == "auto")   { cfg.pauseMode = PAUSE_AUTO; }
      else if (lval == "1" || lval == "true"  || lval == "always" || lval == "yes") { cfg.pauseMode = PAUSE_ALWAYS; }
      else if (lval == "0" || lval == "false" || lval == "never"  || lval == "no")  { cfg.pauseMode = PAUSE_NEVER; }
      else { return bad("must be auto, always or never"); }
    } else if (key == "report_every") {
      if (!parseNumber(val, n) || n == 0) { return bad("must be > 0"); }
      cfg.reportEvery = u32(n);
    } else {
      err = "line " + to_string(lineNo) + ": unknown key '" + key + "'";
      fclose(f);
      return false;
    }
  }
  fclose(f);

  // No exponent requirement here -- exponents come from worktodo.txt, read
  // separately by the driver once this config is loaded. factoredTo's
  // auto-default (0 == pick from exponent) is likewise resolved by the
  // driver per queue entry, not here: this file has no exponent to resolve
  // it against, and different entries can need different defaults.

  // Reject settings that contradict each other rather than silently picking one.
  // A b2 that can never be used almost always means the stages line is not what
  // the user thought it was.
  if (cfg.b2 && cfg.stage2Mode == STAGE2_OFF) {
    err = "b2 is set but stages = 1, so stage 2 would never run";
    return false;
  }
  if (cfg.b1 && cfg.b2 && cfg.b2 <= cfg.b1) {
    err = "b2 must be greater than b1";
    return false;
  }
  if (cfg.stage2W && !cfg.stage2D) {
    err = "stage2_w needs stage2_d as well: the window is measured in halves of D";
    return false;
  }
  // A pinned shape must be able to pair against config.txt's own pinned b1
  // whenever a stage 2 can run against it. stage2_w left unset is 1 -- the
  // check used to skip that case, and the job then threw from inside stage 2,
  // after stage 1. A line's own smaller B1 is not refused here: that job takes
  // an automatic shape instead (planJob, main.cpp).
  if (cfg.stage2D && cfg.stage2Mode != STAGE2_OFF
      && u64(cfg.stage2D) * (cfg.stage2W ? cfg.stage2W : 1) / 2 > (cfg.b1 ? cfg.b1 : ~0ull)) {
    err = "stage2_d * stage2_w / 2 must not exceed b1 (stage2_w counts as 1 when unset)";
    return false;
  }
  return true;
}
