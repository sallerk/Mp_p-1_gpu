#!/usr/bin/env python3
"""Hand every results.txt line the results self-test writes to AutoPrimeNet's
own parser, offline.

    python -I tools/apncheck.py <Mp_p-1_gpu.exe> <autoprimenet.py> [results.txt ...]

1.9.10 and 1.9.11 wrote a "status":"C" line for a divisor they could not
split. --selftest=results checked that line field by field and passed it;
mersenne.org refused it, and AutoPrimeNet 2.0.2 would not send it. The
self-test can only hold the lines to this program's own idea of the format.
This holds them to a program that reads them:

1. Runs `<exe> --selftest=results` in a new temporary folder, with
   MP_SELFTEST_RESULT_LINES naming a file there, so every line the test
   writes is appended to it. The self-test must pass, and the file must hold
   as many lines as the test says it appended. An exe from before that
   variable (1.9.12 and older) appends nothing, and is reported as such.
2. Loads autoprimenet.py without running it: its source up to the final
   main() call, with --workdir set to the temporary folder, because its
   module-level code parses the command line, reads its .ini files and takes
   its ~lock and log there. Nothing here contacts a server: parse_result goes
   to the network only to announce a new Mersenne prime.
3. Hands each line to AutoPrimeNet's parse_result, as its report pass does.
   A line passes when it is not refused, its result type matches its
   worktype and status, and nothing is logged at WARNING or above --
   AutoPrimeNet warns, for one, about a factor that does not divide.
4. Two controls, both made from the first status "F" line. In 1.9.11's
   status "C" shape it must be refused; with its factor replaced by a number
   that does not divide M_p, it must draw a warning. A check that could never
   fail would pass without them.

Every JSON line of each extra results.txt is checked the same way, so lines
from real runs can be held to it too.

Exit status is 0 only if every line passed and both controls behaved.
"""
import contextlib
import io
import json
import logging
import os
import re
import shutil
import subprocess
import sys
import tempfile

LINES_VAR = "MP_SELFTEST_RESULT_LINES"


def selftest_lines(exe, work):
    """The lines --selftest=results writes, from the file it appends them to."""
    path = os.path.join(work, "selftest-lines.txt")
    env = dict(os.environ)
    env[LINES_VAR] = path
    p = subprocess.run([exe, "--selftest=results"], cwd=work, env=env,
                       stdin=subprocess.DEVNULL, capture_output=True, text=True,
                       errors="replace", timeout=600)
    out = p.stdout + p.stderr
    if p.returncode != 0:
        sys.exit(f"--selftest=results failed, exit code {p.returncode}:\n{out[-3000:]}")
    m = re.search(r"(\d+) result line\(s\) appended to", out)
    if not m:
        sys.exit(f"{exe}: its --selftest=results does not know {LINES_VAR}; it "
                 "predates this check (1.9.12 and older), so it has no lines to give")
    with open(path, encoding="utf-8") as f:
        lines = [ln.rstrip("\n") for ln in f if ln.strip()]
    if not lines or len(lines) != int(m.group(1)):
        sys.exit(f"the self-test says it appended {m.group(1)} line(s), "
                 f"but {path} holds {len(lines)}")
    banner = next((ln.strip() for ln in out.splitlines() if "Mp_p-1_gpu" in ln), exe)
    return lines, banner


def load_autoprimenet(path, work):
    """autoprimenet.py's namespace, without running it. It calls main() at
    module level rather than under `if __name__ == "__main__"`, so the source
    is cut off before that call; everything above it runs, in `work`."""
    with open(path, encoding="utf-8") as f:
        src = f.read()
    head, sep, tail = src.rpartition("\nmain()\n")
    if not sep or tail.split("\n", 1)[0].strip() != "sys.exit(0)":
        sys.exit(f"{path} does not end in main() and sys.exit(0): not a layout "
                 "this check knows, so it needs updating for this AutoPrimeNet")
    ns = {"__name__": "autoprimenet_offline", "__file__": path}
    argv, sys.argv = sys.argv, [path, "--workdir", work]
    quiet = io.StringIO()       # its console logging, which this report replaces
    try:
        with contextlib.redirect_stdout(quiet), contextlib.redirect_stderr(quiet):
            exec(compile(head + "\n", path, "exec"), ns)
    except SystemExit as e:
        sys.exit(f"AutoPrimeNet's start-up code exited ({e.code}):\n{quiet.getvalue()[-2000:]}")
    finally:
        sys.argv = argv
    for name in ("parse_result", "PRIMENET_AR", "config", "args", "logger"):
        if name not in ns:
            sys.exit(f"{path} has no {name}: not a layout this check knows")
    return ns


class Checker:
    """Lines through AutoPrimeNet's parse_result, with what it logged."""

    def __init__(self, ns, work):
        self.ns, self.work, self.records = ns, work, []
        ar = ns["PRIMENET_AR"]
        self.expect = {("P-1", "F"): ar.P1_FACTOR, ("P-1", "NF"): ar.P1_NOFACTOR,
                       ("P+1", "F"): ar.PP1_FACTOR, ("P+1", "NF"): ar.PP1_NOFACTOR}
        # Result types are plain ints in 2.0.2; an Enum would list __members__.
        members = getattr(ar, "__members__", None) or {
            k: v for k, v in vars(ar).items() if k.isupper() and isinstance(v, int)}
        self.names = {int(v): k for k, v in members.items()}
        records = self.records

        class Collect(logging.Handler):
            def emit(self, rec):
                records.append((rec.levelno, rec.getMessage()))

        logger = ns["logger"]
        for lg in {logger, logging.getLogger()}:
            for h in lg.handlers:
                if isinstance(h, logging.StreamHandler) and not isinstance(h, logging.FileHandler):
                    h.setLevel(logging.CRITICAL + 1)
        logger.addHandler(Collect())
        # AutoPrimeNet's own log format names the worker
        self.adapter = logging.LoggerAdapter(logger, {"worker": ""})

    def check(self, line):
        """(verdict, detail): "ok", "refused", "type", "warned" or "json"."""
        try:
            j = json.loads(line)
        except ValueError as e:
            return "json", f"not JSON: {e}"
        self.records.clear()
        r = self.ns["parse_result"](self.ns["config"], self.ns["args"], self.adapter,
                                    self.work, 0, "results.txt", line)
        loud = [msg for lvl, msg in self.records if lvl >= logging.WARNING]
        if r is None:
            return "refused", "; ".join(loud) or "refused, with no reason logged"
        got, want = r[3], self.expect.get((j.get("worktype"), j.get("status")))
        if got != want:
            return "type", (f"result type {self.name(got)}, expected "
                            f"{self.name(want) if want is not None else 'none: not F/NF P-1/P+1'}")
        if loud:
            return "warned", "; ".join(loud)
        return "ok", self.name(got)

    def name(self, rtype):
        return self.names.get(int(rtype), str(rtype))


def controls(lines):
    """Two lines that must not pass, both made from the first F line."""
    for ln in lines:
        j = json.loads(ln)
        if j.get("status") == "F" and j.get("factors"):
            old = dict(j)                   # 1.9.11's shape for a divisor it could not split
            old["status"] = "C"
            old["composite"] = old.pop("factors")[0]
            old["note"] = "could not be split into primes"
            bad = dict(j)
            p, q = int(j["exponent"]), int(j["factors"][0]) + 2
            while pow(2, p, q) == 1:
                q += 2
            bad["factors"] = [str(q)]
            return json.dumps(old), json.dumps(bad)
    sys.exit("the self-test wrote no status F line to make the controls from")


def describe(line):
    try:
        j = json.loads(line)
    except ValueError:
        return line[:60]
    extra = [k for k in ("b2", "d", "start", "known-factors", "aid", "user") if k in j]
    nf = len(j.get("factors", []))
    return (f'{j.get("worktype", "?")} {j.get("status", "?"):2} M{j.get("exponent", "?")}'
            f'{f" {nf} factor(s)" if nf else ""}{" + " + ",".join(extra) if extra else ""}')


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    exe, apn = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    extras = [os.path.abspath(a) for a in sys.argv[3:]]
    work = tempfile.mkdtemp(prefix="apncheck_")
    loaded = {}
    keep = False
    try:
        keep = check_all(exe, apn, extras, work, loaded) != 0
        return 1 if keep else 0
    finally:
        if not keep:            # a failed line keeps the folder for a look
            release(loaded.get("ns"))
            shutil.rmtree(work, ignore_errors=True)


def release(ns):
    """Let go of what AutoPrimeNet holds open in the folder: its log, ~lock."""
    if ns is None:
        return
    for lg in {ns["logger"], logging.getLogger()}:
        for h in list(lg.handlers):
            if isinstance(h, logging.FileHandler):
                h.close()
    lock = ns.get("lockfile")
    if lock is not None:
        lock.close()


def check_all(exe, apn, extras, work, loaded):
    lines, banner = selftest_lines(exe, work)
    ns = loaded["ns"] = load_autoprimenet(apn, work)
    chk = Checker(ns, work)
    print(f"{banner}\nAutoPrimeNet {ns.get('VERSION', '?')}, loaded from {apn}\n")

    todo = [("self-test", ln) for ln in lines]
    for path in extras:
        with open(path, encoding="utf-8", errors="replace") as f:
            todo += [(os.path.basename(path), ln.strip()) for ln in f if ln.strip().startswith("{")]
    fails = 0
    for src, ln in todo:
        verdict, detail = chk.check(ln)
        ok = verdict == "ok"
        fails += not ok
        print(f"  {'ok  ' if ok else 'FAIL'}  {src:12} {describe(ln):48} {detail if ok else ''}")
        if not ok:
            print(f"        {verdict}: {detail}\n        {ln}")

    old, bad = controls(lines)
    behaved = 0
    for what, ln, want in (("1.9.11's status C line", old, "refused"),
                           ("a factor that does not divide", bad, "warned")):
        verdict, detail = chk.check(ln)
        good = verdict == want
        behaved += good
        print(f"\n  control {'ok  ' if good else 'FAIL'}  {what}: {verdict} -- {detail}")

    print(f"\n{len(todo)} line(s) checked, {fails} failed; controls {behaved}/2 behaved")
    if fails or behaved != 2:
        print(f"(AutoPrimeNet's log and the self-test's files are kept in {work})")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
