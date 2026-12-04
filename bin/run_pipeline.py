#!/usr/bin/env python3
"""Build the references and run the first breseq pass for every pending pair, unattended.

  env/bin/python bin/run_pipeline.py            # run until nothing is left (or STOP)
  env/bin/python bin/run_pipeline.py --status   # progress, jobs running, disk
  touch build/STOP                              # finish the jobs in flight, start nothing new, exit
  touch build/PAUSE                             # start no new breseq batch (builds go on); rm to resume

It keeps up to --builds reference builds (bin/make_reference.py, ISEScan) and one breseq batch
(bin/residuals.py run, up to --batch pairs) going at once. It picks up work that is already running
(a build or a breseq run started by hand or by an earlier runner) instead of starting it twice.

It runs every pending test: each batch is one kind of test (bin/residuals.py run --reads TYPE),
the kind with the most tests waiting. References are built for any pending assembly that has none, whatever its first
test (a long-read-only assembly has no Illumina test).

Rules:
- Only rows with status `pending` are touched, never the accessions in HANDS_OFF (being curated
  by hand), and never a row whose status was set by hand.
- Each pair gets at most --attempts tries at each step; tries are counted in build/pipeline-attempts.csv
  (one line per try, `build <GCA>`, `breseq <GCA>` for an Illumina test or `breseq-<type> <GCA>`), so
  a restarted runner remembers them.
- After each breseq batch, the BAMs of pairs with more than --keep-bam-max residuals are deleted
  (they are clearly not usable as they are); html/, gd/ and summary.json are always kept.
- Disk: no new batch starts if build/ plus dcasm/ would pass --max-gb, or free space would
  drop below --min-free-gb, counting about --per-pair-gb of transient reads per pair. When even a
  batch of 2 does not fit, the runner stops starting batches and says so in the log.

Everything it does is logged to build/pipeline.log.
"""

import argparse
import csv
import os
import subprocess
import sys
import time

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PY = os.path.join(REPO, "env", "bin", "python")
LOG = os.path.join(REPO, "build", "pipeline.log")
ATTEMPTS = os.path.join(REPO, "build", "pipeline-attempts.csv")
STOP = os.path.join(REPO, "build", "STOP")
PAUSE = os.path.join(REPO, "build", "PAUSE")
def work_dir(test_reads):
    """As bin/residuals.py work_dir."""
    return os.path.join(REPO, "build", "residuals" if test_reads == "illumina" else "residuals-" + test_reads)


def gd_file(r):
    return os.path.join(work_dir(r["test_reads"]), "breseq-references", "gd", r["accession"] + ".gd")


def data_dir(r):
    return os.path.join(work_dir(r["test_reads"]), "breseq-references", "data", r["accession"])


def step(r):
    """The attempts-file name of a row's breseq step."""
    return "breseq" if r["test_reads"] == "illumina" else "breseq-" + r["test_reads"]
HANDS_OFF = {"GCA_052433285.1", "GCA_019263745.1", "GCA_008000835.1", "GCA_018215355.1", "GCA_014892745.1"}


def log(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    with open(LOG, "a") as f:
        f.write(line + "\n")
    print(line, flush=True)


def rows():
    with open(os.path.join(REPO, "assemblies.csv"), newline="") as f:
        return list(csv.DictReader(f))


def attempts():
    out = {}
    if os.path.exists(ATTEMPTS):
        for line in open(ATTEMPTS):
            parts = line.split()
            if len(parts) == 2:
                out[tuple(parts)] = out.get(tuple(parts), 0) + 1
    return out


def record_attempt(step, accs):
    with open(ATTEMPTS, "a") as f:
        for a in accs:
            f.write(f"{step} {a}\n")


def processes(pattern):
    """{pid: command line} of running processes whose command line matches pattern."""
    r = subprocess.run(["pgrep", "-fl", pattern], capture_output=True, text=True)
    out = {}
    for line in r.stdout.splitlines():
        pid, _, cmd = line.partition(" ")
        # a command line with newlines in it (a shell running a multi-line script) continues on
        # lines that do not start with a pid
        if pid.isdigit():
            out[int(pid)] = cmd
    return out


def running_builds():
    """Accessions whose make_reference.py is running, whoever started it."""
    return {cmd.split()[-1] for cmd in processes(r"bin/make_reference.py GCA_").values()}


def breseq_busy():
    if processes(r"bin/residuals.py run") or processes(r"snakemake.*predict-mutations-breseq"):
        return True
    import glob
    return any(os.listdir(d) for d in glob.glob(os.path.join(REPO, "build", "residuals*", ".snakemake", "locks"))
               if os.path.isdir(d))


def used_gb():
    r = subprocess.run(["du", "-sk", "build", "dcasm"], cwd=REPO, capture_output=True, text=True)
    return sum(int(l.split()[0]) for l in r.stdout.splitlines()) / 1024 ** 2


def free_gb():
    st = os.statvfs(REPO)
    return st.f_bavail * st.f_frsize / 1024 ** 3


SRA_RUNS_CACHE = os.path.join(REPO, ".cache", "sra_runs.json")
_RUN_BASES = None


def illumina_gb(r):
    """Gb of bases in the runs a row's test uses, from find_assemblies.py's SRA cache (0 if unknown)."""
    global _RUN_BASES
    if _RUN_BASES is None:
        try:
            import json
            with open(SRA_RUNS_CACHE) as f:
                _RUN_BASES = {x["run_accession"]: int(x["base_count"] or 0)
                              for runs in json.load(f).values() for x in runs}
        except (OSError, ValueError):
            _RUN_BASES = {}
    return sum(_RUN_BASES.get(run, 0) for run in r["test_runs"].split()) / 1e9


def too_deep(r, args):
    """More Illumina bases than --max-coverage times the genome size. Phages are exempt: their
    genomes are small, so even very deep runs are only a few Gb."""
    size = int(r["genome_size"] or 0)
    return r["group"] != "phage" and size > 0 and illumina_gb(r) * 1e9 > args.max_coverage * size


def transient_gb(r, args):
    """Disk a pair needs while its reads are downloaded and trimmed: fastq-dump writes uncompressed
    FASTQ, about 2.5 bytes per base, before it is compressed (never less than --per-pair-gb)."""
    return max(args.per_pair_gb, 2.5 * illumina_gb(r))


def candidates(rs):
    """Pending tests of any kind; an assembly's reference is built once, for all of its rows."""
    return [r for r in rs if r["status"] == "pending" and r["accession"] not in HANDS_OFF]


def needs_build(r):
    return not r["file"]


def needs_breseq(r):
    return r["file"] and not os.path.exists(gd_file(r))


def bam_cleanup(keep_max):
    for r in rows():
        n = r["n_residual"]
        if r["accession"] in HANDS_OFF or not n or int(n) <= keep_max:
            continue
        for f in ("reference.bam", "reference.bam.bai"):
            p = os.path.join(data_dir(r), "data", f)
            if os.path.exists(p):
                os.remove(p)
                log(f"removed {os.path.relpath(p, REPO)} (n_residual {n})")


def status(args):
    rs = rows()
    cand = candidates(rs)
    a = attempts()
    counts = {}
    for r in rs:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    print("assemblies.csv tests: " + ", ".join(f"{v} {k}" for k, v in sorted(counts.items())))
    to_build = list({r["accession"]: r for r in cand if needs_build(r)}.values())
    to_run = [r for r in cand if needs_breseq(r)]
    gave_up_b = [r["accession"] for r in to_build if a.get(("build", r["accession"]), 0) >= args.attempts]
    gave_up_r = [f"{r['accession']} [{r['test_reads']}]" for r in to_run if a.get((step(r), r["accession"]), 0) >= args.attempts]
    held = [(r["accession"], illumina_gb(r)) for r in to_run if too_deep(r, args)]
    by_type = {}
    for r in to_run:
        by_type[r["test_reads"]] = by_type.get(r["test_reads"], 0) + 1
    print(f"pending: {len(to_build)} assemblies need a reference ({len(gave_up_b)} given up), "
          f"{len(to_run)} tests built and waiting for breseq ({len(gave_up_r)} given up)"
          + (" [" + ", ".join(f"{v} {k}" for k, v in sorted(by_type.items())) + "]" if by_type else ""))
    print("building now: " + (" ".join(sorted(running_builds())) or "none"))
    runs = processes(r"bin/residuals.py run")
    print("breseq now: " + ("; ".join(" ".join(c.split()[3:]) for c in runs.values()) or "none"))
    runner = {p: c for p, c in processes(r"python[^ ]* bin/run_pipeline.py").items()
              if p != os.getpid() and "--status" not in c and not c.startswith(("/bin/", "zsh", "bash", "sh "))}
    print("runner: " + (f"running (pid {', '.join(map(str, runner))})" if runner else "not running")
          + ("; STOP file present" if os.path.exists(STOP) else "")
          + ("; PAUSE file present (no new breseq batches)" if os.path.exists(PAUSE) else ""))
    print(f"disk: build/+dcasm/ {used_gb():.1f} GB, {free_gb():.1f} GB free")
    for acc in gave_up_b + gave_up_r:
        print(f"  gave up: {acc}")
    for acc, gb in held:
        print(f"  held (over {args.max_coverage:g}x nominal coverage): {acc} ({gb:.1f} Gb)")


def run(args):
    os.chdir(REPO)
    log(f"runner started (pid {os.getpid()}): builds {args.builds}, batch {args.batch}, "
        f"cores {args.cores}, breseq threads {args.threads}, "
        f"attempts {args.attempts}, max {args.max_gb} GB, min free {args.min_free_gb} GB")
    builds = {}      # accession -> Popen, for builds this runner started
    batch = None     # (Popen, [accessions], log path, test type)
    n_batch = 1
    while os.path.exists(os.path.join(REPO, "build", f"residuals.run{n_batch}.log")):
        n_batch += 1
    disk_stopped = False
    was_paused = False
    while True:
        stopping = os.path.exists(STOP)
        paused = os.path.exists(PAUSE)
        if paused != was_paused:
            log("PAUSE file present: no new breseq batches until it is removed" if paused
                else "PAUSE file removed: breseq batches resume")
            was_paused = paused
        a = attempts()

        # finished builds
        for acc, p in list(builds.items()):
            if p.poll() is not None:
                log(f"build {acc}: exit {p.returncode}")
                del builds[acc]

        # finished breseq batch
        if batch and batch[0].poll() is not None:
            p, accs, logf, btype = batch
            summary = [l.rstrip() for l in open(logf)
                       if l.startswith("  GCA") or "no breseq output" in l or "brefito exited" in l]
            log(f"breseq batch done (exit {p.returncode}), {len(accs)} {btype} tests:\n" + "\n".join(
                s.split("  [breseq")[0] for s in summary))
            bam_cleanup(args.keep_bam_max)
            log(f"disk after batch: build/+dcasm/ {used_gb():.1f} GB, {free_gb():.1f} GB free")
            batch = None

        cand = candidates(rows())
        busy_builds = running_builds()

        # start reference builds (one per assembly, whichever of its rows comes first)
        if not stopping:
            for r in {r["accession"]: r for r in cand}.values():
                if len(busy_builds) >= args.builds:
                    break
                acc = r["accession"]
                if not needs_build(r) or acc in busy_builds or a.get(("build", acc), 0) >= args.attempts:
                    continue
                record_attempt("build", [acc])
                logf = os.path.join(REPO, "build", f"make_reference.{acc}.log")
                builds[acc] = subprocess.Popen([PY, "bin/make_reference.py", acc] + (["--force"] if a.get(("build", acc)) else []),
                                               stdout=open(logf, "w"), stderr=subprocess.STDOUT, cwd=REPO)
                busy_builds.add(acc)
                log(f"build {acc}: started")

        # start a breseq batch
        ready_rows = [r for r in cand if needs_breseq(r) and a.get((step(r), r["accession"]), 0) < args.attempts]
        # one kind of test per batch: the kind with the most tests waiting (Illumina on a tie), so a
        # few tests of one kind trickling in as references are built wait for a full batch instead
        # of each getting a small batch of its own
        kinds = {}
        for r in ready_rows:
            kinds.setdefault(r["test_reads"], []).append(r)
        btype = max(kinds, key=lambda k: (len(kinds[k]), k == "illumina")) if kinds else "illumina"
        ready_rows = kinds.get(btype, [])
        # Runs over --max-coverage nominal coverage are too large to download whole (brefito dumps
        # the full run before anything subsamples it). Such pairs are rejected in assemblies.csv;
        # any left pending are held here as a safeguard, and --status lists them.
        held = [r["accession"] for r in ready_rows if too_deep(r, args)]
        if held and set(held) != set(getattr(run, "_held_logged", [])):
            log(f"holding {len(held)} {btype} test(s) with over {args.max_coverage:g}x nominal coverage: {' '.join(held)}")
            run._held_logged = held
        ready_rows = [r for r in ready_rows if not too_deep(r, args)]
        ready = [r["accession"] for r in ready_rows]
        need = {r["accession"]: transient_gb(r, args) for r in ready_rows}
        # first tries before retries, so a pair that failed once waits for the rest
        ready.sort(key=lambda acc: a.get(("breseq" if btype == "illumina" else "breseq-" + btype, acc), 0))
        building_more = bool(busy_builds) or any(needs_build(r) and a.get(("build", r["accession"]), 0) < args.attempts
                                                 for r in cand)
        if not stopping and not paused and not disk_stopped and batch is None and ready and not breseq_busy():
            used, free = used_gb(), free_gb()
            # as many pairs as fit, by each pair's own read volume, up to --batch
            room = min(args.max_gb - used, free - args.min_free_gb)
            size, total = 0, 0.0
            for acc in ready[:args.batch]:
                if total + need[acc] > room:
                    break
                total += need[acc]
                size += 1
            if size < 2 and not (size == 1 and len(ready) == 1):
                log(f"DISK STOP: build/+dcasm/ {used:.1f} GB, {free:.1f} GB free; no room for a batch of 2. "
                    f"No more breseq batches will start; free space and restart the runner.")
                disk_stopped = True
            elif size >= args.batch or size < len(ready) or not building_more:
                # a full batch (or as many as fit on disk), or no more references coming to fill one
                accs = ready[:size]
                record_attempt("breseq" if btype == "illumina" else "breseq-" + btype, accs)
                logf = os.path.join(REPO, "build", f"residuals.run{n_batch}.log")
                n_batch += 1
                p = subprocess.Popen([PY, "bin/residuals.py", "run", *accs, "--reads", btype, "--cores", str(args.cores),
                                      "--threads", str(args.threads)],
                                     stdout=open(logf, "w"), stderr=subprocess.STDOUT, cwd=REPO)
                batch = (p, accs, logf, btype)
                log(f"breseq batch started: {len(accs)} {btype} tests ({os.path.basename(logf)}): {' '.join(accs)} "
                    f"[build/+dcasm/ {used:.1f} GB, {free:.1f} GB free; needs about {total:.0f} GB while running]")

        # done?
        nothing_running = not builds and batch is None and not running_builds() and not breseq_busy()
        all_ready = [r for r in cand if needs_breseq(r) and a.get((step(r), r["accession"]), 0) < args.attempts
                     and not too_deep(r, args)]
        if nothing_running and (stopping or disk_stopped or (not all_ready and not building_more)):
            reason = "STOP file" if stopping else ("disk limit" if disk_stopped else "nothing left to run")
            log(f"runner exiting: {reason}")
            return
        time.sleep(30)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--status", action="store_true", help="print progress and exit")
    p.add_argument("--builds", type=int, default=3, help="reference builds at once")
    p.add_argument("--batch", type=int, default=8, help="most pairs in one breseq batch")
    p.add_argument("--cores", type=int, default=12,
                   help="brefito --cores for a breseq batch; may exceed the real cores to oversubscribe, "
                        "since a breseq run uses all of its threads for only part of its time")
    p.add_argument("--threads", type=int, default=8, help="breseq threads per run (BRESEQ_THREADS)")
    p.add_argument("--attempts", type=int, default=2, help="tries per pair at each step")
    p.add_argument("--keep-bam-max", type=int, default=10, help="keep BAMs of pairs with at most this many residuals")
    p.add_argument("--max-gb", type=float, default=40.0, help="most disk for build/ plus dcasm/")
    p.add_argument("--min-free-gb", type=float, default=20.0, help="least free disk to leave")
    p.add_argument("--per-pair-gb", type=float, default=3.0, help="least transient disk counted per pair in a batch")
    p.add_argument("--max-coverage", type=float, default=1000.0,
                   help="hold pairs with more nominal Illumina coverage than this; runs are downloaded whole before subsampling")
    args = p.parse_args()
    if args.status:
        return status(args)
    # the runner itself, not a shell whose command line happens to mention it
    others = {pid: c for pid, c in processes(r"python[^ ]* bin/run_pipeline.py").items()
              if pid != os.getpid() and "--status" not in c and not c.startswith(("/bin/", "zsh", "bash", "sh "))}
    if others:
        sys.exit(f"another runner is already running (pid {', '.join(map(str, others))})")
    run(args)


if __name__ == "__main__":
    main()
