#!/usr/bin/env python3
"""
benchmark_samples.py -- run LOStyper on each genome SEPARATELY and record run time and peak memory
================================================================================================

Optional tool (Python 3 standard library only; macOS and Linux). LOStyper itself writes per-sample
run times to timing.tsv; what it cannot measure is memory, because Perl's core modules have no way to
ask. This script runs one LOStyper process per genome, one after another (so the genomes do not
compete for the CPU), and records for each:

    wall_seconds          clock time from starting LOStyper to its exit
    lostyper_seconds      the total LOStyper reports for that genome in its own timing.tsv
                          (a little less than wall_seconds: it leaves out Perl's start-up)
    peak_rss_mb           peak memory (resident set size) of the largest single process in the run.
                          LOStyper starts BLAST and several helper scripts; this is the biggest of
                          them, not their sum.  On a cluster, request at least this much plus a margin.
    exit_status, class_call, call_status

Usage (everything before --genomes is passed to LOStyper unchanged, except -o which is set for you):

    python tools/benchmark_samples.py --out bench/ \\
        -r reference_sequences/reference_orfs_v1.fasta -p reference_sequences/profiles_v1.tab \\
        --novel -i 50 -l 50 \\
        --genomes genomes/G1.fasta genomes/G2.fasta

Results: bench/benchmark.tsv (or --tsv FILE), and the full LOStyper output of each genome in
bench/runs/<genome>/.  Use a few dozen genomes that span your range of sizes and contiguity; the
per-genome times from a normal LOStyper run (timing.tsv) then cover the rest.

Not for production typing: each genome gets its own LOS_summary.tab.  Not tested on Windows (the
memory column is NA there).
"""
import argparse
import csv
import os
import statistics
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))


def peak_mb(ru_maxrss):
    """ru_maxrss is in BYTES on macOS and in KILOBYTES on Linux."""
    return ru_maxrss / (1024 * 1024) if sys.platform == "darwin" else ru_maxrss / 1024


def first_row(path):
    """First data row of a tab-separated file as a dict, or {}."""
    try:
        with open(path, newline="") as fh:
            return next(csv.DictReader(fh, delimiter="\t"), {}) or {}
    except OSError:
        return {}


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if "--genomes" not in argv:
        sys.exit("ERROR: give the genome files after --genomes (see the top of this script)")
    k = argv.index("--genomes")
    left, genomes = argv[:k], argv[k + 1:]
    if not genomes:
        sys.exit("ERROR: no genome files after --genomes")
    ap = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tsv", default=None)
    ap.add_argument("--lostyper", default=os.path.join(HERE, "..", "scripts", "LOStyper"))
    ap.add_argument("--perl", default="perl")
    own, passthrough = ap.parse_known_args(left)
    if "-o" in passthrough or "--output" in passthrough:
        sys.exit("ERROR: do not pass -o; this script sets the output folder for each genome")
    out = os.path.abspath(own.out)
    os.makedirs(os.path.join(out, "runs"), exist_ok=True)
    tsv = own.tsv or os.path.join(out, "benchmark.tsv")

    rows = []
    for g in genomes:
        name = os.path.splitext(os.path.basename(g))[0]
        rundir = os.path.join(out, "runs", name)
        cmd = [own.perl, own.lostyper] + passthrough + ["-o", rundir, g]
        t0 = time.monotonic()
        log = open(os.path.join(out, "runs", name + ".log"), "w")
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
        if hasattr(os, "wait4"):
            _, status, ru = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
            rss = f"{peak_mb(ru.ru_maxrss):.1f}"
        else:                                  # Windows: no per-child memory figure
            proc.wait()
            rss = "NA"
        wall = time.monotonic() - t0
        log.close()
        internal = first_row(os.path.join(rundir, "timing.tsv")).get("total_seconds", "NA")
        summ = first_row(os.path.join(rundir, "LOS_summary.tab"))
        rows.append(dict(genome=name, input_bytes=os.path.getsize(g) if os.path.exists(g) else "NA",
                         wall_seconds=f"{wall:.3f}", lostyper_seconds=internal, peak_rss_mb=rss,
                         exit_status=proc.returncode, class_call=summ.get("class_call", "NA"),
                         call_status=summ.get("call_status", "NA")))
        print(f"{name:40s} {wall:8.2f} s   peak {rss:>8s} MB   exit {proc.returncode}   "
              f"{rows[-1]['class_call']} {rows[-1]['call_status']}")

    fields = ["genome", "input_bytes", "wall_seconds", "lostyper_seconds", "peak_rss_mb", "exit_status", "class_call", "call_status"]
    with open(tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    walls = [float(r["wall_seconds"]) for r in rows]
    rss = [float(r["peak_rss_mb"]) for r in rows if r["peak_rss_mb"] != "NA"]
    bad = [r["genome"] for r in rows if r["exit_status"] != 0]
    print(f"\n{len(rows)} genome(s): total {sum(walls):.1f} s; per genome median {statistics.median(walls):.2f} s, "
          f"min {min(walls):.2f} s, max {max(walls):.2f} s"
          + (f"; peak memory {min(rss):.0f}-{max(rss):.0f} MB" if rss else ""))
    if bad:
        print(f"WARNING: {len(bad)} genome(s) exited with a non-zero status: {', '.join(bad[:5])}")
    print("results:", tsv)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
