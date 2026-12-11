#!/usr/bin/env python3
"""LOStyper regression tests (offline; Python standard library only).

Requires perl and blastn (BLAST+) on the PATH.   Usage:  python3 tests/run_tests.py

Tests
  version          --version prints the release number
  round_trip       every class profile, rebuilt from its reference ORFs, is typed as itself (call_status MATCH)
  published_loci   the 29 loci in tests/data/published_loci (one reference locus for each of the 21 classes A1-S, four further
                   loci for subtypes B1, B2 and class C, and the loci of classes Z, Vole, Water and X) are typed as expected
                   (90/90 and 50/50). These loci contributed to the reference ORFs: a consistency check, not accuracy.
  mixed_strain     a complete class C locus plus B2-type cassette genes on other contigs and a diverged second waaF
                   -> 1-C, locus taken from the bookend-complete cluster, POTENTIAL_MIXED_STRAIN, 7 unplaced genes
  determinism      the same assembly run three times, and with its contigs in different orders, gives identical output
  no_support       a genome with a single stray LOS gene is UNDETERMINED, not forced into a class
Added in 0.5.3 (portability and reproducibility)
  no_novel_flag            a run without --novel works
  crlf_genome              genome FASTA with Windows line endings gives the same calls
  paths_with_spaces        spaces in the genome name, the input and output folders and the LOStyper folder itself
  no_execute_bit           scripts without the execute bit (zip, Windows checkout, no-exec mount) still run
  table_line_endings       profile and orf_map tables saved with CRLF, CR-only or a BOM give the same results
  no_files_beside_input    the input folder is unchanged after a run (0.5.2 created temporary BLAST database files there
                           during the run and deleted them at the end; concurrent_same_genome catches the clash)
  read_only_input          a read-only input folder gives a clean run
  concurrent_same_genome   four simultaneous runs on one genome are clean and identical
  byte_identical_repeat    two runs produce byte-identical output files
  inputs_recorded          the normalised tables and run_info.txt are written to the output folder
  exit_status              a failing helper step gives a non-zero exit status
Added in 0.5.4 (run-time reporting; no change to any call)
  timing_file              timing.tsv has one row per genome, numeric seconds, and NA for steps that were not run
  timing_skipped_steps     a re-run that re-uses existing outputs reports NA (not 0) for the steps it skipped
  run_info_elapsed         run_info.txt gains finished, elapsed_seconds and summary_step_seconds
  benchmark_helper         tools/benchmark_samples.py runs each genome separately and records time and peak memory
Revision 313 of the reference set (no change to any call of the 35 earlier profiles; profiles 3-Z, 3-Vole, 3-Water and 3-X added with 33 reference ORFs; four loci added to published_loci)
Exit status is 0 only if every test passes. Tests marked (skipped) cannot run on this platform.
"""
import csv, os, random, shutil, subprocess, sys, tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "LOStyper"
REF = ROOT / "reference_sequences" / "reference_orfs_v1.fasta"
PROF = ROOT / "reference_sequences" / "profiles_v1.tab"
PUB = ROOT / "tests" / "data" / "published_loci"
RESULTS = []

def read_fasta(path):
    d, k = {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            k = line[1:]; d[k] = []
        elif k is not None:
            d[k].append(line)
    return {h: "".join(s) for h, s in d.items()}

def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGTacgt", "TGCAtgca"))

def run(fastas, outdir, perid=90, modules=(), novel=True, root=None, prof=None, extra=()):
    shutil.rmtree(outdir, ignore_errors=True)
    r = Path(root) if root else ROOT
    cmd = ["perl", str(r / "scripts" / "LOStyper"), "-r", str(r / "reference_sequences" / "reference_orfs_v1.fasta"),
           "--profiles", str(prof if prof else r / "reference_sequences" / "profiles_v1.tab"), "-o", str(outdir),
           "--perid", str(perid), "-l", str(perid), "-c", "-f"] + (["--novel"] if novel else []) + list(modules) + list(extra) + [str(f) for f in fastas]
    p = subprocess.run(cmd, capture_output=True, text=True)
    rows = []
    summ = Path(outdir) / "LOS_summary.tab"
    if summ.exists():
        L = list(csv.reader(open(summ), delimiter="\t"))
        # rows whose width differs from the header are malformed (e.g. a table with the wrong line endings): drop them
        # so that the tests report FAIL instead of crashing
        rows = [dict(zip(L[0], r)) for r in L[1:] if len(r) == len(L[0])]
    return rows, p

def record(name, ok, detail=""):
    RESULTS.append((name, ok, detail))
    print("%-5s %-34s %s" % ("PASS" if ok else "FAIL", name, detail))

def skipped(name, why):
    print("%-5s %-34s %s" % ("SKIP", name, why))

def calls(rows):
    return {x.get("cluster_name"): (x.get("class_call"), x.get("call_status"), x.get("cluster_orfs")) for x in rows}

def read_or_empty(path):
    try:
        return Path(path).read_text()
    except OSError:
        return ""

def is_root():
    return hasattr(os, "geteuid") and os.geteuid() == 0

REFSEQ = read_fasta(REF)
BYORF = {}
for h, s in REFSEQ.items():
    BYORF.setdefault(h.split(":")[0], s)

def spacer(rng, n=150):
    return "".join(rng.choice("ACGT") for _ in range(n))

def build_locus(orf_ids, rng):
    seq = ""
    for o in orf_ids:
        seq += spacer(rng) + BYORF[o]
    return seq + spacer(rng)

def orfs_of_profile(row, cols):
    return sorted([c for c, v in zip(cols, row[1:]) if v == "1"], key=int)

def write_fa(path, contigs):
    with open(path, "w") as f:
        for name, seq in contigs:
            f.write(">%s\n%s\n" % (name, seq))

def mutate(seq, frac, rng):
    s = list(seq)
    for i in rng.sample(range(len(s)), int(len(s) * frac)):
        s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
    return "".join(s)

def main():
    for tool in ("perl", "blastn"):
        if shutil.which(tool) is None:
            sys.exit("ERROR: %s not found on PATH (see environment.yml)" % tool)
    tmp = Path(tempfile.mkdtemp(prefix="lostyper_tests_"))
    rng = random.Random(9)

    # --- version ---
    p = subprocess.run(["perl", str(SCRIPT), "--version"], capture_output=True, text=True)
    ver = (ROOT / "VERSION").read_text().strip()
    record("version", p.stdout.strip() == "LOStyper v" + ver, p.stdout.strip())

    # --- round trip over all profiles ---
    rows_ = [l.rstrip("\n").split("\t") for l in open(PROF)]
    cols = rows_[0][1:]
    fa_dir = tmp / "roundtrip"; fa_dir.mkdir()
    names = []
    for r in rows_[1:]:
        write_fa(fa_dir / (r[0] + ".fasta"), [(r[0], build_locus(["orf" + o for o in orfs_of_profile(r, cols)], rng))])
        names.append(r[0])
    res, p = run([fa_dir / (n + ".fasta") for n in names], tmp / "out_rt", 90)
    got = {x["cluster_name"]: x for x in res}
    bad = [n for n in names if n not in got or got[n]["assigned_group"] + "-" + got[n]["assigned_profile"] != n or got[n]["call_status"] != "MATCH"]
    record("round_trip", not bad and not p.stderr, "%d/%d profiles typed as themselves with MATCH%s" % (len(names) - len(bad), len(names), (" ; bad: " + ",".join(bad)) if bad else ""))

    # --- published loci ---
    exp = [l.rstrip("\n").split("\t") for l in open(PUB / "expected_calls.tsv")][1:]
    for perid, col in ((90, 1), (50, 2)):
        res, p = run([PUB / e[0] for e in exp], tmp / ("out_pub%d" % perid), perid)
        got = {x["cluster_name"]: x for x in res}
        bad = []
        for e in exp:
            n = e[0][:-6]
            if n not in got or got[n]["assigned_group"] + "-" + got[n]["assigned_profile"] != e[col]:
                bad.append(n)
        record("published_loci_%d_%d" % (perid, perid), not bad and not p.stderr, "%d/%d as expected%s" % (len(exp) - len(bad), len(exp), (" ; bad: " + ",".join(bad)) if bad else ""))

    # --- mixed strain (synthetic) ---
    rowC = [r for r in rows_[1:] if r[0] == "1-C"][0]
    c_orfs = ["orf" + o for o in orfs_of_profile(rowC, cols)]
    b2_cassette = ["orf502", "orf602", "orf7", "orf8", "orf9", "orf522", "orf10"]
    contig1 = build_locus(c_orfs, rng)
    contig2 = build_locus(b2_cassette, rng)
    contig3 = spacer(rng, 400) + mutate(BYORF["orf13"], 0.04, rng) + spacer(rng, 400)   # a second, diverged waaF
    order_sets = {"a": [("contig_1", contig1), ("contig_2", contig2), ("contig_3", contig3)],
                  "b": [("contig_3", contig3), ("contig_2", contig2), ("contig_1", contig1)],
                  "c": [("contig_2", contig2), ("contig_3", contig3), ("contig_1", contig1)]}
    mdir = tmp / "mixed"; mdir.mkdir()
    for k, cs in order_sets.items():
        write_fa(mdir / ("mixed_%s.fasta" % k), cs)
    fsig = {}
    for perid in (90, 50):
        res, p = run([mdir / ("mixed_%s.fasta" % k) for k in "abc"], tmp / ("out_mixed%d" % perid), perid)
        got = {x["cluster_name"]: x for x in res}
        ok = len(got) == 3 and not p.stderr
        detail = ""
        for k in "abc":
            x = got.get("mixed_" + k)
            if not x:
                ok = False; continue
            unp = sorted(x["unplaced_orfs"].split(";"), key=lambda v: int(v)) if x["unplaced_orfs"] not in ("NA", "") else []
            ok &= (x["class_call"] == "1-C" and x["locus_basis"] == "bookended_complete_cluster"
                   and unp == sorted(["7", "8", "9", "10", "502", "522", "602"], key=int)
                   and "POTENTIAL_MIXED_STRAIN" in x["locus_flags"] and "orf13" in x["locus_flags"])
        fsig[perid] = {k: tuple(got["mixed_" + k][c] for c in ("class_call", "bookend_status", "locus_basis", "unplaced_orfs", "locus_flags")) for k in "abc" if "mixed_" + k in got}
        record("mixed_strain_%d_%d" % (perid, perid), ok, "class 1-C from the bookend-complete cluster; 7 unplaced genes; POTENTIAL_MIXED_STRAIN with duplicated waaF")
    # --- determinism: contig order and repeated runs ---
    ident = all(len(set(v.values())) == 1 for v in fsig.values())
    sigs = set()
    for rep in range(3):
        res, p = run([mdir / "mixed_a.fasta"], tmp / ("out_rep%d" % rep), 50)
        sigs.add(tuple(res[0][c] for c in ("class_call", "bookend_status", "locus_basis", "unplaced_orfs", "locus_flags", "cluster_orfs")))
    record("determinism", ident and len(sigs) == 1, "identical output for 3 contig orders (90/90 and 50/50) and 3 repeated runs")

    # --- no support for any class ---
    stray = build_locus(["orf76"], rng)
    f1 = tmp / "stray.fasta"; write_fa(f1, [("stray", stray)])
    res, p = run([f1], tmp / "out_stray", 90)
    x = res[0] if res else {}
    record("no_support", x.get("class_call") == "UNDETERMINED" and x.get("call_status") == "UNDETERMINED", "single stray gene -> %s" % x.get("class_call"))


    # ================= added in 0.5.3 =================
    loci = ["class_A_AF215659.fasta", "class_M_EF140720.fasta", "class_N_AY816330.fasta"]
    base_rows, p = run([PUB / l for l in loci], tmp / "base053", 90)
    base = calls(base_rows)
    same = lambda rows, p_: calls(rows) == base and not p_.stderr.strip()

    # --- no --novel ---
    rows, p = run([PUB / loci[0]], tmp / "nonovel", 90, novel=False)
    record("no_novel_flag", p.returncode == 0 and len(rows) == 1 and rows[0]["call_status"] != "", "run without --novel: rc %d, %d summary row(s)" % (p.returncode, len(rows)))

    # --- CRLF genomes ---
    d = tmp / "crlf"; d.mkdir()
    for l in loci:
        (d / l).write_bytes((PUB / l).read_bytes().replace(b"\n", b"\r\n"))
    rows, p = run([d / l for l in loci], tmp / "o_crlf", 90)
    record("crlf_genome", same(rows, p), "Windows line endings in the genome FASTA")

    # --- spaces everywhere ---
    d = tmp / "input dir with spaces"; d.mkdir()
    spaced = []
    for l in loci:
        dst = d / l.replace("class_", "my genome ")
        shutil.copy(PUB / l, dst); spaced.append(dst)
    repo_copy = tmp / "a copy of LOStyper" / "LOStyper"
    shutil.copytree(ROOT / "scripts", repo_copy / "scripts"); shutil.copytree(ROOT / "reference_sequences", repo_copy / "reference_sequences")
    rows, p = run(spaced, tmp / "out dir with spaces", 90, root=repo_copy)
    got = {k.replace("my genome ", "class_"): v for k, v in calls(rows).items()}
    record("paths_with_spaces", got == base and not p.stderr.strip(), "genome names, input/output folders and the LOStyper folder all contain spaces")

    # --- no execute bit ---
    if os.name == "nt":
        skipped("no_execute_bit", "not applicable on Windows")
    else:
        noexec = tmp / "noexec" / "LOStyper"
        shutil.copytree(ROOT / "scripts", noexec / "scripts"); shutil.copytree(ROOT / "reference_sequences", noexec / "reference_sequences")
        for f in (noexec / "scripts").iterdir():
            f.chmod(0o644)
        rows, p = run([PUB / l for l in loci], tmp / "o_noexec", 90, root=noexec)
        record("no_execute_bit", same(rows, p), "helper scripts started through perl, not the shell")

    # --- table line endings and BOM ---
    raw = PROF.read_bytes(); bad = []
    for name, data in (("CRLF", raw.replace(b"\n", b"\r\n")), ("CR only", raw.replace(b"\n", b"\r")), ("BOM+CRLF", b"\xef\xbb\xbf" + raw.replace(b"\n", b"\r\n"))):
        pf = tmp / "profiles_variant.tab"; pf.write_bytes(data)
        rows, p = run([PUB / l for l in loci], tmp / "o_tab", 90, prof=pf)
        if not same(rows, p):
            bad.append(name)
    omap = ROOT / "scripts" / "orf_map.tab"
    refrows, refp = run([PUB / loci[0]], tmp / "o_ref_tabs", 90)
    cdir = tmp / "crlf_tabs"; cdir.mkdir()
    (cdir / omap.name).write_bytes(omap.read_bytes().replace(b"\n", b"\r\n"))
    rows, p = run([PUB / loci[0]], tmp / "o_crlf_tabs", 90, extra=["--orfMap", str(cdir / omap.name)])
    if calls(rows) != calls(refrows) or p.stderr.strip():
        bad.append("orf_map CRLF")
    record("table_line_endings", not bad, "profile table CRLF, CR-only, BOM; orf_map table CRLF%s" % ((" ; failed: " + ", ".join(bad)) if bad else ""))

    # --- nothing written next to the input, and read-only input ---
    d = tmp / "pristine_input"; d.mkdir()
    for l in loci:
        shutil.copy(PUB / l, d / l)
    before = sorted(x.name for x in d.iterdir())
    rows, p = run([d / l for l in loci], tmp / "o_pristine", 90)
    record("no_files_beside_input", sorted(x.name for x in d.iterdir()) == before and same(rows, p), "input folder unchanged after a run")
    if os.name == "nt" or is_root():
        skipped("read_only_input", "needs a non-root POSIX user")
    else:
        d.chmod(0o555)
        rows, p = run([d / l for l in loci], tmp / "o_ro", 90)
        d.chmod(0o755)
        record("read_only_input", same(rows, p), "read-only input folder: same calls, empty stderr")

    # --- concurrent runs on one genome ---
    procs = []
    for i in range(4):
        out = tmp / ("o_conc%d" % i)
        cmd = ["perl", str(SCRIPT), "-r", str(REF), "--profiles", str(PROF), "-o", str(out), "--perid", "90", "-l", "90", "-c", "-f", "--novel", str(PUB / loci[0])]
        procs.append((out, subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)))
    ok = True
    for out, pr in procs:
        so, se = pr.communicate()
        L = list(csv.reader(open(out / "LOS_summary.tab"), delimiter="\t")) if (out / "LOS_summary.tab").exists() else []
        row = dict(zip(L[0], L[1])) if len(L) > 1 else {}
        ok &= (pr.returncode == 0 and not se.strip() and (row.get("class_call"), row.get("call_status")) == base["class_A_AF215659"][:2])
    record("concurrent_same_genome", ok, "4 simultaneous runs on the same genome: clean and identical")

    # --- byte-identical repeat ---
    run([PUB / l for l in loci], tmp / "rep1", 90)
    run([PUB / l for l in loci], tmp / "rep2", 90)
    diffs = []
    for f in sorted((tmp / "rep1").rglob("*")):
        if f.is_file() and f.name not in ("run_info.txt", "timing.tsv"):   # both hold wall-clock times
            g = tmp / "rep2" / f.relative_to(tmp / "rep1")
            if not g.exists() or f.read_bytes() != g.read_bytes():
                diffs.append(str(f.relative_to(tmp / "rep1")))
    record("byte_identical_repeat", not diffs, "%d file(s) differ between two runs%s" % (len(diffs), (": " + ", ".join(diffs[:3])) if diffs else ""))


    # --- inputs recorded ---
    od = tmp / "o_pristine"
    ri = (od / "run_info.txt").read_text() if (od / "run_info.txt").exists() else ""
    record("inputs_recorded", (od / "inputs_used" / "profiles_v1.tab").exists() and ("LOStyper_version\t" + ver) in ri and "md5_profiles" in ri, "inputs_used/ and run_info.txt written")

    # --- exit status ---
    if os.name == "nt" or is_root():
        skipped("exit_status", "needs a non-root POSIX user")
    else:
        broken = tmp / "broken" / "LOStyper"
        shutil.copytree(ROOT / "scripts", broken / "scripts"); shutil.copytree(ROOT / "reference_sequences", broken / "reference_sequences")
        (broken / "scripts" / "cluster_ORFs").chmod(0o000)
        rows, p = run([PUB / loci[0]], tmp / "o_broken", 90, root=broken)
        (broken / "scripts" / "cluster_ORFs").chmod(0o755)
        record("exit_status", p.returncode == 1 and "helper step(s) failed" in p.stdout, "unreadable helper -> exit status %d with a warning" % p.returncode)

    # ================= added in 0.5.4 =================
    # --- timing.tsv: one row per genome, seconds, NA for modules not run ---
    tdir = tmp / "timing"
    run([PUB / l for l in loci[:3]], tdir, 90)
    tl = list(csv.reader(open(tdir / "timing.tsv"), delimiter="\t")) if (tdir / "timing.tsv").exists() else []
    want = ["sample", "input_bytes", "total_seconds", "blast_filter_seconds",
            "cluster_orfs_seconds", "profiler_seconds", "other_seconds"]
    trows = [dict(zip(tl[0], r)) for r in tl[1:]] if tl else []
    ok = bool(tl) and tl[0] == want and len(trows) == 3
    for r in trows:
        try:
            tot = float(r["total_seconds"]); mods = [float(r[c]) for c in want[3:-1] if r[c] != "NA"]
            ok &= tot > 0 and all(m >= 0 for m in mods) and sum(mods) <= tot + 0.005 and float(r["other_seconds"]) >= -0.005
            ok &= all(r[c] != "NA" for c in ("blast_filter_seconds", "cluster_orfs_seconds", "profiler_seconds"))
            ok &= int(r["input_bytes"]) > 0
        except (KeyError, ValueError):
            ok = False
    record("timing_file", ok, "timing.tsv: one row per genome, seconds, NA for steps that were not run")

    # --- run_info.txt: finished, elapsed_seconds, summary_step_seconds ---
    info = {}
    for line in (tdir / "run_info.txt").read_text().splitlines() if (tdir / "run_info.txt").exists() else []:
        k, _, v = line.partition("\t"); info[k] = v
    try:
        el = float(info["elapsed_seconds"]); sm = float(info["summary_step_seconds"])
        ok = "finished" in info and el >= sum(float(r["total_seconds"]) for r in trows) - 0.005 and sm >= 0 and el > 0
    except (KeyError, ValueError):
        ok = False
    record("run_info_elapsed", ok, "run_info.txt: finished, elapsed_seconds >= sum of the sample times, summary_step_seconds")

    # --- a re-run that re-uses existing outputs reports NA for the steps it skipped ---
    p2 = subprocess.run(["perl", str(SCRIPT), "-r", str(REF), "--profiles", str(PROF), "-o", str(tdir), "--novel", str(PUB / loci[0])],
                        capture_output=True, text=True)
    t2 = list(csv.reader(open(tdir / "timing.tsv"), delimiter="\t")) if (tdir / "timing.tsv").exists() else []
    r2 = dict(zip(t2[0], t2[1])) if len(t2) == 2 else {}
    record("timing_skipped_steps", p2.returncode == 0 and bool(r2) and all(r2.get(c) == "NA" for c in ("blast_filter_seconds", "cluster_orfs_seconds", "profiler_seconds")),
           "re-run without -f/-c: BLAST, clustering and profiling steps are NA, not 0")

    # --- benchmark helper: one process per genome, time and peak memory ---
    bdir = tmp / "bench"
    bp = subprocess.run([sys.executable, str(ROOT / "tools" / "benchmark_samples.py"), "--out", str(bdir), "-r", str(REF), "--profiles", str(PROF),
                         "--novel", "--genomes", str(PUB / loci[0]), str(PUB / loci[1])], capture_output=True, text=True)
    bl = list(csv.DictReader(open(bdir / "benchmark.tsv"), delimiter="\t")) if (bdir / "benchmark.tsv").exists() else []
    ok = bp.returncode == 0 and len(bl) == 2
    for r in bl:
        try:
            ok &= float(r["wall_seconds"]) > 0 and r["exit_status"] == "0" and r["class_call"] not in ("", "NA") and float(r["lostyper_seconds"]) <= float(r["wall_seconds"]) + 0.01
            if hasattr(os, "wait4"):
                ok &= float(r["peak_rss_mb"]) > 1
        except (KeyError, ValueError):
            ok = False
    record("benchmark_helper", ok, "2 genomes, one process each: wall time, LOStyper time, peak memory, class call")



    n_ok = sum(1 for r in RESULTS if r[1])
    print("\n%d/%d tests passed" % (n_ok, len(RESULTS)))
    shutil.rmtree(tmp, ignore_errors=True)
    sys.exit(0 if n_ok == len(RESULTS) else 1)

if __name__ == "__main__":
    main()
