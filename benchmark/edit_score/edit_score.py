#!/usr/bin/env python3
"""edit_score.py: batmis1 and batmis2 --edit (Levenshtein) against Columba, and --score against
BWA-MEM, Bowtie 2 and Columba, on 150 bp simulated and real reads.

  edit_score.py -c config.yaml <step> [--set NAME] [--kind correct|timing] [--tool RE] [--threads N] [--dry-run]

Steps, in order (each skips what already exists):
  fetch     genomes (config genomes:)
  build     brute_edit and rescore, into <work>/bin
  reads     simulated and real read sets: <set>.correct.fq, <set>.fq (timing), <set>.one.fq
  index     batmis, Columba, bwa and bowtie2 indexes of every genome a read set uses (linked from
            index_from/<genome>/<kind> where that exists, e.g. the paper benchmark's)
  truth     brute_edit on the first referee_reads correctness reads, at the largest K
  run       mapping runs (--kind correct: once, kept as rescored records; timing: one-read runs, then
            repeats, each run sized by benchmark/paper/sizing.py to take about sizing.target_s)
  compare   compare_edit.py / compare_score.py on every read set -> <results>/compare/<set>.json
  report    report.py -> <results>/report.md
  list      the run matrix and what is done
README.md explains the tests and their output.
"""
import argparse, glob, gzip, json, os, re, shutil, signal, socket, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.join(HERE, "..", "paper")
sys.path.insert(0, PAPER)
import sizing as SZ  # noqa: E402


def load_config(path):
    import yaml
    text = re.sub(r"\$\{(\w+)\}", lambda m: os.environ.get(m.group(1), m.group(0)), open(path).read())
    cfg = yaml.safe_load(text)
    if "${" in str(cfg["work"]):
        sys.exit(f"config: work uses an unset environment variable: {cfg['work']}")
    rel = lambda p: p if os.path.isabs(p) else os.path.normpath(os.path.join(HERE, p))
    cfg["results"] = rel(cfg["results"])
    cfg["programs"] = {k: rel(v) for k, v in cfg["programs"].items()}
    if not isinstance(cfg["threads"], list):
        cfg["threads"] = [cfg["threads"]]
    cfg.setdefault("correct_threads", max(cfg["threads"]))
    return cfg


def w(cfg, *p):
    return os.path.join(cfg["work"], *p)


def genome_fa(cfg, g):
    return w(cfg, "genomes", f"{g}.fa")


def idx(cfg, g, kind):
    return w(cfg, "index", g, kind)


def reads_fq(cfg, s, part):  # part: correct | timing | one
    return w(cfg, "reads", f"{s}.{part}.fq")


def count_reads(fq):
    """Reads in a FASTQ file; cached beside it (<fq>.nreads)."""
    cache = fq + ".nreads"
    if os.path.exists(cache) and os.path.getmtime(cache) >= os.path.getmtime(fq):
        return int(open(cache).read())
    with open(fq, "rb") as f:
        n = sum(1 for _ in f) // 4
    try:
        open(cache, "w").write(str(n))
    except OSError:
        pass
    return n


def timing_fq(cfg, s, n):
    """The first n reads of the set's timing reads (the whole file when n covers it): nested
    subsets, so a larger run holds every read of a smaller one."""
    full = reads_fq(cfg, s, "timing")
    if not n or n >= count_reads(full):
        return full
    out = w(cfg, "reads", f"{s}.timing.n{n}.fq")
    if not os.path.exists(out):
        head_fq(full, out, n)
    return out


def truth_tsv(cfg, s):
    return w(cfg, "truth", f"{s}.tsv")


def bin_(cfg, name):
    return w(cfg, "bin", name)


def kmax(cfg):
    return max(cfg["edit_k"] + cfg["score_k"])


def sh(argv, **kw):
    print("+", " ".join(map(str, argv)), file=sys.stderr)
    return subprocess.run([str(a) for a in argv], check=True, **kw)


# ---------------------------------------------------------------- data

def cmd_fetch(cfg, a):
    os.makedirs(w(cfg, "genomes"), exist_ok=True)
    for g, spec in cfg["genomes"].items():
        out = genome_fa(cfg, g)
        if os.path.exists(out):
            continue
        if "url" in spec:
            tmp = out + ".download"
            sh(["curl", "-sSfL", "--retry", "5", "-o", tmp, spec["url"]])
            if spec["url"].endswith(".gz"):
                with gzip.open(tmp, "rb") as i, open(out + ".tmp", "wb") as o:
                    shutil.copyfileobj(i, o, 1 << 24)
                os.remove(tmp)
            else:
                os.rename(tmp, out + ".tmp")
        else:  # contigs of another genome
            want, on = set(spec["contigs"]), False
            with open(genome_fa(cfg, spec["from"]), "rb") as i, open(out + ".tmp", "wb") as o:
                for line in i:
                    if line.startswith(b">"):
                        on = line[1:].split()[0].decode() in want
                    if on:
                        o.write(line)
        os.rename(out + ".tmp", out)


def cmd_build(cfg, a):
    os.makedirs(w(cfg, "bin"), exist_ok=True)
    for name, extra in (("brute_edit", ["-fopenmp"]), ("rescore", [])):
        src, out = os.path.join(HERE, name + ".cpp"), bin_(cfg, name)
        if not os.path.exists(out) or os.path.getmtime(out) < os.path.getmtime(src):
            sh(["g++", "-O3", "-march=native", "-std=c++17", *extra, "-o", out, src])


def head_fq(src, dst, n):
    tmp = f"{dst}.tmp{os.getpid()}"
    with open(src, "rb") as i, open(tmp, "wb") as o:
        for k, line in enumerate(i):
            if k >= 4 * n:
                break
            o.write(line)
    os.rename(tmp, dst)


def cmd_reads(cfg, a):
    os.makedirs(w(cfg, "reads"), exist_ok=True)
    L = cfg["length"]
    for s, spec in selected_sets(cfg, a):
        c, t, one = (reads_fq(cfg, s, p) for p in ("correct", "timing", "one"))
        if "simulate" in spec:
            sim = spec["simulate"]
            base = [sys.executable, os.path.join(PAPER, "simulate_reads.py"), genome_fa(cfg, spec["genome"])]
            opt = ["--length", L, "--mode", sim["mode"], "--max-k", sim.get("max_k", 7),
                   "--random-fraction", sim.get("random_fraction", 0.1)]
            if sim.get("indel_rate"):
                opt += ["--indel-rate", sim["indel_rate"]]
            if not os.path.exists(c):
                sh(base + [c + ".tmp", "--reads", spec["correct_reads"], "--seed", sim.get("seed", 1), *opt])
                os.rename(c + ".tmp", c)
            if spec.get("reads") and not os.path.exists(t):
                sh(base + [t + ".tmp", "--reads", spec["reads"], "--seed", sim.get("seed", 1) + 1000, *opt])
                os.rename(t + ".tmp", t)
        else:
            n = max(spec.get("reads") or 0, spec["correct_reads"])
            full = w(cfg, "reads", f"{s}.all")
            if not os.path.exists(full + f".{L}.fq"):
                sh([sys.executable, os.path.join(PAPER, "prepare_reads.py"), spec["url"], full, "--lengths", L,
                    "--max-reads", n])
            if not os.path.exists(c):
                head_fq(full + f".{L}.fq", c, spec["correct_reads"])
            if spec.get("reads") and not os.path.exists(t):
                head_fq(full + f".{L}.fq", t, spec["reads"])
        if not os.path.exists(one):
            head_fq(c, one, 1)


def genomes_used(cfg):
    return sorted({spec["genome"] for spec in cfg["read_sets"].values()})


def cmd_index(cfg, a):
    th = str(os.cpu_count() or 1)
    P = cfg["programs"]
    for g in genomes_used(cfg):
        if cfg["genomes"][g].get("index") is False:
            continue
        fa = genome_fa(cfg, g)
        steps = {
            "batmis": [P["bwt_build_index"], "-o", idx(cfg, g, "batmis"), fa],
            "columba": [P["columba_build"], "-r", os.path.join(idx(cfg, g, "columba"), g), "-f", fa],
            "bwa": [P["bwa"], "index", "-p", os.path.join(idx(cfg, g, "bwa"), g), fa],
            "bowtie2": [P["bowtie2_build"], "--threads", th, "-q", fa, os.path.join(idx(cfg, g, "bowtie2"), g)],
        }
        for kind, argv in steps.items():
            d = idx(cfg, g, kind)
            src = os.path.join(cfg["index_from"], g, kind) if cfg.get("index_from") else None
            if src and "${" not in src and os.path.isdir(src) and not os.path.lexists(d):
                os.makedirs(os.path.dirname(d), exist_ok=True)
                os.symlink(os.path.abspath(src), d)  # the paper benchmark's index of the same genome
                print(f"index {g}/{kind}: linked to {src}", file=sys.stderr)
            if os.path.islink(d) or os.path.exists(os.path.join(d, ".done")):
                continue
            os.makedirs(d, exist_ok=True)
            sh(argv, cwd=d)
            open(os.path.join(d, ".done"), "w").close()


def cmd_truth(cfg, a):
    os.makedirs(w(cfg, "truth"), exist_ok=True)
    env = dict(os.environ)
    if cfg.get("referee_threads"):
        env["OMP_NUM_THREADS"] = str(cfg["referee_threads"])
    for s, spec in selected_sets(cfg, a):
        out = truth_tsv(cfg, s)
        if not spec.get("referee_reads") or os.path.exists(out):
            continue
        t0 = time.time()
        with open(out + ".tmp", "wb") as o:
            sh([bin_(cfg, "brute_edit"), genome_fa(cfg, spec["genome"]), reads_fq(cfg, s, "correct"), kmax(cfg),
                spec["referee_reads"]], stdout=o, env=env)
        os.rename(out + ".tmp", out)
        json.dump({"reads": spec["referee_reads"], "k": kmax(cfg), "wall_s": time.time() - t0},
                  open(out + ".json", "w"))


# ---------------------------------------------------------------- tools and runs
# Each tool: modes, whether it takes K, the rescoring schemes of its correctness runs.

def tools(cfg):
    S = cfg["schemes"]
    t = {}
    for m in cfg.get("mappers", ["batmis1"]):
        t[f"{m}_edit"] = {"modes": ["first", "all"], "k": "edit", "schemes": ["bwa-mem"], "test": "edit"}
    t["columba_edit"] = {"modes": ["all", "best"], "k": "edit+score", "schemes": S, "test": "edit"}
    for m in cfg.get("mappers", ["batmis1"]):
        for s in S:
            t[f"{m}_score_{s}"] = {"modes": ["first", "all"], "k": "score", "schemes": [s], "test": "score"}
    if "bwa-mem" in S:
        t["bwa_mem_matched"] = {"modes": ["first", "all"], "k": None, "schemes": ["bwa-mem"], "test": "score"}
        t["bwa_mem_default"] = {"modes": ["first"], "k": None, "schemes": ["bwa-mem"], "test": "score"}
    if "bowtie2" in S:
        t["bowtie2_matched_sens"] = {"modes": ["first", "all"], "k": None, "schemes": ["bowtie2"], "test": "score"}
        t["bowtie2_matched_vsens"] = {"modes": ["first"], "k": None, "schemes": ["bowtie2"], "test": "score"}
        t["bowtie2_default_sens"] = {"modes": ["first"], "k": None, "schemes": ["bowtie2"], "test": "score"}
        t["bowtie2_default_vsens"] = {"modes": ["first"], "k": None, "schemes": ["bowtie2"], "test": "score"}
    return t


def tool_ks(cfg, spec, kind):
    if spec["k"] is None:
        return [None]
    ks = set()
    if "edit" in spec["k"]:
        ks |= set(cfg["edit_timing_k"] if kind == "timing" else cfg["edit_k"])
    if "score" in spec["k"]:
        ks |= set(cfg["score_k"])
    return sorted(ks)


def map_argv(cfg, tool, g, reads, k, mode, out, threads):
    P, T = cfg["programs"], str(threads)
    if tool.startswith(("batmis1", "batmis2")):
        exe = tool[:7]
        argv = [P[exe], "-g", os.path.join(idx(cfg, g, "batmis"), f"{g}.fa"), "-q", reads, "-n", str(k),
                "-m", "1" if mode == "first" else "0", "--edit", "--sam", "-t", T, "-o", out, "--timing"]
        if tool.startswith(f"{exe}_score_"):
            argv[argv.index("--edit") + 1:argv.index("--edit") + 1] = ["--score", tool[len(f"{exe}_score_"):]]
        return argv, None
    if tool == "columba_edit":
        if mode == "all":
            m = ["-a", "all", "-e", str(k)]
        else:  # best: the highest whole identity that admits k edits (it may admit k + 1)
            m = ["-a", "best", "-I", str((100 * (cfg["length"] - k)) // cfg["length"])]
        return [P["columba"], "-r", os.path.join(idx(cfg, g, "columba"), g), "-f", reads, "-m", "edit", *m,
                "-t", T, "-o", out, "-l", out + ".log"], None
    if tool.startswith("bwa_mem"):
        argv = [P["bwa"], "mem", "-t", T]
        if tool == "bwa_mem_matched":
            argv += ["-L", "10000,10000"]  # no clipping: end to end, BWA-MEM's default scores
        if mode == "all":
            argv += ["-a"]
        return argv + [os.path.join(idx(cfg, g, "bwa"), g), reads], out
    if tool.startswith("bowtie2"):
        argv = [P["bowtie2"], "-p", T, "--end-to-end", "--very-sensitive" if tool.endswith("vsens") else "--sensitive"]
        if "_matched_" in tool:  # quality-free, constant mismatch, gaps anywhere: batmis1 --score bowtie2 (6, 5, 3)
            argv += ["--ignore-quals", "--mp", "6,6", "--rdg", "5,3", "--rfg", "5,3", "--np", "1", "--gbar", "1"]
        if mode == "all":
            argv += ["-k", "100"]
        return argv + ["-x", os.path.join(idx(cfg, g, "bowtie2"), g), "-U", reads, "-S", out], None
    raise ValueError(tool)


def matrix(cfg):
    """Correctness runs (r0, correct_threads) and timing runs: per thread count of `threads`,
    `repeats` one-read runs (one1..) and timed runs (r1..; r1 is the sizing's probe). The second
    mapper's correctness runs (batmis2, byte-identical to batmis1's by design) are a spot check:
    only on read sets whose genome is in mapper_check_genomes (default: all but human)."""
    runs = []
    T = tools(cfg)
    first = cfg.get("mappers", ["batmis1"])[0]
    check_g = cfg.get("mapper_check_genomes")
    for s, spec in cfg["read_sets"].items():
        for kind in ("correct", "timing"):
            if kind == "timing" and not spec.get("reads"):
                continue
            for tool, ts in T.items():
                if ts["test"] not in spec["tests"] and not (tool == "columba_edit" and "score" in spec["tests"]):
                    continue
                if kind == "correct" and tool.startswith("batmis") and not tool.startswith(first):
                    checked = spec["genome"] in check_g if check_g is not None else spec["genome"] != "human"
                    if not checked:
                        continue
                for k in tool_ks(cfg, ts, kind):
                    for mode in ts["modes"]:
                        kk = "-" if k is None else k
                        if kind == "correct":
                            r = dict(kind=kind, set=s, genome=spec["genome"], tool=tool, k=k, mode=mode, rep="r0",
                                     threads=cfg["correct_threads"])
                            r["id"] = f"correct/{s}/{tool}/k{kk}/{mode}/r0"
                            runs.append(r)
                            continue
                        for t in cfg["threads"]:
                            reps = [f"one{i}" for i in range(1, cfg["repeats"] + 1)] + \
                                [f"r{i}" for i in range(1, cfg["repeats"] + 1)]
                            for rep in reps:
                                r = dict(kind=kind, set=s, genome=spec["genome"], tool=tool, k=k, mode=mode, rep=rep,
                                         threads=t)
                                r["id"] = f"timing/{s}/{tool}/k{kk}/{mode}/t{t}/{rep}"
                                runs.append(r)
    return runs


def run_dir(cfg, r):
    return w(cfg, "runs", r["id"])


def read_run(cfg, rid):
    try:
        return json.load(open(os.path.join(w(cfg, "runs", rid), "run.json")))
    except (OSError, ValueError):
        return None


def status(cfg, r):
    j = read_run(cfg, r["id"])
    return j.get("status") if j else None


def done(cfg, r):
    """Finished: ok, or a timeout (kept, and reported as such)."""
    return status(cfg, r) in ("ok", "timeout")


def parse_time_v(path):
    out = {}
    for line in open(path, errors="replace"):
        line = line.strip()
        if line.startswith("Elapsed (wall clock) time"):
            sec = 0.0
            for p in line.rsplit(": ", 1)[1].split(":"):
                sec = sec * 60 + float(p)
            out["wall_s"] = sec
        elif line.startswith("Maximum resident set size (kbytes):"):
            out["max_rss_kb"] = int(line.split(": ")[1])
        elif line.startswith("User time (seconds):"):
            out["user_s"] = float(line.split(": ")[1])
    return out


def cpu_model():
    try:
        for line in open("/proc/cpuinfo"):
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return ""


# ---------------------------------------------------------------- sizing of timing runs


def sizing(cfg):
    z = cfg.get("sizing") or {}
    return dict(target_s=z.get("target_s", 600), min_s=z.get("min_s", 300), probe_limit_s=z.get("probe_limit_s"),
                start_reads=z.get("start_reads", 100000), floor=z.get("floor", 5000),
                ladder=z.get("ladder", [5000, 10000, 20000, 50000, 100000, 200000, 500000, 1000000, 2000000,
                                        5000000, 10000000]))


def cell(r, k=None, rep=None):
    """The id of r's run at another K and/or repeat."""
    kk = r["k"] if k is None else k
    return f"timing/{r['set']}/{r['tool']}/k{'-' if kk is None else kk}/{r['mode']}/t{r['threads']}/{rep or r['rep']}"


def startup(cfg, r, k=None):
    """The best one-read run of r's tool, K, mode and threads: index loading and start-up."""
    walls = [j["wall_s"] for i in range(1, cfg["repeats"] + 1)
             for j in [read_run(cfg, cell(r, k, f"one{i}"))] if j and j.get("status") == "ok" and "wall_s" in j]
    return min(walls) if walls else 0.0


def series_points(cfg, r):
    """{K: seconds per read} of r's series (set, tool, mode, threads) at K below r's: the best
    timed run of each K, start-up excluded (a timeout gives a lower bound)."""
    pts = {}
    if r["k"] is None:
        return pts
    for k in tool_ks(cfg, tools(cfg)[r["tool"]], "timing"):
        if k >= r["k"]:
            break
        costs = []
        for i in range(1, cfg["repeats"] + 1):
            j = read_run(cfg, cell(r, k, f"r{i}"))
            if j and j.get("status") in ("ok", "timeout") and j.get("reads_n"):
                costs.append(SZ.run_cost(j.get("wall_s", j["outer_wall_s"]), startup(cfg, r, k), j["reads_n"]))
        if costs:
            pts[k] = min(costs)
    return pts


def planned_reads(cfg, r):
    """Reads of a timed run: the size its probe (r1) ended with; for r1, the ladder step that fits
    sizing.target_s from the series' measured smaller K, else sizing.start_reads."""
    total = count_reads(reads_fq(cfg, r["set"], "timing"))
    if r["rep"] != "r1":
        j = read_run(cfg, cell(r, rep="r1"))
        if j and j.get("status") == "ok" and j.get("reads_n"):
            return j["reads_n"]
    z = sizing(cfg)
    c = SZ.predict_cost(series_points(cfg, r), r["k"]) if r["k"] is not None else None
    if c is None:
        return min(z["start_reads"], total)
    return SZ.reads_for_cost(c, startup(cfg, r), z["target_s"], z["ladder"], z["floor"], total)


def execute(cfg, r, dry, n=None, attempts=None, limit=None):
    """Runs r and writes its run.json; returns the record. n: a timing run's reads (default
    planned_reads); attempts: earlier tries kept in the record; limit: below time_limit_s."""
    d = run_dir(cfg, r)
    if r["rep"].startswith("one"):
        reads = reads_fq(cfg, r["set"], "one")
    elif r["kind"] == "timing":
        n = n or planned_reads(cfg, r)
        reads = timing_fq(cfg, r["set"], n)
    else:
        reads = reads_fq(cfg, r["set"], "correct")
    sam = os.path.join(d, "out.sam")
    argv, stdout = map_argv(cfg, r["tool"], r["genome"], reads, r["k"], r["mode"], sam, r["threads"])
    if cfg.get("cpu") not in (None, ""):
        c0 = int(cfg["cpu"])
        cores = str(c0) if r["threads"] == 1 else f"{c0}-{c0 + r['threads'] - 1}"
        argv = ["taskset", "-c", cores, *argv]
    if dry:
        print(r["id"], ":", " ".join(map(str, argv)) + (f" > {stdout}" if stdout else ""))
        return None
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d, exist_ok=True)
    tv, err = os.path.join(d, "time.txt"), os.path.join(d, "stderr.txt")
    t0 = time.time()
    with open(stdout, "wb") if stdout else open(os.devnull, "wb") as o, open(err, "wb") as e:
        p = subprocess.Popen(["/usr/bin/time", "-v", "-o", tv, *map(str, argv)], stdout=o, stderr=e, cwd=d,
                             start_new_session=True)
        try:
            p.wait(timeout=min(limit or cfg["time_limit_s"], cfg["time_limit_s"]))
            status = "ok" if p.returncode == 0 else "error"
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)  # the mapper too, not only /usr/bin/time
            p.wait()
            status = "timeout"
    res = dict(r, argv=list(map(str, argv)), status=status, outer_wall_s=time.time() - t0,
               reads_n=count_reads(reads), host=socket.gethostname(), cpu=cpu_model())
    if attempts:
        res["attempts"] = attempts
    if os.path.exists(tv):
        res.update(parse_time_v(tv))
    if status == "timeout":
        res["wall_s"] = res["outer_wall_s"]
    m = re.search(r"search=([\d.]+)s.*output_format=([\d.]+)s", open(err, errors="replace").read())
    if m:
        res["batmis_search_s"], res["batmis_output_s"] = float(m.group(1)), float(m.group(2))
    if status == "ok" and r["kind"] == "correct":
        K = r["k"] if r["k"] is not None else max(cfg["score_k"])
        schemes = tools(cfg)[r["tool"]]["schemes"] if r["mode"] != "best" else ["bwa-mem"]
        for s in schemes:
            with open(os.path.join(d, f"records_{s}.tsv"), "wb") as o:
                subprocess.run([bin_(cfg, "rescore"), genome_fa(cfg, r["genome"]), sam, str(K), s], stdout=o, check=True)
    if not (cfg.get("keep_sam") and r["kind"] == "correct" and status == "ok"):
        for f in (sam, sam + ".log"):
            if os.path.exists(f):
                os.remove(f)
    json.dump(res, open(os.path.join(d, "run.json.tmp"), "w"), indent=1)
    os.rename(os.path.join(d, "run.json.tmp"), os.path.join(d, "run.json"))
    print(f"{r['id']}: {status} {res.get('wall_s', 0):.2f}s {res['reads_n']} reads", file=sys.stderr)
    return res


def run_sized(cfg, r, dry):
    """A timed run (r1..): r1 is the probe. Under sizing.min_s with reads left in the set, it runs
    again at the size that fits target_s (at most twice), under sizing.probe_limit_s; r2.. use
    its final size. A timeout runs once more with a tenth of the reads (full time limit)."""
    z = sizing(cfg)
    probe = r["rep"] == "r1"
    plimit = z["probe_limit_s"] if probe else None
    rec = execute(cfg, r, dry, limit=plimit)
    if dry or rec is None:
        return
    total = count_reads(reads_fq(cfg, r["set"], "timing"))
    attempts, probes, retried = [], 0, False
    while True:
        n = None
        if rec["status"] == "timeout" and not retried:
            n = SZ.after_timeout(rec["reads_n"], z["ladder"], z["floor"])
            retried = True
        elif rec["status"] == "ok" and probe and probes < 2 and not retried:
            n = SZ.resize_after_probe(rec["wall_s"], startup(cfg, r), rec["reads_n"], total, z["min_s"],
                                      z["target_s"], z["ladder"], z["floor"])
            n = n if n > rec["reads_n"] else None
            probes += 1
        if not n:
            return
        attempts.append({"status": rec["status"], "reads_n": rec["reads_n"], "wall_s": rec["wall_s"],
                         "why": "timeout" if rec["status"] == "timeout" else "probe under min_s"})
        print(f"  again with {n} reads ({attempts[-1]['why']})", file=sys.stderr)
        rec = execute(cfg, r, False, n=n, attempts=attempts, limit=None if retried else plimit)


def selected_sets(cfg, a):
    return [(s, spec) for s, spec in cfg["read_sets"].items() if not getattr(a, "set", None) or s in a.set.split(",")]


def select(cfg, a):
    sets = {s for s, _ in selected_sets(cfg, a)}
    runs = [r for r in matrix(cfg) if r["set"] in sets]
    if getattr(a, "kind", None):
        runs = [r for r in runs if r["kind"] == a.kind]
    if getattr(a, "tool", None):
        runs = [r for r in runs if re.fullmatch(a.tool, r["tool"])]
    if getattr(a, "threads", None):
        want = {int(x) for x in str(a.threads).split(",")}
        runs = [r for r in runs if r["kind"] == "correct" or r["threads"] in want]
    return runs


def cmd_run(cfg, a):
    """The selected runs not yet done, series by series (K up), one-read runs before timed runs.
    After a timeout that stands (timing: after its retry), the same tool, mode and threads are not
    run at that K or above."""
    def series(r):
        return (r["kind"], r["set"], r["tool"], r["mode"], r["threads"])
    timed = {}
    for r in select(cfg, a):
        if status(cfg, r) == "timeout":
            timed[series(r)] = min(timed.get(series(r), 99), r["k"] if r["k"] is not None else 0)
    for r in select(cfg, a):
        g = series(r)
        if done(cfg, r) or (g in timed and (r["k"] if r["k"] is not None else 0) >= timed[g]):
            continue
        if r["kind"] == "timing" and not r["rep"].startswith("one"):
            run_sized(cfg, r, a.dry_run)
        else:
            execute(cfg, r, a.dry_run)
        if not a.dry_run and status(cfg, r) == "timeout":
            timed[g] = min(timed.get(g, 99), r["k"] if r["k"] is not None else 0)


def cmd_list(cfg, a):
    runs = select(cfg, a)
    n_done = sum(done(cfg, r) for r in runs)
    for r in runs:
        print(("done " if done(cfg, r) else "todo ") + r["id"])
    print(f"{n_done} of {len(runs)} runs done", file=sys.stderr)


def cmd_compare(cfg, a):
    sys.path.insert(0, HERE)
    import compare_edit, compare_score
    os.makedirs(os.path.join(cfg["results"], "compare"), exist_ok=True)
    for s, spec in selected_sets(cfg, a):
        res = {"set": s, "genome": spec["genome"], "simulated": "simulate" in spec,
               "referee_reads": spec.get("referee_reads", 0), "correct_reads": spec["correct_reads"]}
        rec = lambda tool, k, mode, scheme: os.path.join(
            w(cfg, "runs", "correct", s, tool, f"k{'-' if k is None else k}", mode, "r0"), f"records_{scheme}.tsv")
        names = fq_names(reads_fq(cfg, s, "correct"))
        ctx = {"rec": rec, "L": cfg["length"], "names": names, "simulated": res["simulated"],
               "lengths": contig_lengths(cfg, spec["genome"])}
        tp = truth_tsv(cfg, s)
        if spec.get("referee_reads") and os.path.exists(tp):
            ctx["truth"] = compare_edit.load_truth(tp)
            ctx["referee_names"] = set(names[:spec["referee_reads"]])
        if "edit" in spec["tests"]:
            res["edit"] = {str(k): compare_edit.compare(ctx, k) for k in cfg["edit_k"]}
        if "score" in spec["tests"]:
            res["score"] = {f"{sch}/k{k}": compare_score.compare(ctx, k, sch)
                            for sch in cfg["schemes"] for k in cfg["score_k"]}
        res["timing"] = timing_summary(cfg, s)
        res["mapper_check"] = mapper_check(cfg, s)
        res["not_ok"] = sorted(f"{r['id']}: {status(cfg, r) or 'not run'}" for r in matrix(cfg)
                               if r["set"] == s and status(cfg, r) != "ok" and not r["rep"].startswith("one")
                               and r["rep"] in ("r0", "r1"))
        json.dump(res, open(os.path.join(cfg["results"], "compare", f"{s}.json"), "w"), indent=1)
        print(f"compare {s}: done", file=sys.stderr)


def fq_names(path):
    out = []
    with open(path) as f:
        for i, line in enumerate(f):
            if i % 4 == 0:
                out.append(line[1:].split()[0])
    return out


def contig_lengths(cfg, g):
    """Contig name -> length, cached beside the genome."""
    p = genome_fa(cfg, g) + ".lengths.json"
    if not os.path.exists(p):
        d, name = {}, None
        with open(genome_fa(cfg, g), "rb") as f:
            for line in f:
                if line.startswith(b">"):
                    name = line[1:].split()[0].decode()
                    d[name] = 0
                else:
                    d[name] += len(line.rstrip(b"\r\n"))
        json.dump(d, open(p, "w"))
    return json.load(open(p))


def timing_summary(cfg, s):
    """Per tool, K, mode and threads: the best timed run minus the best one-read run, per read."""
    out, groups = {}, {}
    for r in matrix(cfg):
        if r["set"] != s or r["kind"] != "timing" or status(cfg, r) != "ok":
            continue
        j = read_run(cfg, r["id"])
        key = f"{r['tool']}/k{'-' if r['k'] is None else r['k']}/{r['mode']}/t{r['threads']}"
        g = groups.setdefault(key, {"run": [], "one": [], "rss": [], "retried": 0, "hosts": set()})
        wall = j.get("wall_s", j["outer_wall_s"])
        if r["rep"].startswith("one"):
            g["one"].append(wall)
        else:
            g["run"].append((wall, j.get("reads_n", 0)))
            g["rss"].append(j.get("max_rss_kb", 0))
            g["retried"] += sum(x.get("why") == "timeout" for x in j.get("attempts", []))
        if j.get("cpu"):
            g["hosts"].add(j["cpu"])
    for key, g in groups.items():
        if g["run"] and g["one"]:
            wall, n = min(g["run"])
            m = max(0.0, wall - min(g["one"]))
            out[key] = {"map_s": round(m, 3), "load_s": round(min(g["one"]), 3), "reads": n,
                        "s_per_million": round(m / max(1, n) * 1e6, 3), "max_rss_mb": round(max(g["rss"]) / 1024, 1),
                        "retried": g["retried"], "cpus": sorted(g["hosts"])}
    return out


def mapper_check(cfg, s):
    """The second mapper's correctness records against the first's (same tool suffix, K, mode,
    scheme): records that differ, as sorted lines (thread order aside). Absent pairs are left out."""
    mappers = cfg.get("mappers", ["batmis1"])
    out = {}
    for m in mappers[1:]:
        base = w(cfg, "runs", "correct", s)
        if not os.path.isdir(base):
            continue
        for tool in sorted(os.listdir(base)):
            if not tool.startswith(m + "_"):
                continue
            ref_tool = mappers[0] + tool[len(m):]
            for recf in glob.glob(os.path.join(base, tool, "k*", "*", "r0", "records_*.tsv")):
                ref = recf.replace(f"/{tool}/", f"/{ref_tool}/")
                if not os.path.exists(ref):
                    continue
                a_, b_ = sorted(open(recf).read().splitlines()), sorted(open(ref).read().splitlines())
                key = os.path.relpath(recf, base)
                out[key] = 0 if a_ == b_ else len(set(a_) ^ set(b_)) or abs(len(a_) - len(b_))
    return out


def cmd_report(cfg, a):
    sh([sys.executable, os.path.join(HERE, "report.py"), cfg["results"]])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-c", "--config", default=os.path.join(HERE, "config_workstation.yaml"))
    ap.add_argument("step", choices=["fetch", "build", "reads", "index", "truth", "run", "compare", "report", "list", "all"])
    ap.add_argument("--set", help="read sets, comma-separated (default: all)")
    ap.add_argument("--kind", choices=["correct", "timing"])
    ap.add_argument("--tool", help="regular expression on tool names")
    ap.add_argument("--threads", help="timing thread counts to select, comma-separated (default: all)")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    cfg = load_config(a.config)
    steps = {"fetch": cmd_fetch, "build": cmd_build, "reads": cmd_reads, "index": cmd_index, "truth": cmd_truth,
             "run": cmd_run, "compare": cmd_compare, "report": cmd_report, "list": cmd_list}
    if a.step == "all":
        for s in ("fetch", "build", "reads", "index", "truth", "run", "compare", "report"):
            steps[s](cfg, a)
    else:
        steps[a.step](cfg, a)


if __name__ == "__main__":
    main()
