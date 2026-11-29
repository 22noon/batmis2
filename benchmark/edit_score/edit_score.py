#!/usr/bin/env python3
"""edit_score.py: batmis1 --edit (Levenshtein) against Columba, and batmis1 --score against
BWA-MEM, Bowtie 2 and Columba, on 150 bp simulated and real reads.

  edit_score.py -c config.yaml <step> [--set NAME] [--kind correct|timing] [--dry-run]

Steps, in order (each skips what already exists):
  fetch     genomes (config genomes:)
  build     brute_edit and rescore, into <work>/bin
  reads     simulated and real read sets: <set>.correct.fq, <set>.fq (timing), <set>.one.fq
  index     batmis, Columba, bwa and bowtie2 indexes of every genome a read set uses
  truth     brute_edit on the first referee_reads correctness reads, at the largest K
  run       mapping runs (--kind correct: once, kept as rescored records; timing: repeats + one-read runs)
  compare   compare_edit.py / compare_score.py on every read set -> <results>/compare/<set>.json
  report    report.py -> <results>/report.md
  list      the run matrix and what is done
README.md explains the tests and their output.
"""
import argparse, gzip, json, os, re, shutil, signal, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.join(HERE, "..", "paper")


def load_config(path):
    import yaml
    text = re.sub(r"\$\{(\w+)\}", lambda m: os.environ.get(m.group(1), m.group(0)), open(path).read())
    cfg = yaml.safe_load(text)
    if "${" in str(cfg["work"]):
        sys.exit(f"config: work uses an unset environment variable: {cfg['work']}")
    rel = lambda p: p if os.path.isabs(p) else os.path.normpath(os.path.join(HERE, p))
    cfg["results"] = rel(cfg["results"])
    cfg["programs"] = {k: rel(v) for k, v in cfg["programs"].items()}
    return cfg


def w(cfg, *p):
    return os.path.join(cfg["work"], *p)


def genome_fa(cfg, g):
    return w(cfg, "genomes", f"{g}.fa")


def idx(cfg, g, kind):
    return w(cfg, "index", g, kind)


def reads_fq(cfg, s, part):  # part: correct | timing | one
    return w(cfg, "reads", f"{s}.{part}.fq")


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
    with open(src, "rb") as i, open(dst + ".tmp", "wb") as o:
        for k, line in enumerate(i):
            if k >= 4 * n:
                break
            o.write(line)
    os.rename(dst + ".tmp", dst)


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
            if os.path.exists(os.path.join(d, ".done")):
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
    t = {"batmis1_edit": {"modes": ["first", "all"], "k": "edit", "schemes": ["bwa-mem"], "test": "edit"},
         "columba_edit": {"modes": ["all", "best"], "k": "edit+score", "schemes": S, "test": "edit"}}
    for s in S:
        t[f"batmis1_score_{s}"] = {"modes": ["first", "all"], "k": "score", "schemes": [s], "test": "score"}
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


def map_argv(cfg, tool, g, reads, k, mode, out):
    P, T = cfg["programs"], str(cfg["threads"])
    if tool.startswith("batmis1"):
        argv = [P["batmis1"], "-g", os.path.join(idx(cfg, g, "batmis"), f"{g}.fa"), "-q", reads, "-n", str(k),
                "-m", "1" if mode == "first" else "0", "--edit", "--sam", "-t", T, "-o", out, "--timing"]
        if tool.startswith("batmis1_score_"):
            argv[argv.index("--edit") + 1:argv.index("--edit") + 1] = ["--score", tool[len("batmis1_score_"):]]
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
    runs = []
    T = tools(cfg)
    for s, spec in cfg["read_sets"].items():
        for kind in ("correct", "timing"):
            if kind == "timing" and not spec.get("reads"):
                continue
            for tool, ts in T.items():
                if ts["test"] not in spec["tests"] and not (tool == "columba_edit" and "score" in spec["tests"]):
                    continue
                for k in tool_ks(cfg, ts, kind):
                    for mode in ts["modes"]:
                        reps = ["r0"] if kind == "correct" else \
                            [f"r{i}" for i in range(1, cfg["repeats"] + 1)] + [f"one{i}" for i in range(1, cfg["repeats"] + 1)]
                        for rep in reps:
                            r = dict(kind=kind, set=s, genome=spec["genome"], tool=tool, k=k, mode=mode, rep=rep)
                            r["id"] = f"{kind}/{s}/{tool}/k{'-' if k is None else k}/{mode}/{rep}"
                            runs.append(r)
    return runs


def run_dir(cfg, r):
    return w(cfg, "runs", r["id"])


def status(cfg, r):
    p = os.path.join(run_dir(cfg, r), "run.json")
    return json.load(open(p)).get("status") if os.path.exists(p) else None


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


def execute(cfg, r, dry):
    d = run_dir(cfg, r)
    part = "one" if r["rep"].startswith("one") else r["kind"]
    reads = reads_fq(cfg, r["set"], part)
    sam = os.path.join(d, "out.sam")
    argv, stdout = map_argv(cfg, r["tool"], r["genome"], reads, r["k"], r["mode"], sam)
    if cfg.get("cpu") not in (None, ""):
        argv = ["taskset", "-c", str(cfg["cpu"]), *argv]
    if dry:
        print(r["id"], ":", " ".join(map(str, argv)) + (f" > {stdout}" if stdout else ""))
        return
    os.makedirs(d, exist_ok=True)
    tv, err = os.path.join(d, "time.txt"), os.path.join(d, "stderr.txt")
    t0 = time.time()
    with open(stdout, "wb") if stdout else open(os.devnull, "wb") as o, open(err, "wb") as e:
        p = subprocess.Popen(["/usr/bin/time", "-v", "-o", tv, *map(str, argv)], stdout=o, stderr=e, cwd=d,
                             start_new_session=True)
        try:
            p.wait(timeout=cfg["time_limit_s"])
            status = "ok" if p.returncode == 0 else "error"
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)  # the mapper too, not only /usr/bin/time
            p.wait()
            status = "timeout"
    res = dict(r, argv=list(map(str, argv)), status=status, outer_wall_s=time.time() - t0)
    if os.path.exists(tv):
        res.update(parse_time_v(tv))
    m = re.search(r"search=([\d.]+)s.*output_format=([\d.]+)s", open(err, errors="replace").read())
    if m:
        res["batmis_search_s"], res["batmis_output_s"] = float(m.group(1)), float(m.group(2))
    if status == "ok" and r["kind"] == "correct":
        K = r["k"] if r["k"] is not None else max(cfg["score_k"])
        schemes = tools(cfg)[r["tool"]]["schemes"] if r["mode"] != "best" else ["bwa-mem"]
        for s in schemes:
            with open(os.path.join(d, f"records_{s}.tsv"), "wb") as o:
                subprocess.run([bin_(cfg, "rescore"), genome_fa(cfg, r["genome"]), sam, str(K), s], stdout=o, check=True)
    if status == "ok" and not (cfg.get("keep_sam") and r["kind"] == "correct"):
        for f in (sam, sam + ".log"):
            if os.path.exists(f):
                os.remove(f)
    json.dump(res, open(os.path.join(d, "run.json"), "w"), indent=1)
    print(f"{r['id']}: {status} {res.get('wall_s', 0):.2f}s", file=sys.stderr)


def selected_sets(cfg, a):
    return [(s, spec) for s, spec in cfg["read_sets"].items() if not getattr(a, "set", None) or s in a.set.split(",")]


def select(cfg, a):
    sets = {s for s, _ in selected_sets(cfg, a)}
    runs = [r for r in matrix(cfg) if r["set"] in sets]
    if getattr(a, "kind", None):
        runs = [r for r in runs if r["kind"] == a.kind]
    if getattr(a, "tool", None):
        runs = [r for r in runs if re.fullmatch(a.tool, r["tool"])]
    return runs


def cmd_run(cfg, a):
    # After a timeout, the same tool and mode is not run at that K or above (other repeats included).
    timed = {}
    for r in select(cfg, a):
        g = (r["kind"], r["set"], r["tool"], r["mode"])
        if status(cfg, r) == "timeout":
            timed[g] = min(timed.get(g, 99), r["k"] if r["k"] is not None else 0)
    for r in select(cfg, a):
        g = (r["kind"], r["set"], r["tool"], r["mode"])
        if done(cfg, r) or (g in timed and (r["k"] if r["k"] is not None else 0) >= timed[g]):
            continue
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
    """Per tool, K and mode: best of the timed repeats minus the best one-read run."""
    out, spec = {}, cfg["read_sets"][s]
    groups = {}
    for r in matrix(cfg):
        if r["set"] == s and r["kind"] == "timing" and status(cfg, r) == "ok":
            j = json.load(open(os.path.join(run_dir(cfg, r), "run.json")))
            key = f"{r['tool']}/k{'-' if r['k'] is None else r['k']}/{r['mode']}"
            groups.setdefault(key, {"run": [], "one": [], "rss": []})
            groups[key]["one" if r["rep"].startswith("one") else "run"].append(j.get("wall_s", j["outer_wall_s"]))
            if not r["rep"].startswith("one"):
                groups[key]["rss"].append(j.get("max_rss_kb", 0))
    n = len(fq_names(reads_fq(cfg, s, "timing"))) if groups else 0  # a real set may hold fewer than `reads`
    for key, g in groups.items():
        if g["run"] and g["one"]:
            m = max(0.0, min(g["run"]) - min(g["one"]))
            out[key] = {"map_s": round(m, 3), "load_s": round(min(g["one"]), 3), "reads": n,
                        "s_per_million": round(m / n * 1e6, 3), "max_rss_mb": round(max(g["rss"]) / 1024, 1)}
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
