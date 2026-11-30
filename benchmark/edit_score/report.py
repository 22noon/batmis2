#!/usr/bin/env python3
"""report.py <results>: Markdown report of edit_score.py's comparisons -> <results>/report.md."""
import glob, json, os, sys

R = sys.argv[1]
sets = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(R, "compare", "*.json")))]
out, flags = [], []


def causes(d):
    n = sum(d.values())
    if not n:
        return "0"
    return f"{n} (" + ", ".join(f"{k} {v}" for k, v in sorted(d.items())) + ")"


def g(d, *ks):
    return sum(d.get(k, 0) for k in ks)


def table(head, rows):
    out.append("| " + " | ".join(head) + " |")
    out.append("|" + "|".join("---" if i == 0 else "---:" for i in range(len(head))) + "|")
    for r in rows:
        out.append("| " + " | ".join(str(x) for x in r) + " |")
    out.append("")


for S in sets:
    s = S["set"]
    out.append(f"## {s}")
    out.append("")
    out.append(f"- genome {S['genome']}, {'simulated' if S['simulated'] else 'real'}, {S['correct_reads']:,} "
               f"correctness reads, referee on the first {S['referee_reads']:,}")
    out.append("")
    if "edit" in S:
        out.append("### Levenshtein: batmis1 --edit against Columba")
        out.append("")
        rows = []
        for k, e in S["edit"].items():
            ref = e.get("referee", {})
            if "vs_columba" not in e:
                flags.append(f"{s} edit K={k}: not compared (runs missing: {', '.join(e['missing_runs'])})")
                continue
            bm, cm = ref.get("batmis1 -m 0", {}), ref.get("Columba -a all", {})
            vs, fb, fc = e["vs_columba"], e["first"].get("batmis1 -m 1", {}), e["first"].get("Columba -a best", {})
            v = e["validity"]
            inval = sum(x["over_k"] for x in v.values())
            rows.append([k, ref.get("loci", "–"), causes(bm.get("missed", {})) if ref else "–",
                         bm.get("unconfirmed", "–"), causes(cm.get("missed", {})) if ref else "–",
                         f"{vs['batmis_loci']:,} / {vs['columba_loci']:,}", causes(vs["missed_by_batmis1"]),
                         causes(vs["missed_by_columba"]), inval,
                         f"{fb.get('best', 0):,} / {fb.get('worse', 0)} / {fb.get('missing', 0)}",
                         f"{fc.get('best', 0):,} / {fc.get('worse', 0)} / {fc.get('missing', 0)}"])
            if bm and (bm["missed"].get("unexplained") or bm.get("unconfirmed")):
                flags.append(f"{s} edit K={k}: batmis1 vs referee missed/unconfirmed {bm['missed']} {bm.get('unconfirmed')}")
            if vs["missed_by_batmis1"].get("unexplained"):
                flags.append(f"{s} edit K={k}: batmis1 misses {vs['missed_by_batmis1']['unexplained']} Columba loci (unexplained)")
            if inval or fb.get("worse") or fb.get("missing"):
                flags.append(f"{s} edit K={k}: invalid {inval}, first hit worse {fb.get('worse', 0)} missing {fb.get('missing', 0)}")
            if e.get("missing_runs"):
                flags.append(f"{s} edit K={k}: runs not done: {', '.join(e['missing_runs'])}")
        table(["K", "referee loci", "batmis1 missed", "batmis1 unconfirmed", "Columba missed",
               "loci batmis1 / Columba", "batmis1 lacks Columba's", "Columba lacks batmis1's", "records over K",
               "batmis1 -m 1 best / worse / missing", "Columba best: best / worse / missing"], rows)
        if S["simulated"]:
            rows = []
            for k, e in S["edit"].items():
                for lab, o in e.get("origin", {}).items():
                    rows.append([k, lab, o.get("correct", 0), o.get("misplaced_tie", 0), o.get("misplaced_better", 0),
                                 o.get("unmapped", 0), o.get("random_mapped", 0)])
            out.append("True origin of the first hit:")
            out.append("")
            table(["K", "run", "correct", "misplaced, origin as good", "misplaced, better than origin",
                   "unmapped", "random reads mapped"], rows)
    if "score" in S:
        out.append("### Score: batmis1 --score against BWA-MEM, Bowtie 2 and Columba")
        out.append("")
        rows = []
        for key, e in S["score"].items():
            if "columba" not in e:
                flags.append(f"{s} score {key}: Columba check not done (runs missing: {', '.join(e['missing_runs'])})")
                continue
            b, c = e["batmis1"], e["columba"]
            rows.append([key, f"{g(b, 'first_as_differs', 'all_as_differs')} / {g(b, 'first_not_locus_optimum', 'all_not_locus_optimum')}",
                         c.get("equal", 0), c.get("batmis1_lower", 0), c.get("batmis1_higher", 0),
                         c.get("batmis1_missing", 0), c.get("columba_missing", 0)])
            if g(b, "first_as_differs", "all_as_differs", "first_not_locus_optimum", "all_not_locus_optimum") \
                    or c.get("batmis1_lower") or c.get("batmis1_missing"):
                flags.append(f"{s} score {key}: batmis1 {b}, against Columba {c}")
            if e.get("missing_runs"):
                flags.append(f"{s} score {key}: runs not done: {', '.join(e['missing_runs'])}")
        table(["scheme/K", "batmis1 AS ≠ CIGAR / not optimal", "= Columba-locus best", "batmis1 lower",
               "batmis1 higher", "batmis1 unmapped", "Columba unmapped"], rows)
        rows = []
        for key, e in S["score"].items():
            for lab, t in e["tools"].items():
                rows.append([key, lab, t.get("equal", 0), t.get("batmis1_higher_tool_worse_locus", 0),
                             t.get("batmis1_higher_tool_suboptimal_alignment", 0), t.get("tool_higher_tool_beyond_k", 0),
                             t.get("tool_higher_batmis_miss", 0), t.get("only_tool_beyond_k", 0),
                             t.get("only_tool_within_k", 0), t.get("only_batmis1", 0), t.get("both_unmapped", 0),
                             t.get("compared_clipped", 0), f"{t.get('as_differs', 0)} / {t.get('not_locus_optimum', 0)}"])
                if t.get("tool_higher_batmis_miss") or t.get("only_tool_within_k"):
                    flags.append(f"{s} score {key} {lab}: tool higher within K {t.get('tool_higher_batmis_miss', 0)}, "
                                 f"only tool within K {t.get('only_tool_within_k', 0)}")
        out.append("Per read, batmis1 -m 1 against each tool's first record (clipped records by the best "
                   "end-to-end score at their locus):")
        out.append("")
        table(["scheme/K", "tool", "equal", "batmis1 higher: tool's locus worse", "batmis1 higher: tool's alignment not optimal",
               "tool higher: > K edits", "tool higher: within K", "only tool: > K edits", "only tool: within K",
               "only batmis1", "neither", "of them clipped", "tool AS ≠ CIGAR / not optimal"], rows)
        rows = []
        for key, e in S["score"].items():
            for lab, a in e.get("all_hits", {}).items():
                rows.append([key, lab, f"{a['batmis1_loci']:,}", f"{a['tool_loci_within_k']:,}",
                             causes(a["missed_by_batmis1"]), causes(a["missed_by_tool"])])
                if a["missed_by_batmis1"].get("unexplained"):
                    flags.append(f"{s} score {key} {lab}: batmis1 -m 0 lacks {a['missed_by_batmis1']['unexplained']} loci (unexplained)")
        if rows:
            out.append("All hits, loci within K edits:")
            out.append("")
            table(["scheme/K", "tool", "batmis1 -m 0 loci", "tool loci", "batmis1 lacks", "tool lacks"], rows)
        if S["simulated"]:
            rows = []
            for key, e in S["score"].items():
                for lab, o in e.get("origin", {}).items():
                    rows.append([key, lab, o.get("correct", 0), o.get("misplaced", 0), o.get("misplaced_mapq_le_1", 0),
                                 o.get("unmapped", 0), o.get("random_mapped", 0)])
            out.append("True origin of the first record:")
            out.append("")
            table(["scheme/K", "run", "correct", "misplaced", "misplaced, MAPQ ≤ 1", "unmapped", "random reads mapped"], rows)
    bad = S.get("not_ok", [])
    for x in bad:
        if x.endswith(": timeout") or x.endswith(": error"):
            flags.append(f"{s} run {x}")
    skipped = [x for x in bad if x.endswith("not run")]
    if skipped:
        flags.append(f"{s}: {len(skipped)} runs not run (after a timeout at a smaller K, or not reached yet)")
    mc = S.get("mapper_check", {})
    if mc:
        bad_mc = {k: v for k, v in mc.items() if v}
        out.append(f"Second mapper against the first (correctness records): {len(mc) - len(bad_mc)} of {len(mc)} "
                   "record files identical.")
        out.append("")
        for k, v in sorted(bad_mc.items()):
            flags.append(f"{s} {k}: {v} records differ from the first mapper's")
    if S.get("timing"):
        out.append("### Time (index loading excluded)")
        out.append("")
        out.append("Each run was sized (`benchmark/paper/sizing.py`) to take about the target time; `retried`: "
                   "it timed out first and ran again with a tenth of the reads (the timeout is a lower bound).")
        out.append("")
        rows = [[k, f"{v['reads']:,}", v["map_s"], v["s_per_million"], v["max_rss_mb"],
                 "retried" if v.get("retried") else ""] for k, v in sorted(S["timing"].items())]
        table(["tool/K/mode/threads", "reads", "map s", "s per million reads", "peak MB", ""], rows)
        cpus = {c for v in S["timing"].values() for c in v.get("cpus", [])}
        if len(cpus) > 1:
            flags.append(f"{s}: timing runs on different CPU models ({'; '.join(sorted(cpus))})")
    for e in list(S.get("edit", {}).values()) + list(S.get("score", {}).values()):
        for x in e.get("examples", [])[:3]:
            flags.append(f"{s} example: {x}")

head = ["# batmis1 and batmis2 --edit and --score against Columba, BWA-MEM and Bowtie 2", "",
        "Generated by `report.py` from `compare/*.json` (`edit_score.py compare`). README.md explains each column.", ""]
head += ["## Needs a look", ""] + ([f"- {f}" for f in flags] if flags else ["- nothing: every check passed"]) + [""]
open(os.path.join(R, "report.md"), "w").write("\n".join(head + out) + "\n")
print(os.path.join(R, "report.md"))
