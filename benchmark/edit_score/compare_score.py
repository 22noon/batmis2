"""compare_score.py: the score test, batmis1 --edit --score <scheme> against BWA-MEM, Bowtie 2 and Columba.

compare(ctx, K, scheme) -> dict, from the rescored records (rescore.cpp: every record's own score is
recomputed from its CIGAR, and the best end-to-end score near its locus by Gotoh):
  batmis1      its own records: AS equal to the CIGAR's score, and equal to the locus optimum
  columba      the best score within K edits, from Columba -a all's loci each at its optimum:
               batmis1 -m 1 must reach exactly it
  tools        per tool run, per read, batmis1 -m 1's score against the tool's first record:
                 equal | batmis1 higher (tool_worse_locus, tool_suboptimal_alignment)
                 | tool higher (tool_beyond_k: its locus needs more than K edits; batmis_miss)
                 | only one mapped (only_tool_beyond_k, only_tool_within_k, only_batmis1)
               a clipped record (BWA-MEM default) is compared by the best end-to-end score at its locus;
               plus AS consistency and suboptimal alignments of the tool's own records
  all_hits     batmis1 -m 0's loci against the tool's all-hits run, among loci within K edits
  origin       simulated reads: true origin of each run's first record
"""
import collections

from compare_edit import cause, is_sim, load_records, near, origin, primary

TOOL_RUNS = {
    "bwa-mem": {"first": [("BWA-MEM end-to-end (-L 10000)", "bwa_mem_matched"), ("BWA-MEM default", "bwa_mem_default")],
                "all": [("BWA-MEM end-to-end -a", "bwa_mem_matched")]},
    "bowtie2": {"first": [("Bowtie 2 --sensitive, matched", "bowtie2_matched_sens"),
                          ("Bowtie 2 --very-sensitive, matched", "bowtie2_matched_vsens"),
                          ("Bowtie 2 --sensitive, default", "bowtie2_default_sens"),
                          ("Bowtie 2 --very-sensitive, default", "bowtie2_default_vsens")],
                "all": [("Bowtie 2 --sensitive -k 100, matched", "bowtie2_matched_sens")]},
}


def compare(ctx, K, scheme):
    rec, L, names, lengths = ctx["rec"], ctx["L"], ctx["names"], ctx.get("lengths", {})
    bt = f"batmis1_score_{scheme}"
    B1 = load_records(rec(bt, K, "first", scheme))
    B0 = load_records(rec(bt, K, "all", scheme))
    C = load_records(rec("columba_edit", K, "all", scheme))
    out = {"k": K, "scheme": scheme, "missing_runs": [n for n, v in (("batmis1 -m 1", B1), ("batmis1 -m 0", B0),
                                                                      ("Columba -a all", C)) if v is None]}
    have1, have0, haveC = B1 is not None, B0 is not None, C is not None  # checks needing a missing run are skipped
    B1, B0, C = B1 or {}, B0 or {}, C or {}
    ex = []

    # batmis1's own records.
    s = collections.Counter()
    for d, lab in ((B1, "first"), (B0, "all")):
        for q, rs in d.items():
            for r in rs:
                s[f"{lab}_records"] += 1
                s[f"{lab}_as_differs"] += r.tool_as != r.own_score
                s[f"{lab}_not_locus_optimum"] += r.opt_score is not None and r.own_score < r.opt_score
                s[f"{lab}_over_k_edits"] += r.own_edits > K
    out["batmis1"] = dict(s)
    bscore = {q: primary(rs).own_score for q, rs in B1.items() if primary(rs)}
    brec = {q: primary(rs) for q, rs in B1.items() if primary(rs)}

    # Columba: the best score within K edits.
    c = collections.Counter()
    for q in (names if have1 and haveC else []):
        cs = [r.opt_score for r in C.get(q, []) if r.min_edits is not None and r.min_edits <= K and r.opt_score is not None]
        exp = max(cs) if cs else None
        got = bscore.get(q)
        if exp is None and got is None:
            c["no_hit"] += 1
        elif exp is None:
            c["columba_missing"] += 1
        elif got is None:
            c["batmis1_missing"] += 1
            if len(ex) < 10:
                ex.append(f"batmis1 -m 1 unmapped, Columba best score {exp}: {q}")
        elif got == exp:
            c["equal"] += 1
        elif got < exp:
            c["batmis1_lower"] += 1
            if len(ex) < 10:
                ex.append(f"batmis1 -m 1 score {got} < Columba-locus best {exp}: {q} {brec[q]}")
        else:
            c["batmis1_higher"] += 1  # a locus Columba did not report
    if have1 and haveC:
        out["columba"] = dict(c)

    # Tools, first record per read.
    tools = {}
    for lab, tool in TOOL_RUNS[scheme]["first"]:
        T = load_records(rec(tool, None, "first", scheme))
        if T is None:
            out["missing_runs"].append(lab)
            continue
        t = collections.Counter()
        for q, rs in T.items():
            for r in rs:
                if r.clip:
                    t["records_clipped"] += 1
                    continue
                t["records_end_to_end"] += 1
                t["as_differs"] += r.tool_as is not None and r.tool_as != r.own_score
                t["not_locus_optimum"] += r.opt_score is not None and r.own_score < r.opt_score
        for q in (names if have1 else []):
            r, b = primary(T.get(q, [])), bscore.get(q)
            if r is None and b is None:
                t["both_unmapped"] += 1
                continue
            if r is None:
                t["only_batmis1"] += 1
                continue
            tv = r.own_score if not r.clip else r.opt_score
            beyond = r.min_edits is None or r.min_edits > K
            if b is None:
                t["only_tool_beyond_k" if beyond else "only_tool_within_k"] += 1
                if not beyond and len(ex) < 10:
                    ex.append(f"{lab} maps, batmis1 does not (min edits {r.min_edits}): {q} {r}")
                continue
            if r.clip:
                t["compared_clipped"] += 1
            if tv == b:
                t["equal"] += 1
            elif tv < b:
                t["batmis1_higher_" + ("tool_suboptimal_alignment" if r.opt_score is not None and r.opt_score >= b
                                       else "tool_worse_locus")] += 1
            else:
                t["tool_higher_" + ("tool_beyond_k" if beyond else "batmis_miss")] += 1
                if not beyond and len(ex) < 10:
                    ex.append(f"{lab} scores {tv} > batmis1 {b}: {q} {r}")
        tools[lab] = dict(t)
    out["tools"] = tools if have1 else {}

    # All hits: loci within K edits.
    allh = {}
    for lab, tool in (TOOL_RUNS[scheme]["all"] if have0 else []):
        T = load_records(rec(tool, None, "all", scheme))
        if T is None:
            continue
        a = {"batmis1_loci": 0, "tool_loci_within_k": 0, "missed_by_batmis1": collections.Counter(),
             "missed_by_tool": collections.Counter()}
        for q in names:
            b = [r for r in B0.get(q, []) if r.min_edits is not None and r.min_edits <= K]
            x = [r for r in T.get(q, []) if r.min_edits is not None and r.min_edits <= K]
            a["batmis1_loci"] += len(b)
            a["tool_loci_within_k"] += len(x)
            for src, other, key in ((x, b, "missed_by_batmis1"), (b, x, "missed_by_tool")):
                for r in src:
                    if not any(near(r, o, K) for o in other):
                        why = cause((r.strand, r.contig, r.pos, r.end, r.over_n), other, L, K, lengths)
                        a[key][why] += 1
                        if key == "missed_by_batmis1" and why == "unexplained" and len(ex) < 10:
                            ex.append(f"{lab}: locus within K not in batmis1 -m 0: {q} {r}")
        a["missed_by_batmis1"], a["missed_by_tool"] = dict(a["missed_by_batmis1"]), dict(a["missed_by_tool"])
        allh[lab] = a
    out["all_hits"] = allh

    # True origin.
    if ctx.get("simulated"):
        org = {}
        runs = ([("batmis1 -m 1", B1)] if have1 else []) + [(lab, load_records(rec(tool, None, "first", scheme)) or {})
                                         for lab, tool in TOOL_RUNS[scheme]["first"]]
        for lab, D in runs:
            o = collections.Counter()
            for q in names:
                if not is_sim(q):
                    o["random_mapped" if D.get(q) else "random_unmapped"] += 1
                    continue
                c_, p0, s_, _ = origin(q)
                r = primary(D.get(q, []))
                if r is None:
                    o["unmapped"] += 1
                elif r.contig == c_ and r.strand == s_ and abs(r.pos - p0) <= 25 + r.clip:
                    o["correct"] += 1
                else:
                    o["misplaced_mapq_le_1" if r.mapq <= 1 else "misplaced"] += 1
            org[lab] = dict(o)
        out["origin"] = org
    out["examples"] = ex
    return out
