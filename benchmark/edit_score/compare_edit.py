"""compare_edit.py: the Levenshtein test, batmis1 --edit against Columba (and the brute-force referee).

compare(ctx, K) -> dict, from the rescored records (rescore.cpp) of the correctness runs:
  validity     per run: records whose own CIGAR needs more than K edits, or whose NM differs
  referee      on the referee's reads: truth loci missed and records the referee does not confirm,
               for batmis1 -m 0 and Columba -a all, with each miss's cause
  vs_columba   batmis1 -m 0 against Columba -a all on every read (loci missed either way, causes)
  first        batmis1 -m 1 and Columba -a best against the read's fewest edits (referee, else the
               union of the two all-hits runs)
  origin       simulated reads: true origin of the first hit (correct, misplaced, unmapped, by k)

Loci. A referee locus is an end position whose edits are the least within K positions either side
(the leftmost of equal ones); a record matches it when on the same contig and strand its end is
within K. Between two tools a record matches one whose start or its end is within K.
Causes of a miss: over_n (the window holds a reference N), overlapping (the tool reports another
locus of the read within L: tandem repeats), contig_edge, else unexplained.
"""
import bisect
import collections

Rec = collections.namedtuple("Rec", "flag contig pos end strand mapq clip tool_as tool_nm own_edits own_score "
                                    "min_edits opt_score over_n")


def load_records(path):
    """read -> [Rec]; None when the file is missing (run not done)."""
    try:
        f = open(path)
    except FileNotFoundError:
        return None
    d = collections.defaultdict(list)
    next(f)
    for line in f:
        x = line.rstrip("\n").split("\t")
        na = lambda v: None if v == "NA" else int(v)
        d[x[0]].append(Rec(int(x[1]), x[2], int(x[3]), int(x[4]), x[5], int(x[6]), int(x[7]), na(x[8]), na(x[9]),
                           int(x[10]), int(x[11]), na(x[12]), na(x[13]), int(x[14])))
    return d


def primary(recs):
    p = [r for r in recs if not r.flag & 0x900]
    return p[0] if p else None


def load_truth(path):
    """read -> (strand, contig) -> sorted [(end, edits, over_n)]."""
    t = collections.defaultdict(lambda: collections.defaultdict(list))
    for line in open(path):
        q, s, c, e, d, n = line.rstrip("\n").split("\t")
        t[q][(s, c)].append((int(e), int(d), int(n)))
    for q in t:
        for key in t[q]:
            t[q][key].sort()
    return t


def truth_loci(ends, K):
    q = [x for x in ends if x[1] <= K]
    out = []
    for i, (e, s, n) in enumerate(q):
        ok, j = True, i - 1
        while ok and j >= 0 and q[j][0] >= e - K:
            ok, j = q[j][1] > s, j - 1
        j = i + 1
        while ok and j < len(q) and q[j][0] <= e + K:
            ok, j = q[j][1] >= s, j + 1
        if ok:
            out.append((e, s, n))
    return out


def truth_best(t, q, K):
    """Fewest edits of read q in the referee (None: no end within K)."""
    b = [s for ends in t.get(q, {}).values() for _, s, _ in ends if s <= K]
    return min(b) if b else None


def origin(q):
    """(contig, 1-based start of the simulated window, strand, k) from a simulated read's name."""
    p = q.split("_")
    return "_".join(p[2:-2]), int(p[-2]) + 1, p[-1], int(p[1][1:])


def is_sim(q):
    return q.startswith("sim")


def cause(rec_like, others, L, K, lengths):
    """Why a locus (strand, contig, start, end, over_n) has no match among `others` (Recs)."""
    s, c, start, end, n = rec_like
    if n:
        return "over_n"
    if any(o.strand == s and o.contig == c and abs(o.end - end) <= L for o in others):
        return "overlapping"
    if end < L + K or (c in lengths and end > lengths[c] - K) or start <= K:
        return "contig_edge"
    return "unexplained"


def near(a, b, K):
    return a.strand == b.strand and a.contig == b.contig and (abs(a.pos - b.pos) <= K or abs(a.end - b.end) <= K)


def compare(ctx, K):
    rec, L, names = ctx["rec"], ctx["L"], ctx["names"]
    truth, ref_names, lengths = ctx.get("truth"), ctx.get("referee_names", set()), ctx.get("lengths", {})
    runs = {"batmis1 -m 0": ("batmis1_edit", "all"), "batmis1 -m 1": ("batmis1_edit", "first"),
            "Columba -a all": ("columba_edit", "all"), "Columba -a best": ("columba_edit", "best")}
    R = {lab: load_records(rec(tool, K, mode, "bwa-mem")) for lab, (tool, mode) in runs.items()}
    out = {"k": K, "missing_runs": [lab for lab, v in R.items() if v is None]}
    have = {lab for lab, v in R.items() if v is not None}  # checks needing a missing run are skipped
    R = {lab: v if v is not None else {} for lab, v in R.items()}
    ALL = [lab for lab in ("batmis1 -m 0", "Columba -a all") if lab in have]
    ex = []

    # Validity.
    val = {}
    for lab, d in R.items():
        n = bad = nm = beyond = 0
        for q, rs in d.items():
            for r in rs:
                n += 1
                if r.own_edits > K:
                    if lab == "Columba -a best":
                        beyond += 1  # its identity threshold admits K + 1
                    else:
                        bad += 1
                        if len(ex) < 10:
                            ex.append(f"invalid {lab} {q} {r}")
                if r.tool_nm is not None and r.tool_nm != r.own_edits:
                    nm += 1
        val[lab] = {"records": n, "over_k": bad, "nm_differs": nm, "beyond_k_ignored": beyond}
    out["validity"] = val
    valid = {lab: {q: [r for r in rs if r.own_edits <= K] for q, rs in d.items()} for lab, d in R.items()}

    # Against the referee.
    if truth is not None:
        ref = {"reads": len(ref_names), "loci": 0}
        for lab in ALL:
            ref[lab] = {"missed": collections.Counter(), "unconfirmed": 0, "confirmed": 0}
        for q in ref_names:
            for (s, c), ends in truth.get(q, {}).items():
                loci = truth_loci(ends, K)
                ref["loci"] += len(loci)
                for lab in ALL:
                    mine = [r for r in valid[lab].get(q, []) if r.strand == s and r.contig == c]
                    for e, d, n in loci:
                        if not any(abs(r.end - e) <= K for r in mine):
                            why = cause((s, c, e - L + 1, e, n), mine, L, K, lengths)
                            ref[lab]["missed"][why] += 1
                            if why == "unexplained" and len(ex) < 10:
                                ex.append(f"missed {lab} {q} {s} {c} end={e} edits={d}")
            for lab in ALL:
                for r in valid[lab].get(q, []):
                    ends = truth.get(q, {}).get((r.strand, r.contig), [])
                    i = bisect.bisect_left(ends, (r.end, -1, -1))
                    ok = i < len(ends) and ends[i][0] == r.end and ends[i][1] <= r.own_edits
                    ref[lab]["confirmed" if ok else "unconfirmed"] += 1
                    if not ok and len(ex) < 10:
                        ex.append(f"unconfirmed {lab} {q} {r}")
        for lab in ALL:
            ref[lab]["missed"] = dict(ref[lab]["missed"])
        out["referee"] = ref

    # batmis1 -m 0 against Columba -a all, every read.
    vs = {"batmis_loci": 0, "columba_loci": 0, "missed_by_batmis1": collections.Counter(),
          "missed_by_columba": collections.Counter()}
    B, C = valid["batmis1 -m 0"], valid["Columba -a all"]
    for q in (names if len(ALL) == 2 else []):
        b, c = B.get(q, []), C.get(q, [])
        vs["batmis_loci"] += len(b)
        vs["columba_loci"] += len(c)
        for x, other, key in ((c, b, "missed_by_batmis1"), (b, c, "missed_by_columba")):
            for r in x:
                if not any(near(r, o, K) for o in other):
                    why = cause((r.strand, r.contig, r.pos, r.end, r.over_n), other, L, K, lengths)
                    vs[key][why] += 1
                    if why == "unexplained" and key == "missed_by_batmis1" and len(ex) < 10:
                        ex.append(f"batmis1 misses a Columba locus: {q} {r}")
    vs["missed_by_batmis1"], vs["missed_by_columba"] = dict(vs["missed_by_batmis1"]), dict(vs["missed_by_columba"])
    if len(ALL) == 2:
        out["vs_columba"] = vs

    # First hit against the fewest edits.
    first = {}
    for lab in [x for x in ("batmis1 -m 1", "Columba -a best") if x in have and len(ALL) == 2 or
                x in have and truth is not None]:
        f = collections.Counter()
        for q in names:
            if truth is not None and q in ref_names:
                best = truth_best(truth, q, K)
            else:
                u = [r.own_edits for r in B.get(q, []) + C.get(q, [])]
                best = min(u) if u else None
            mine = valid[lab].get(q, [])
            got = min((r.own_edits for r in mine), default=None)
            if best is None and got is None:
                f["no_hit"] += 1
            elif got is None:
                f["missing"] += 1
                if lab == "batmis1 -m 1" and len(ex) < 10:
                    ex.append(f"first hit missing: {q} best={best}")
            elif best is None or got < best:
                f["better_than_truth"] += 1
            else:
                f["best" if got == best else "worse"] += 1
        first[lab] = dict(f)
    out["first"] = first

    # True origin of the first hit (simulated reads).
    if ctx.get("simulated"):
        org = {}
        for lab in [x for x in ("batmis1 -m 1", "Columba -a best") if x in have]:
            o, byk = collections.Counter(), collections.defaultdict(lambda: [0, 0, 0])
            for q in names:
                if not is_sim(q):
                    o["random_mapped" if valid[lab].get(q) else "random_unmapped"] += 1
                    continue
                c, p0, s, k = origin(q)
                byk[k][0] += 1
                mine = valid[lab].get(q, [])
                r = primary(mine) or (min(mine, key=lambda x: x.own_edits) if mine else None)
                if r is None:
                    o["unmapped"] += 1
                    byk[k][2] += 1
                elif r.contig == c and r.strand == s and abs(r.pos - p0) <= 25:
                    o["correct"] += 1
                    byk[k][1] += 1
                else:
                    # A tie: the origin has an alignment as good (referee or the other all-hits run).
                    at = None
                    if truth is not None and q in ref_names:
                        ends = truth.get(q, {}).get((s, c), [])
                        sc = [d for e, d, _ in ends if p0 + L - 25 <= e <= p0 + L + 8 + 25]
                        at = min(sc) if sc else None
                    else:
                        sc = [x.own_edits for x in B.get(q, []) + C.get(q, [])
                              if x.contig == c and x.strand == s and abs(x.pos - p0) <= 25]
                        at = min(sc) if sc else None
                    o["misplaced_tie" if at is not None and at <= r.own_edits else "misplaced_better"] += 1
            org[lab] = dict(o, by_k={str(k): v for k, v in sorted(byk.items())})
        out["origin"] = org
    out["examples"] = ex
    return out
