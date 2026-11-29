# Edit distance (`--edit`), a prototype in batmis1

Branch `levenshtein`. With `--edit`, `-n` is an edit (Levenshtein) distance: substitutions,
insertions and deletions each cost 1, in any mix.

- **Needs:** the reference and SAM or BAM output.
- **Reports:** one alignment per locus.
- **The mismatch mode is unchanged.**

## Why the partition schemes still hold

- **Each case is a distribution of change counts over read regions:** halves, quarters,
  thirds, eighths, and the windows' narrow constraints. The schemes stay complete if
  every change of an alignment is charged to exactly one read position.
- **The charging rule:**
  - A substitution or insertion is charged to its read base.
  - A deletion is a genome base missing from the read. One between read bases i−1 and i is
    charged to i.
    - Walking right, the walk takes it before consuming i.
    - Walking left, it takes it after consuming i.
  - So both directions put it in the same region.
  - Leading and trailing deletions are not taken; they are the same alignment, shifted.
  - **A leftward walk takes a deletion charged to its tag's first base past the tag.**
    Consuming that base ends the tag, so a node that has consumed the whole tag goes one
    level further (`Edit_Tag_End`). There it gives the hit, or takes deletions charged to
    that base. Without this level, such a deletion was never taken.
    - The old whole-read check hid the gap: it recovered the alignment from an inferior
      path at the locus.
    - The row-by-row check exposed it: one chr21 d1 locus at `-n 7`.
- **The same rule keeps the bounds from failed half searches valid.** If read[0, d) does not
  occur, a hit has a change charged before d. The bounds give the 1|1 windows and the
  LH/RH narrow windows.
- **Two window checks are left out in edit mode.** A window can hold more changes than it
  has positions, since deletions can stack at one base. So `Windows_Possible` and
  `Window_Keep` are not used to drop cases or nodes. `Windows_Hold` still checks the end
  of a windowed path.
- **Exact seeds are still exact strings,** so the searches, shared walks, stored ranges and
  the lookup table are unchanged.
- **Same-count in edit mode: only regions that start at the read's start are
  super-seeds.** These are the exact read, LH and LH's outer quarter.
  - **Why:**
    - Take seed X, as rare as an exact region H that holds it. Every alignment using X
      exactly sits where H also occurs exactly, on X's diagonal.
    - Re-aligning all of H on that diagonal costs no more, since the changes it removes
      inside H pay for the shifts it needs at H's ends.
    - At H's right end, the join is made by deletions charged to the next base, or by
      insertions of the next read bases. Both are outside H.
    - At H's left end, a shift of the other sign needs deletions just before H's first
      base, which are charged to H. So H is not exact under the charging rule, unless H
      starts at read position 0, where no leading deletion is taken.
  - **Found on chr21:** RH matched exactly, the read's deletion sat at the LH/RH boundary,
    and the RH rule dropped the only cases that charge it. So the RH and inner-quarter
    rules stay off. `Same_Target_Of` serves only LH (or `LQ_OUT`) in edit mode;
    `EDIT_SAME=0` turns that off for measuring.
  - **The exact read** takes no leading deletion either, so the k|0 drop and the middle
    third's drop remain.
    - Until 2026-11-27 they never fired in edit mode. The 0|0 step's exact hits went to
      `RL_HITS` through `Edit_Verify`, so `OP_COUNT_EXACT` saw 0.
    - Now a check that finds the whole read with 0 changes during that step records it
      in the step's list. A window already covered can only undercount, which keeps the
      rules safe.
  - **What they save now:**
    - all rules on against `--no-same-count`: 5–7% on E. coli exact reads at `-n 4..7`,
      2–3% on chr21 exact reads, nothing on reads with 4 changes;
    - per exact read at `-n 7`, the LH rule stops about 4 seed searches, and the k|0
      drop about 1 extension.
    - Little time is left in the seed cases: most of it is in the row checks.
- **`--known` is turned off,** because its table assumes ungapped positions.

## What the search does

- **Extension nodes (`Edit_Node`):** a node branches into:
  - a match;
  - substitutions;
  - an insertion of the next read base;
  - a deletion of each genome base (FM `Branch_Ranges` at the same read level).

  Each change is recorded as Edit_Kind with its charged position.
- **At the stage's count:** an extension takes the exact step and always defers the node.
  The next round's `OP_RESUME` tries the node's other moves.
- **Canonical rules,** which only remove alignments that are never better:
  - no insertion right next to a deletion (one substitution is cheaper);
  - just after inserting read base c, an equal next read base is not matched or
    substituted, only inserted. The insertion moves to the end of the run.
    - The first version forbade an insertion whenever the next base was equal.
    - That killed two consecutive insertions at a run's end, and lost 4 chr21 Alu loci.
  - a deletion of a genome base equal to the next read base is taken after that base.

  The rules apply only inside the tag, and only within one window.
- **State table (`Edit_Seen_State`):**
  - **What it does:** within one program step, a node whose state was already expanded
    with no more changes is dropped. The state is the SA range, read level, gap, last kind
    and forbidden base.
  - **Why that is safe:** the same state means the same genome strings and the same rest
    of the read.
  - **What it removes:** equal-cost permutations, such as (insert x, substitute x+1)
    against (substitute x, insert x+1), and their deferrals.
  - **Scope:** not in windowed extensions, which count change positions.
- **Small ranges stop branching (`Edit_Node`):**
  - A range of at most 8 rows is taken as that many loci. Each row's SA value is decoded
    (`Row_Sa`: LF steps to a sampled row), and only the rest of the read is checked there.
    The path's string already fixes how the bases it matched align.
  - **Why ranges, not only single rows:** at `-n 7`, most extension nodes hold 2–16 rows
    (4.3M of 4.9M nodes on E. coli exact reads), and only 31k ever narrow to one row.
    Under indels a small range keeps branching three or more ways per base without
    narrowing. Checking it row by row is far cheaper on E. coli.
  - **The limit:** `EDIT_ROWS`, default 8. Higher limits gain nothing on E. coli and cost
    on chr21, whose repeat copies mostly fail the check and would share more of the walk.
    - A test that verified a range only when its rows were one locus at shifted offsets
      (starts within 2K) lost the gain: the ranges that pay are distinct loci.
    - **A limit by the budget left trades one genome for the other** (`-n 7`, tried and
      not kept). Checking row by row only while at most 5 changes are left took chr21
      exact reads from 0.53 to 0.47 s and m4 from 0.28 to 0.22 s, but E. coli from 0.058
      to 0.078 s. Allowing 2 or 4 rows above that budget, or other cut-offs (3–6), lands
      in between; no setting gains on both. At high budgets, E. coli's small ranges are
      distinct loci that the walk would branch on, chr21's are repeat copies that fail.
- **The check (`Shift_Hamming`): your shifted-Hamming idea, used directly.**
  - Compare the rest of the read by Hamming (`First_Mismatch`, 32 bases a word) on the
    row's diagonal. At the first mismatch x, try:
    - a substitution, which goes on past x;
    - skipping one genome base (a deletion), which shifts the diagonal by one;
    - skipping read base x (an insertion), which shifts it the other way.
  - Each continuation goes on by Hamming, within the budget −n minus the changes so far.
  - **Exact:** taking each match as far as it goes before a change never loses an
    alignment.
  - **Kept polynomial by a dominance rule:** a path that reaches a diagonal with as many
    changes as an earlier one, but no further along the read, is dropped.
    - A plain depth-first search grows as 3^budget. On chr21 it made 100M calls for
      458k checks, because repeat copies that fail are reached with most of their budget.
    - A memo keyed by (diagonal, position) overflowed.
  - **Why the scheme stays complete:** any locus alignment with ≤ K changes is followed
    by some case's path. When that path becomes a small range, its rest has at most the
    remaining budget, which the check finds.
  - **Fallback:** a whole-read banded DP aligns the read instead near genome ends, and
    for rows located elsewhere with gaps (whose `Pos` may be the other end's diagonal).
- **Windows with a hit** (per read and strand) skip later checks inside them. Output
  aligns that window to its best anyway.
- **The case's limits in the check (`Edit_Caps`):** a check during a windowed extension
  keeps that case's window counts, as the FM walk does (and as Columba's search schemes do).
  - Inside the step's segment, the changes up to read position x, in walk order, are at
    most the room the windows starting at or before x have left after the path's changes.
    Positions outside the windows take none. Past the segment, the case's later steps and
    their chains allow up to −n, so the flat budget stays there.
  - **Why cumulative, not per window:** the search takes each match as far as it can, so it
    places a change at the latest position it can go. A per-window cap could then reject an
    alignment whose change slid into the next window. A cumulative cap only grows along the
    walk, so a later placement never breaks it.
  - Deletions are charged at the mismatch they are found at. In left walks that is one
    position later in walk order than the canonical charge, so the cap there is the same
    or looser.
  - The fail cache keys a capped check by its step and its windows' room as well.
  - This took chr21 `-n 7` from 0.53 to 0.23 s on exact reads, from 0.28 to 0.12 s on m4,
    and from 0.39 to 0.16 s on i1d1. E. coli is unchanged. `EDIT_CAPS=0` turns it off, for
    measuring.
- **Failed checks** are remembered per read by exactly what the check depends on: the
  anchor diagonal, where the rest starts, the direction, the strand and the budget
  (`Edit_Fails`). A later check with the same key and no more budget is skipped.
  - A failure says nothing about the locus itself, since another path may reach it with
    a cheaper prefix. So the key is the rest's start, not the locus.
  - On chr21 at `-n 7` it skips 34% of the failing checks on exact reads (26% on m4),
    and 7–13% of the time. Checks that reach the same locus by another key are 52% of
    failures but would need a whole-read check to skip safely.
  - It changes nothing on E. coli. `EDIT_FAILS=0` turns it off, for measuring.
- **Index switches (`Mm_Start_Switch`):** the seed is re-searched in the other index as its
  genome string. That is the segment with its recorded changes applied, with deletions
  ordered by walk direction.
  - The string sits at `Patched + MAXTAG/2`, and the lane records where (`Patched_At`).
  - Batch mode re-points a lane's string when it moves the lane. It used to assume the
    read's offset, so a lane moved during an edit switch searched the wrong string.
    - That lost 5 chr21 d2 loci at `-n 4` with batch 16 only.
- **Output (`Encode_Sam_Edit`):**
  - every candidate is aligned again by a banded DP (`Edit_Align`), which gives the
    CIGAR, NM and MD;
  - candidates within `-n` of each other on a strand are folded to the fewest changes;
  - windows already aligned are skipped.

## Checks

- **Truth:** Columba `-m edit -a all -e K`. Each read must be found at the same loci
  (strand, start or end within K). Columba's output passes the verifier below.
- **Read classes:** 2,000 reads each, simulated from E. coli, at 150 and 100 bp:
  - e0, exact;
  - s1, one substitution;
  - i1 and d1, one indel;
  - i1s1, d1s1, i2, d2 and i1d1, two changes;
  - m3 and m4, three or four random changes;
  - random.
- **Verifier:** for every record, it recounts the changes in the CIGAR against the genome.
  It also checks by full DP that no alignment near that locus has fewer.

| reads | `-n` | missed | extra | verifier |
|---|---|---:|---:|---|
| E. coli 150 bp, all classes | 1..7 | 0 | 0 | clean |
| E. coli 100 bp, all classes | 2, 4, 7 | 0 | 0 | clean |
| chr21 150 bp, all classes | 2, 4, 7 | 1 | 0 | clean |
| E. coli 150 bp, batch 1 | 3, 7 | 0 | 0 | clean |
| chr21 150 bp, batch 1 | 4, 7 | 1 | 0 | clean |
| E. coli 150 bp, index sampling every 8th SA row | 2, 4, 7 | 0 | 0 | |

- **The one chr21 miss is at a sequence of Ns.** Columba aligns the read's last 7 bases
  against N at NM 6. BatMis, as in mismatch mode, drops locations that cover an N.

The mismatch mode is unchanged: sorted SAM is identical to master over the usual matrix,
and `make test` passes.

## Speed

Search and output time in seconds, one core, 2,000 reads of 150 bp per class, one run each
(this run's machine was about 20% slower than earlier ones, mismatch mode included). The
indexes store every SA row; on an E. coli index that samples every 8th row, the times are
within 10%.

| genome | -n | class | batmis1 `--edit` | batmis1 mismatches | Columba edit |
|---|---|---|---:|---:|---:|
| E. coli | 2 | e0 | 0.025 | 0.010 | 0.034 |
| | 2 | i1d1 | 0.027 | 0.009 | 0.027 |
| | 2 | m4 | 0.009 | 0.008 | 0.017 |
| | 2 | random | 0.007 | 0.007 | 0.012 |
| | 4 | e0 | 0.043 | 0.014 | 0.056 |
| | 4 | i1d1 | 0.042 | 0.015 | 0.040 |
| | 4 | m4 | 0.046 | 0.014 | 0.033 |
| | 4 | random | 0.011 | 0.010 | 0.013 |
| | 5 | e0 | 0.056 | 0.018 | 0.062 |
| | 5 | i1d1 | 0.052 | 0.019 | 0.049 |
| | 5 | m4 | 0.052 | 0.018 | 0.040 |
| | 7 | e0 | 0.074 | 0.025 | 0.074 |
| | 7 | i1d1 | 0.072 | 0.030 | 0.067 |
| | 7 | m4 | 0.075 | 0.028 | 0.056 |
| | 7 | random | 0.018 | 0.020 | 0.017 |
| chr21 | 2 | e0 | 0.032 | 0.015 | 0.066 |
| | 2 | i1d1 | 0.031 | 0.012 | 0.055 |
| | 2 | m4 | 0.012 | 0.011 | 0.036 |
| | 4 | e0 | 0.078 | 0.029 | 0.084 |
| | 4 | i1d1 | 0.060 | 0.026 | 0.081 |
| | 4 | m4 | 0.054 | 0.020 | 0.062 |
| | 5 | e0 | 0.102 | 0.035 | 0.102 |
| | 5 | i1d1 | 0.082 | 0.032 | 0.089 |
| | 5 | m4 | 0.071 | 0.026 | 0.074 |
| | 7 | e0 | 0.284 | 0.070 | 0.184 |
| | 7 | i1d1 | 0.195 | 0.064 | 0.167 |
| | 7 | m4 | 0.149 | 0.051 | 0.134 |
| | 7 | random | 0.021 | 0.023 | 0.032 |

How we got here, on E. coli exact reads:

| step | `-n 4` | `-n 7` |
|---|---:|---:|
| first version (full DP per located path and output candidate) | 30 s | |
| banded DP plus the window list | 3 s | |
| canonical rules plus skipping at output | 0.16 | |
| Landau–Vishkin in the search | 0.12 | |
| state table | 0.075 | 0.59 |
| single rows by shifted Hamming (no gain: few nodes are single rows) | 0.072 | 0.57 |
| ranges of ≤ 8 rows checked row by row | 0.034 | 0.068 |

- On chr21 at `-n 7` the same change took exact reads from 2.0 s to 0.59 s. Of that,
  1.5 s to 1.1 s came from the dominance rule; the plain search was exponential.
- The failed-check cache then took chr21 `-n 7` exact reads from 0.56 s to 0.52 s, and the
  case limits in the check from 0.53 s to 0.23 s (timed together, best of 3).
- **Before the case limits, chr21 at `-n 7` spent its time on** checks at repeat copies that fail, 85% of the time
  in `Shift_Hamming` and `First_Mismatch`.
  - 135 checks per read, 89% failing, against 1.6 per read on E. coli.
  - 70% of failing checks start with 6 or 7 of the 7 changes left, at copies that agree
    with the read over only 0–19 bases of the region.
  - A failing copy is checked 2.9 times on average (up to 624), by different cases,
    prefixes and program steps.

### By how repetitive the read is (chr21, 150 bp)

- **Score:** the exact occurrences, on both strands, of the read's most repeated eighth (~19 bp,
  the smallest `-n 7` seed).
- **Reads:** chr21 e0, m4 and i1d1 pooled (6,000), binned by score.
- **Timing:** each bin timed whole, best of 3, one core. Columba is run with `-m edit -a all`.

| score | reads | `-n 4` batmis1 | Columba | ratio | `-n 7` batmis1 | Columba | ratio | share of batmis1's `-n 7` time |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 (unique) | 4,366 | 0.081 | 0.128 | 0.63 | 0.264 | 0.211 | 1.25 | 21% |
| 2–10 | 985 | 0.035 | 0.040 | 0.88 | 0.189 | 0.079 | 2.4 | 15% |
| 11–100 | 328 | 0.020 | 0.016 | 1.26 | 0.226 | 0.053 | 4.3 | 18% |
| 101–1,000 | 228 | 0.029 | 0.015 | 2.0 | 0.390 | 0.067 | 5.9 | 31% |
| > 1,000 | 93 | 0.010 | 0.006 | 1.6 | 0.200 | 0.037 | 5.4 | 16% |
| all | 6,000 | 0.175 | 0.200 | 0.87 | 1.28 | 0.45 | 2.9 | |

These figures are from before the case limits. With them, at `-n 7`:

| score | batmis1 | Columba | ratio |
|---|---:|---:|---:|
| 1 (unique) | 0.182 | 0.225 | 0.81 |
| 2–10 | 0.099 | 0.085 | 1.16 |
| 11–100 | 0.100 | 0.056 | 1.77 |
| 101–1,000 | 0.165 | 0.072 | 2.3 |
| > 1,000 | 0.059 | 0.040 | 1.47 |
| all | 0.625 | 0.485 | 1.29 |

- **Cumulative ratios with the limits:** score ≤ 10 gives 0.90, ≤ 100 gives 1.06, and ≤ 1,000 gives 1.30.

- **Cumulative ratios at `-n 7`:** score ≤ 1 gives 1.26, ≤ 10 gives 1.55, ≤ 100 gives 1.98, and
  ≤ 1,000 gives 2.6.
- **At `-n 4`,** batmis1 is faster than Columba for every cumulative set.
- **At `-n 7` (before the limits),** the loss rises with repetitiveness. The 27% of reads with a repeated eighth take
  79% of batmis1's time, at 2.4–5.9× Columba. Even unique reads are 1.25× Columba, so no
  threshold gives parity on chr21.
- **E. coli as a control.** It has 5,792 reads with score 1, 182 with 2–10 and 26 with 11–100.
  - At `-n 7`, the unique reads are 1.04× Columba, 2–10 is 1.5× and 11–100 is 2.1×.
  - At `-n 4`, the unique reads are 0.98× Columba.

### Checking rows in change order (tried, not kept)

- **The program is stratified:** rounds C = 2..K resume the chains deferred at count C and add
  round C's new seed families. But a row check searches the rest with the whole `-n` budget.
- **What was tried:** checking with the step's stage budget instead (C less the path's changes).
  - It **loses hits**: up to 431 loci per class at `-n 2..7`. A path that narrows in round C
    is checked once, and when that fails it is never put on the chain that round C + 1
    resumes. The whole-rest check replaces the chain's later rounds.
  - Making it complete would mean re-checking each failed row at every larger budget. For a
    repeat copy that fails at every budget, those costs add up to far more than one
    full-budget check.
  - The incomplete version saved only 8% on chr21 `-n 7`: 89% of the compare calls are in
    stages 6 and 7 anyway.

### Letting found hits drop seed cases (measured, not built)

- **The rule:**
  - every hit of a seed case contains its seed s exactly;
  - if the hits already found mark as many distinct occurrences of s as s's SA range holds,
    the case can only rediscover found loci, and can be dropped;
  - the exact-read Same_Count rule is the special case where only exact hits are known;
  - the argument is about loci, not change patterns, so it holds under edits.
- **How it was measured:**
  - a scratch build charged each extension's `Edit_Node` and `Edit_Verify` cycles to the seed
    search it came from;
  - offline, the found-hit sets were applied to each seed, from SAM CIGAR and MD:
    - **E:** the exact hits;
    - **H1, H2:** mismatch-mode hits with ≤ 1 or ≤ 2 mismatches ("Hamming first");
    - **ORD:** edit hits with fewer changes than the case's stage;
    - **ALL:** every hit (the upper bound);
  - 2,000 reads per class, at `-n 4` and `-n 7`.
- **Result: the droppable cases are the cheap ones.** The shares below are of the extension
  cycles (`Edit_Node` and `Edit_Verify`), which on chr21 `-n 7` are about 75% of search
  time.

| | -n | droppable seeds (of those searched) | E | H2 | ORD | ALL |
|---|---|---:|---:|---:|---:|---:|
| chr21 e0 | 7 | 79–82% | 1% | 7% | 9% | 16% |
| chr21 m4 | 7 | 0–80% | 0% | 0% | 1% | 8% |
| chr21 i1d1 | 7 | 0–82% | 0% | 0% | 2% | 5% |
| E. coli e0 | 7 | 97–99% | 54% | 59% | 60% | 68% |
| E. coli m4, i1d1 | 7 | 0–98% | 0% | 0–1% | 12–38% | 81–82% |

  - On chr21, the costly seeds are the repeated ones. Their copies are not hits, so no
    set of found hits accounts for them.
  - On E. coli the extension cycles are only about 1.5 ms of the 20 ms search, so even the
    upper bound saves almost nothing.
  - "Hamming first" (H1, H2) adds nothing over the exact hits for exact reads, and nothing at
    all for reads with changes.
  - So none of these were built.
- **Where the time is instead: output.**
  - Edit mode realigns every candidate by a banded DP (`Edit_Align`): about 6,750 cells at
    `-n 7`, plus building the text.
  - At `-n 7` that takes 37 ms of E. coli's 69 ms (search 20 ms), and 85 ms of chr21 e0's
    263 ms. Mismatch mode's output takes 1–3 ms.
  - **Done: exact candidates skip the DP.**
    - A candidate the search found with 0 changes needs no DP. Its best alignment is the
      first exact start in the window: with no changes there are no gaps, and the DP's
      ties go to the smallest end.
    - `Exact_At` finds it with word compares, falling back to the DP if none matches.
    - The SAM output is byte-identical to the DP's over 38 runs (chr21 and E. coli,
      `-n 2, 4, 7`, six classes, plus `-m 1`). `EDIT_EXACT_OUT=0` turns it off, for
      measuring.

| output time, exact reads | DP | first exact start |
|---|---:|---:|
| E. coli `-n 4` | 22.5 ms | 3.4 ms |
| E. coli `-n 7` | 38.1 ms | 4.3 ms |
| chr21 `-n 4` | 31.5 ms | 9.9 ms |
| chr21 `-n 7` | 86.6 ms | 50.4 ms (the reads' 1,253 non-exact other hits still need the DP) |

  - **Done: the other candidates by furthest reach (`Edit_Align_LV`).**
    - The DP is replaced by the shifted-Hamming idea made semi-global: per change count
      e and diagonal, the furthest read position reached, matching 32 bases a word
      (`First_Mismatch`).
      - A substitution keeps the diagonal, and a shift by one is an insertion or a deletion.
      - The read is walked from its end, every end free, within the DP's band, and it stops
        at the first e that reaches read position 0 on a diagonal the DP may start on.
    - The traceback is those moves in read order, collapsed into the CIGAR and MD by the same
      code as the DP's (`Ops_Cigar_MD`).
    - Its cost grows with (diagonals × changes) word steps, where the DP's grows with
      (read length × band) cells.
    - Near the genome's ends, and for reads with N, the DP is used. `EDIT_LV_OUT=0` uses
      the DP everywhere, for measuring.
    - **Against the DP** (chr21 and E. coli, `-n 2, 4, 7`, six classes): every read has the
      same records, NM and loci.
      - Ties differ in up to 9% of reads (m4 at `-n 7`): an equally good alignment with the
        changes placed elsewhere, or a start shifted by a few bases.
      - The verifier passes them all: CIGARs recount against the genome, and no alignment
        nearby has fewer changes.

| output time | -n | DP | furthest reach |
|---|---|---:|---:|
| E. coli m4 | 4 | 26.5 ms | 7.4 ms |
| E. coli i1d1 | 4 | 25.7 ms | 5.8 ms |
| E. coli m4 | 7 | 42.1 ms | 9.1 ms |
| E. coli i1d1 | 7 | 41.5 ms | 6.8 ms |
| chr21 e0 | 7 | 61.2 ms | 22.0 ms |
| chr21 m4 | 7 | 71.4 ms | 17.6 ms |
| chr21 i1d1 | 7 | 83.1 ms | 21.4 ms |

  - **Recording `Shift_Hamming`'s own operations in the hit** (its shifts as indels, its
    mismatches as substitutions) was planned too, so that output could skip the
    alignment.
    - A hit's own alignment is not always its locus's best: `Edit_Seen` skips later
      checks inside a hit window. So output would still have to prove that nothing better
      lies in the window, which is the same furthest-reach run up to e − 1.
    - With the run already this cheap, the recording would save only its last level and
      the traceback, so it was not built.
- **Dominance across change counts in `Shift_Hamming`** (tried, not kept):
  - dropping a state when one on its diagonal with fewer changes had reached as far would
    also cut a deletion next to an insertion, two changes landing where one substitution
    does;
  - the output was the same, and the search time was the same within noise, so the
    existing pruning already catches those paths.
  - The FM walk never takes an insertion next to a deletion (`Last_Op`).

### Hits' own counts, and outputting any alignment within -n (measured; switch only)

- **The question:** if output gave any alignment within `-n` instead of the best one (each
  hit's own alignment, with no alignment step at output), how many records would differ?
- **What measuring it found:** a hit's count was often not a whole-read count.
  - The first step of a 2- or 3-change seed (`RL_SEED_2` to `RL_SEED_4`) hands its rows on
    to the step that finishes the seed. A row check there finishes the hit, but it checks
    only the step's own side. The part of the read past the seed is never looked at.
  - So the hit's count is a lower bound: 925 of 2,228 checked hits on E. coli m4 `-n 7`, and
    4,273 of 7,160 on chr21 e0 `-n 7`. Some of them are over the limit.
  - Output is still exact, because it aligns every window whole (Columba comparisons, the
    verifier). The search only hands output some windows that turn out empty.
- **The fix, `EDIT_FULL=1` (on with `-m` > 0, see the first-hit section; off for `-m 0`):** such a row, once its side passes, is aligned
  whole in its window (`Edit_Align_LV`) and gets that count.
  - No hit's count is below its locus's best any more (E. coli and chr21, `-n 4, 7`, e0, m4,
    i1d1, d2).
  - Hits fall to about the records' number (chr21 e0 `-n 7`: 7,160 → 3,245).
  - Same records:
    - Columba, 240 runs: exact except the chr21 d2 N-stretch locus at `-n 6` and `-n 7`, which
      is missed with it off too;
    - verifier: bad = 0, including the sparse index;
    - mismatch mode, 6 suites: bad = 0;
    - `make test` passes.
  - It is slower: the search gains more than output loses (best of 3, search + output).
  - Remembering windows that aligned with nothing within `-n`, to skip later rows inside
    them, saved at most 6 ms (chr21 e0 `-n 7`), so it was dropped.

| | -n | off | `EDIT_FULL=1` |
|---|---|---:|---:|
| E. coli m4 | 4 | 16.9 ms | 18.5 ms |
| E. coli m4 | 7 | 29.7 ms | 32.3 ms |
| E. coli i1d1 | 7 | 28.9 ms | 30.1 ms |
| chr21 e0 | 7 | 179.3 ms | 188.9 ms |
| chr21 m4 | 7 | 85.2 ms | 89.3 ms |
| chr21 i1d1 | 7 | 118.0 ms | 121.5 ms |
| chr21 d2 | 7 | 124.8 ms | 125.6 ms |

- **How often a hit's own alignment would not be its locus's best**, with whole-read counts:
  - E. coli: never.
  - chr21 `-n 4`: 0–38 hits.
  - chr21 `-n 7`: 7–106 hits out of 2,584–3,245 (at most 13 of 2,000 reads), 1 to 4 changes
    more, all in repeats.
  - The placement of equal-count alignments would also differ; the furthest-reach output
    already differs from the DP's placement in up to 9% of reads.
- **Pure-mismatch hits** (s1, one substitution):
  - none uses the DP: exact hits take the first exact start, all others the furthest-reach
    run;
  - the gap-free alignment is what output gives for 3,197 of 3,332 on chr21 `-n 7` and all
    but 2–4 on E. coli;
  - for 6 of them (chr21 `-n 7`) an alignment with an indel has fewer changes;
  - the run costs about 1 µs a hit, 1.3–4.3 ms per 2,000 reads.
  - Skipping it while keeping the best alignment would need a proof that nothing in the
    window has fewer changes, which costs about as much.
- **The "any alignment" option itself is not built.** It would need:
  - `EDIT_FULL=1`;
  - `Shift_Hamming` recording its operations into the hit.
  - It would save at most output's alignment time, about 10% of the run, from which the
    1–8% above comes off.

### First hit (`-m 1`, the default) against all hits (`-m 0`), Illumina-like reads

- **Reads:** 20,000 × 150 bp from `benchmark/paper/simulate_reads.py --mode realistic
  --indel-rate 0.001 --random-fraction 0.05` (substitutions rising 0.1% → 1.5% along the
  read, 0.1% indels). The real sets (ERR4207974, HG002) are only on the HPC.
- **Partial counts lose reads under a hit limit.** The search stops at its first hits. A hit
  counted from one side only can turn out over `-n`, and output then drops it, leaving the
  read unmapped. On chr21 this happened to 5 reads at `-n 4` and 1 at `-n 7`.
  - So `EDIT_FULL` is now on whenever `-m` > 0, and stays off for `-m 0`.
  - With it on, no read is lost against `-m 0`, and `-m 0` output is unchanged.
- **Time (best of 3, search + output):**

| | `-m 0`, off | `-m 0`, `EDIT_FULL=1` | `-m 1`, off | `-m 1`, on (now default) |
|---|---:|---:|---:|---:|
| E. coli `-n 4` | 92.4 + 34.8 ms | 95.3 + 34.0 ms | 35.9 + 32.6 ms | 37.9 + 32.1 ms |
| E. coli `-n 7` | 199.4 + 43.2 ms | 209.8 + 41.9 ms | 39.8 + 38.2 ms | 42.7 + 38.1 ms |
| chr21 `-n 4` | 230.0 + 47.1 ms | 239.2 + 44.3 ms | 53.9 + 36.1 ms | 54.8 + 35.2 ms |
| chr21 `-n 7` | 1264.5 + 186.5 ms | 1438.9 + 74.1 ms | 59.4 + 42.7 ms | 60.0 + 42.1 ms |

- **With first hit, output is about half the run.**
  - Its output is 32–42 ms, against 14–16 ms for mismatch mode on the same reads, so
    aligning one candidate per read costs 18–27 ms per 20,000 reads.
  - With the DP it was 158–276 ms, so furthest reach made first-hit runs 3–4× faster.
- **The first hit is not always the read's best.**
  - 12–55 of 20,000 reads get a hit with a higher NM than their best under `-m 0`. This
    happens with or without `EDIT_FULL`.
  - Cause: a row check uses the whole budget left, so an early round can report a hit with
    up to `-n` changes before a later round finds a better locus. The stage-budget checks
    that would order them lost hits (see above).

### Gap-free output by default (`--edit-best` for the best alignment)

- **The rule:** a gap-0 candidate whose diagonal holds H ≤ (its own changes) mismatches is
  reported on that diagonal as `150M`, with no window alignment (`Encode_Sam_Edit`).
  - H ≤ own changes, so the record is never worse than the alignment the search found, and
    it is within `-n`.
  - A later candidate inside such a window is skipped when its own changes are no fewer
    than H.
  - The rest are aligned as before.
- **`--edit-best`** restores the old output: each locus's best alignment, with gaps
  leftmost. With it, output is byte-identical to 1a6e395.
- **How records differ from `--edit-best`** (E. coli and chr21, `-n 4, 7`, `-m 0, 1`):
  - Illumina-like reads, with and without 0.1% indels: 0.7–1.4% of records get a different
    CIGAR or start with the same NM. The gap-free one is chosen where the best-alignment
    output put an equally good alignment with gaps, or shifted its start.
  - In all of those runs, one record had a higher NM (chr21, `-n 7`, all hits).
  - Stratified classes: 0–41 records per 2,000-read set, all with the same NM.
  - Verifier: bad = 0 and worse = 0 everywhere. Loci against Columba are the same as with
    `--edit-best`.
- **Output time** (per 20,000 reads): 37–51 ms → 29–41 ms under `-m 1`, and 7–17 ms less under
  `-m 0`.

### First hit = best hit (`-m` > 0)

- **The problem:** a row check spends the whole budget left, so round C could report a hit
  with up to `-n` changes. That hit counted toward MaxHits at once, and the read stopped
  before a later round found a better locus (12–55 of 20,000 Illumina-like reads, and 6–42
  per 12 stratified classes).
- **The fix:** each program step carries its round (`Mm_Step::Round`: 0 up to
  `OP_COUNT_EXACT`, then the count of its next `OP_END_STAGE`, set by
  `Mm_Builder::Set_Rounds`).
  - A hit with more changes than the rounds run so far waits in `Mm_Lane::Later`.
  - `Mm_Run` adds it to the hit count once its round starts.
  - It is still output.
  - `EDIT_SETTLE=0` turns it off, for measuring.
- **Result:** no read gets a worse first hit than its best (Illumina-like reads and all
  stratified classes, `-n 4, 7`), and no read is lost.
  - First-hit results match Columba `-a best` exactly: the same mapped reads, and each
    read's best NM.
- **Cost:** search under `-m 1` grows by 5–14 ms per 20,000 reads. The gap-free output saves
  about as much.

| 20,000 reads, ms (search + output) | `-m 1` before | gap-free | best hit | both (default) | Columba `-a best` |
|---|---:|---:|---:|---:|---:|
| E. coli, indels, `-n 4` | 42.6 + 37.5 | 41.7 + 29.5 | 47.3 + 36.6 | 47.3 + 29.8 | 249.6 |
| E. coli, indels, `-n 7` | 52.0 + 46.3 | 61.3 + 41.3 | 63.1 + 50.7 | 62.2 + 37.7 | 313.2 |
| E. coli, no indels, `-n 7` | 46.7 + 43.2 | 47.8 + 29.4 | 53.2 + 44.0 | 52.6 + 29.3 | 294.2 |
| chr21, indels, `-n 4` | 62.7 + 41.3 | 65.0 + 34.2 | 73.5 + 43.4 | 73.4 + 35.9 | 603.5 |
| chr21, indels, `-n 7` | 68.2 + 47.7 | 70.6 + 36.5 | 81.9 + 50.7 | 81.8 + 38.0 | 637.9 |
| chr21, no indels, `-n 7` | 64.6 + 45.0 | 66.3 + 32.3 | 76.4 + 48.9 | 76.1 + 32.9 | 597.7 |

- **Columba runs:** one core, `-I 97` / `-I 95` (the largest NM seen is 4 and 7).
- **All hits** (`-m 0`, default output) against Columba `-a all -e K`:

| 20,000 reads, ms | batmis1 `-m 0` | Columba `-a all` |
|---|---:|---:|
| E. coli, indels, `-n 4` | 136.5 | 323.2 |
| E. coli, indels, `-n 7` | 257.9 | 666.6 |
| chr21, indels, `-n 4` | 309.7 | 759.4 |
| chr21, indels, `-n 7` | 1620.1 | 1667.5 |
| chr21, no indels, `-n 7` | 1775.2 | 1732.6 |

- **Loci, all hits:** the same as Columba's on E. coli. On chr21, 1–3 per run are missed:
  - loci that touch genome N runs, which batmis1 drops;
  - in one tandem repeat (period 3), both tools report equally good 4-change loci a few
    bases apart but pick different ones, which `cmp_loci` counts as misses.
  - These are the same with the 1a6e395 build.
- **Mismatch mode:** search time is unchanged within noise.

### Mismatches first, then indels (revisited on Illumina-like reads, not built)

- **The idea:** enumerate the mismatch hits at a budget first, and search indels only after,
  since Illumina reads carry far more substitutions than indels.
- **The reads:**
  - best NM is 0–2 for about 80% of reads, and 4 or less for 94%;
  - the best alignment needs an indel in 13–14% of reads with 0.1% indels, and under 1%
    without.
- **First hit (the default):** the edit search already takes about as long as the mismatch
  search or less, per 20,000 reads:
  - E. coli 41–48 ms against 42–70 ms;
  - chr21 72–85 ms against 75–147 ms.
  - With the round gate it stops at the read's best round. Running mismatches first would
    add a whole mismatch search to save at most the indel part, so the total couldn't drop
    below the mismatch-only time.
- **All hits:** the edit search costs the same as the mismatch search on E. coli. On chr21 it
  costs 1.3× at `-n 4` and 2.3–2.5× at `-n 7` (1,461–1,606 ms against 636–648 ms).
  - That time goes into loci that all-hits mode must report: 30,375 edit records against
    25,852 mismatch records.
  - 7,677–10,488 of them are more than 1 change above their read's best, and 1% of reads
    (in repeats) hold most of them.
  - Searching indels later cannot skip those loci, and indel checks inside a hit's window
    are already skipped.

### `--strata x`: the best stratum and x more

- **What it does:** reports, per read, only hits with at most (fewest changes found) + x.
  - The search stops at the first round past that (`Mm_Run`, using `Mm_Step::Round`). Every
    alignment with fewer changes than the round has already been found, so the result is
    exactly the full output filtered per read.
  - It turns `EDIT_FULL` on, because a partial count could set the best too low.
  - It works with any `-m`.
- **Checked against the full `-m 0` output filtered to best + x**, on Illumina-like reads, E. coli
  and chr21, `-n 4, 7`, x = 0, 1, 2: the same loci and the same record counts in every case.
  - Without `--strata`, output is byte-identical to before.
- **Against Columba `-a best -x x`:**
  - x = 0: the loci are exactly the same.
  - x ≥ 1: Columba's output is wrong. With `-x 1` it leaves 4,812 more E. coli reads unmapped
    than with `-x 0`, and for some reads it reports NM 3–4 loci while dropping their exact
    ones. Its times are given, but its output is not a reference there.

| 20,000 reads, ms (total) | all hits | x = 0 | x = 1 | x = 2 | Columba all | Columba x = 0 | x = 1 | x = 2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| E. coli, indels, `-n 4` | 130.4 | 82.6 | 100.0 | 116.1 | 423.9 | 324.4 | 468.1 | 547.2 |
| E. coli, indels, `-n 7` | 247.0 | 92.4 | 112.8 | 135.5 | 662.1 | 340.2 | 634.8 | 771.7 |
| chr21, indels, `-n 4` | 299.1 | 123.6 | 159.8 | 207.8 | 742.3 | 601.5 | 965.8 | 1065.0 |
| chr21, indels, `-n 7` | 1770.2 | 155.5 | 218.2 | 351.3 | 1754.9 | 667.7 | 1275.2 | 1511.2 |
| chr21, no indels, `-n 7` | 2019.8 | 149.7 | 210.9 | 311.5 | 1847.7 | 561.6 | 1322.7 | 1564.8 |

- **Speed against all hits:** on chr21 `-n 7`, x = 1 is 8–10× faster.
- **Speed against Columba:** batmis1 is 3.7–6.3× faster than Columba at the same x.
- **Noise:** Columba's all-hits times here are higher than in the run above (E. coli
  `-n 4`: 424 against 323 ms), so compare within a table.

### Affine gap scores (`--score [scheme]`): scoring the CIGAR, measured against scoring at alignment time

- **What it is:** an option for a more standard indel treatment. A mismatch costs A, a gap of
  length g costs O + g·E.
  - The default is now BWA-MEM's scheme, with bowtie2's, BWA-aln's and minimap2's as options
    (see "Scoring schemes" below).
  - The measurements in this section used bowtie2 end-to-end's 6,5,3, where `AS:i` is minus
    the cost.
- **What does not change:** Levenshtein mapping stays as it is:
  - `-n` still bounds the edits a locus may need;
  - the search, the loci, the partition schemes, and `--strata` (in edits).
- **Three ways to assign the score**, measured by a scratch tool (`score_study.cpp`, a semi-global
  Gotoh per record in a ±(K + 8) window) on the Illumina-like reads:
  - **(a)** recount the reported CIGAR (M/X/I/D runs);
  - **(b)** the cheapest of the fewest-edit alignments, which is what a cost-aware tie-break in the
    aligner could reach;
  - **(c)** the true cheapest alignment, which is what scoring at alignment time (Gotoh, or its
    furthest-reach form WFA) would give.

| records whose cost is above (c) | (a), gap-free default | (a), `--edit-best` | (b) |
|---|---:|---:|---:|
| first hit, E. coli and chr21, `-n 4` and `-n 7` | 5–37 of ~19,000 | 136–209 | 0–1 |
| all hits, E. coli | 35–88 of ~21,000 | 166–240 | 0–13 |
| all hits, chr21 | 73–637 of 24,000–33,000 | 276–1,083 | 0–16 |

- **Why (a) misses:**
  - mostly +2 or +4: an insertion and a deletion a few bases apart, where the same number of
    mismatches is cheaper;
  - +1: a 2-base gap at a read end (cost 11) against 2 mismatches (12).
- **Gap-free helps:** the gap-free default is closer to (c) than `--edit-best`, because it
  prefers mismatches.
- **Ranking:** no read's top locus changes when loci are ranked by (c) instead of by edits.
- **Beyond `-n`:** (c) needs more than `-n` edits in at most 8 records per run.
- **Built: (a) with one refinement.**
  - A gap-free candidate with H mismatches, where A·H > O + E (a gap could be cheaper), also gets
    the window's fewest-edit alignment, and the cheaper of the two is kept.
  - Loci fold and rank by cost (then edits).
  - Code: about 40 lines (`Score_Cost`, `Encode_Sam_Edit`, and the AS tag in `sam_writer.hpp`).
- **Checks:**
  - AS equals the recounted cost for every record;
  - without `--score`, output is byte-identical to 670b05e (`-m 0`, `-m 1`, `--strata`,
    `--edit-best`);
  - first hit's cost equals the cheapest all-hits record's, except 1 chr21 read per run. The
    `-m` gate still counts edits; a cost gate, with LB(R) = min(R·A, O + R·E), was not built.
- **Against bowtie2 end-to-end** (`--mp 6,6 --rdg 5,3 --rfg 5,3 --np 1 --gbar 1 --very-sensitive`,
  `--score-min C,-8K`), chr21, best AS per read on reads both map:

| | equal | batmis1 better | bowtie2 better |
|---|---:|---:|---:|
| `-n 7`, with indels | 18,956 | 2 | 36 |
| `-n 7`, without indels | 18,992 | 4 | 4 |

  - At `-n 4`, bowtie2 maps 116–173 more reads because its cost limit (32) admits 5
    mismatches (30). The budgets differ, not the scores.
- **Time:** search is unchanged, and output gains 5–16 ms per 20,000 reads.
- **Then built: scoring at alignment time, now `--score`'s default (`EDIT_WFA=0` keeps the CIGAR
  scoring above).**
  - **The aligner, `Edit_Align_WFA`:** furthest reach with affine gaps (the wavefront
    algorithm), in `Edit_Align_LV`'s window and band.
    - For each cost s and diagonal it keeps the lowest read position reached in three states:
      M (after a match or substitution), I (inside an insertion), D (inside a deletion).
    - Matches are taken 32 bases a word, walking from the read's end with both ends free.
    - The traceback goes through `Ops_Cigar_MD`.
  - **Each candidate:**
    1. `Edit_Align_LV` first: a locus needs an alignment within `-n` changes, as without
       `--score`.
    2. Its cost is an upper bound. If it equals the least any alignment with that many changes
       can cost (`Score_Least`: all substitutions, or one gap and the rest as cheap as they
       come), it is the cheapest.
    3. Otherwise WFA looks for a cheaper alignment up to that cost minus 1.
  - **Speed-ups, each checked:**
    - match-state points no further on their diagonal than a cheaper cost reached are dropped.
      This is exact: the cheaper point completes at no more cost, because its alignment either
      crosses the same row on that diagonal or leaves it, which pays for a gap there too. AS
      is unchanged on every set;
    - costs no state reaches are skipped;
    - the LV bound above. Running WFA on every candidate, 31,306 of 52,222 calls on chr21 `-n 7`
      all hits found nothing within the budget and ran all 57 costs. The bound removes them,
      and AS is unchanged on every set.
  - **Result against the Gotoh reference:**
    - every record has the window's cheapest alignment, except 1 record in a chr21 tandem
      repeat whose cheaper alignment starts just outside its window, at the neighbouring
      locus;
    - AS equals the recounted cost everywhere;
    - records and loci are the same as without `--score`.
  - **Against bowtie2, chr21 `-n 7`:** best AS is equal on 18,989 and 18,995 reads; batmis1 is
    better on 4–5, bowtie2 on 1 (the first-hit read below).
  - **First hit then stopped by edits:** 1 chr21 read per run got a first hit costing more than
    its cheapest all-hits record.
- **Stop by cost (`-m` > 0 with `--score`; `EDIT_COST_STOP=0` stops by edits, as before):**
  - **The bound:** at round R every alignment with fewer than R changes has been found, and one
    with R or more costs at least `Score_Least(R)`, that is min(R·A, O + E + (R − 1)·min(A, E)).
  - **The gate:** a hit counts toward `-m` once its cost is no more than that.
    - `Mm_Lane::Later` is keyed by cost.
    - `Edit_Verify` hits use their window's cheapest cost (`Edit_Window_Cost`: LV, then WFA
      bounded by its cost).
    - Range hits (`Edit_Push`, `Edit_Tag_End`, via `Edit_Count`) use their path's cost, which is
      at least the locus's cheapest, so safe.
  - **Result:** no first hit costs more than its read's cheapest all-hits record, on the
    Illumina-like reads (12–55 per run with no gate) and all 12 stratified classes. No read is
    lost.
  - **Cost:** first-hit search takes 1.7–2.5× longer per 20,000 reads, for example chr21 `-n 7`
    69 → 175 ms and E. coli `-n 7` 48 → 110 ms.
    - It is inherent to 6,5,3, where an extra gap base costs only 3.
    - A 2-mismatch hit (12) must wait for round 2 to finish, since a 2-base gap costs 11. A
      3-mismatch hit (18) waits for round 5.
    - With edits it could stop one round sooner.
- **Scoring schemes (`--score [scheme]`; BWA-MEM when none is named):**

| scheme | match M | mismatch B | gap of length g | cost per mismatch, insertion, deletion |
|---|---:|---:|---|---|
| `bwa-mem` (default) | 1 | 4 | 6 + g | 5, 6 + 2g, 6 + g |
| `bowtie2` (end-to-end) | 0 | 6 | 5 + 3g | 6, 5 + 3g, 5 + 3g |
| `bwa-aln` | 0 | 3 | 11 + 4g | 3, 11 + 4g, 11 + 4g |
| `minimap2` (short reads) | 2 | 8 | 12 + 2g | 10, 12 + 4g, 12 + 2g |
| `M,B,O,E` or `A,O,E` | as given | | | |

  - **The match score:** the read is aligned whole, so an aligner's score is M·L less a cost.
    - A mismatch costs B + M; an insertion's bases each lose their match too (O + g·(E + M)); a
      deletion costs O + g·E.
    - So insertions and deletions extend separately (`Score_EI`, `Score_ED`), and AS:i is M·L
      minus the cost, the aligner's own score for that alignment.
  - **minimap2:** its second gap cost (32 + g) is never the lower within `-n` 7. Its costs are
    then exactly twice BWA-MEM's, so the alignments and ranking are the same and only AS
    differs.
  - **Checks:**
    - the Gotoh reference (now with separate insertion and deletion costs and the match term)
      agrees for every scheme: AS correct on every record, every record the window's cheapest,
      E. coli and chr21, `-n 4` and `-n 7`, `-m 0` and `-m 1`;
    - `--score bowtie2` is byte-identical to `--score 6,5,3`, and to 23038d0's `--score 6,5,3`;
    - first hits are the best-scoring under BWA-MEM and BWA-aln, with no read lost.
  - **BWA-MEM prefers long gaps:** a 3-base deletion (9) beats 2 mismatches (10). At `-n 7`, 76 of
    30,375 chr21 records get a higher NM than the fewest-edit alignment.
    - On these reads it also finds the one chr21 locus next to an N run that the edit output
      misses (Columba's loci are all found at `-n 4` and `-n 7`).
  - **The cost stop under each scheme** (first hit, 20,000 Illumina-like reads with indels, ms
    search + output; measured with the machine at load ~2.7):

| | edit | `bwa-mem` | `bwa-mem`, `EDIT_COST_STOP=0` | `bowtie2` | `bwa-aln` |
|---|---:|---:|---:|---:|---:|
| E. coli `-n 4` | 51 + 32 | 116 + 69 | 66 + 74 | 112 + 68 | 89 + 44 |
| E. coli `-n 7` | 61 + 36 | 166 + 87 | 63 + 86 | 140 + 85 | 119 + 52 |
| chr21 `-n 4` | 82 + 39 | 174 + 77 | 86 + 74 | 151 + 70 | 131 + 48 |
| chr21 `-n 7` | 93 + 42 | 390 + 112 | 88 + 93 | 213 + 98 | 197 + 58 |

  - **Why BWA-MEM's cost stop is the slowest:** an extra gap base costs only 1 there, so an
    alignment with R changes can cost as little as R + 6. A 2-mismatch hit (10) waits for
    round 4, and a 3-mismatch hit (15) for the whole `-n` 7 budget.
  - **Stopping by edits instead** is 2–4× faster in search, and on these reads it gives a
    lower-scoring first hit to 1 chr21 read per run.
  - **All hits** (`-m 0`): BWA-MEM's search is as before, and output takes 1.6–1.9× as long
    (chr21 `-n 7`: 192 → 373 ms).
### At most G gaps (`--max-gaps G`, BWA-aln's `-o`): built as an option, no speed gain

- **What it does:** alignments may hold at most G (1–3) gaps, where a gap is one contiguous run
  of insertions or of deletions. A locus is reported only if it has an alignment within `-n`
  edits and G gaps. The output alignment is the fewest-edit or, with `--score`, the cheapest
  one within the gaps.
- **What it changes** (one gap, BWA-MEM scoring, 20,000 Illumina-like reads):
  - with 0.1% indels, 150–175 reads become unmapped (their only alignments have two indels),
    and 8–41 others get a lower best score;
  - without indels, no read changes;
  - in all-hits mode, 4–361 secondary loci per run drop, in repeats.
  - On real Illumina reads, with far fewer indels, the effect should be smaller.
- **The output side:** `Edit_Align_WFA_G`, the affine furthest-reach aligner with a layer per gap
  used.
  - A gap opens from the match state of layer g − 1 into layer g.
  - A match-state point is dropped when a cheaper cost reached as far on its diagonal with no
    more gaps.
  - With unit costs it gives the fewest edits within the gaps (`Fewest_Changes`). That runs only
    when `Edit_Align_LV`'s alignment has more gaps than allowed.
- **The search stays unlimited by default:** it finds every locus within `-n`, so every one
  within G gaps too. The `-m` stop keys keep to the limit:
  - verified hits use their window's fewest edits (or cost) within the gaps;
  - range hits whose path has more gaps never count early.
- **The limited search (`EDIT_GAP_SEARCH=1`), measured:**
  - The walk drops paths past G gaps (`Gap_Opens`, counted from the recorded changes whatever
    their order), and the row check counts gaps (`Shift_Search::Search_G`).
  - To stay exact it needs two changes. The deletion shift (`Del_Shift`) is off, since inside a
    deletion run it splits one gap in two. And a gap may extend through a matching base, since
    `Search` branches only at mismatches.
  - Without them, 1–15 loci per run were lost.
- **Before building, I counted the work a limit would cut:**
  - 31–46% of FM nodes on chr21 `-n 7` (`--score` first hit, and all hits) carry two or more gaps;
  - 12–21% of row checks carry two or more gaps, and 39% one.
  - That suggested a large gain. It did not come: those paths are cheap dead ends, and the
    exactness changes add more work than the pruning removes.
- **Checks** (E. coli and chr21, `-n 4` and `-n 7`, the Illumina-like sets and the 12 stratified
  classes, against `single_gap.cpp`, a one-gap Gotoh over each unlimited record's window):
  - loci exact, none missing or extra;
  - no CIGAR with two gaps;
  - every AS is the cheapest one-gap alignment, except one tandem-repeat record;
  - first hits are the best, by edits and by BWA-MEM score, with no read lost;
  - without `--max-gaps`, output is byte-identical to adbbcec.

| ms, 20,000 reads with indels (search + output) | edit | edit, one gap | `--score` | `--score`, one gap | one gap, limited search |
|---|---:|---:|---:|---:|---:|
| E. coli `-n 7`, first hit | 50 + 29 | 74 + 31 | 134 + 70 | 146 + 79 | 151 + 76 |
| E. coli `-n 7`, all hits | 212 + 36 | 212 + 39 | 213 + 78 | 213 + 85 | 215 + 86 |
| chr21 `-n 4`, first hit | 65 + 31 | 80 + 31 | 133 + 59 | 138 + 64 | 143 + 63 |
| chr21 `-n 7`, first hit | 78 + 35 | 112 + 38 | 331 + 97 | 361 + 111 | 374 + 105 |
| chr21 `-n 7`, all hits | 1369 + 176 | 1549 + 202 | 1557 + 354 | 1509 + 380 | 1575 + 368 |

- **Timing caveat:** measured at load 1.4–2.5; all-hits chr21 times vary by about ±10% between
  runs.
- **Where it is slower:** first hit is 3–9% slower with `--score` and 17–48% slower without. The
  extra time is the per-hit edit count within the gaps that the stop needs.
- **So it is not the default:** it is an option for BWA-aln-like output, not a speed-up.

### Scoring at alignment time: no DP, and output times

- **No DP in the scoring path:**
  - The cost always comes from the furthest-reach aligners: `Edit_Align_LV`, then `Edit_Align_WFA`.
  - The edit DP (`Edit_Align`) is only the fallback where they cannot run: near the genome's ends,
    a band over 128 diagonals, or `-n` above 7. There the fewest-edit alignment is scored from its
    CIGAR.
  - It ran 0 times out of 20,000–87,000 alignments per run on the Illumina-like reads.

| output ms, 20,000 reads | edit | `--score`, CIGAR (`EDIT_WFA=0`) | `--score` (WFA) |
|---|---:|---:|---:|
| E. coli, indels, `-n 4`, `-m 1` | 29.3 | 34.6 | 53.2 |
| E. coli, indels, `-n 7`, `-m 1` | 31.3 | 40.1 | 73.7 |
| E. coli, indels, `-n 7`, `-m 0` | 39.0 | 49.1 | 92.6 |
| chr21, indels, `-n 4`, `-m 1` | 35.9 | 42.2 | 63.9 |
| chr21, indels, `-n 7`, `-m 1` | 38.1 | 49.1 | 90.5 |
| chr21, indels, `-n 7`, `-m 0` | 188.3 | 204.0 | 357.9 |
| chr21, no indels, `-n 7`, `-m 0` | 203.6 | 221.8 | 424.2 |

  - Search time does not change. A first-hit run costs about 25–50 ms more per 20,000 reads, so
    on chr21 `-n 7` the total goes from about 130 to 180 ms.

### Against bwa mem, bwa aln and bowtie2

- **Setup:**
  - the realistic reads with indels (`simulate_reads.py --mode realistic --indel-rate 0.001`):
    19,000 simulated 150 bp reads plus 1,000 random ones;
  - one core (`taskset`), single thread, the tools' defaults unless shown;
  - time is the best of 3 wall times minus the same run with one read, so index loading is
    excluded; batmis1 runs first hit (`-m 1`, its default);
  - a read is correct when its primary record is on the simulated strand within 25 bp of the
    simulated start, after soft clipping.
- **bwa aln with batmis1's budget:** `-n K -o K -e K -i 0 -d 0 -l 999`. That allows K differences,
  up to K gap opens and extensions, indels anywhere, and no seed.
- **Tools:** bwa 0.7.19 and bowtie2 2.5.4 (`--end-to-end`, `--sensitive` default and
  `--very-sensitive`).

| E. coli | map s | mapped | correct | misplaced | unmapped | random mapped |
|---|---:|---:|---:|---:|---:|---:|
| bwa mem | 0.713 | 19,000 | 18,745 | 255 | 0 | 0 |
| bwa aln (default) | 0.809 | 18,797 | 18,550 | 247 | 203 | 0 |
| bowtie2 `--sensitive` | 1.922 | 19,000 | 18,743 | 257 | 0 | 0 |
| bowtie2 `--very-sensitive` | 2.377 | 19,000 | 18,743 | 257 | 0 | 0 |
| bwa aln, budget 4 | 1.183 | 18,763 | 18,503 | 260 | 237 | 0 |
| batmis1 `--edit -n 4` | 0.081 | 18,763 | 18,497 | 266 | 237 | 0 |
| batmis1 `--edit -n 4 --score` | 0.150 | 18,763 | 18,499 | 264 | 237 | 0 |
| bwa aln, budget 7 | 22.067 | 18,879 | 18,622 | 257 | 121 | 0 |
| batmis1 `--edit -n 7` | 0.098 | 18,997 | 18,727 | 270 | 3 | 0 |
| batmis1 `--edit -n 7 --score` | 0.242 | 18,997 | 18,729 | 268 | 3 | 0 |

| chr21 | map s | mapped | correct | misplaced | unmapped | random mapped |
|---|---:|---:|---:|---:|---:|---:|
| bwa mem | 2.313 | 19,000 | 18,095 | 905 | 0 | 0 |
| bwa aln (default) | 2.926 | 18,810 | 17,944 | 866 | 190 | 0 |
| bowtie2 `--sensitive` | 5.115 | 18,998 | 18,100 | 898 | 2 | 0 |
| bowtie2 `--very-sensitive` | 7.264 | 18,999 | 18,076 | 923 | 1 | 0 |
| bwa aln, budget 4 | 3.925 | 18,765 | 17,865 | 900 | 235 | 0 |
| batmis1 `--edit -n 4` | 0.116 | 18,765 | 17,875 | 890 | 235 | 0 |
| batmis1 `--edit -n 4 --score` | 0.226 | 18,765 | 17,872 | 893 | 235 | 0 |
| bwa aln, budget 7 | 64.702 | 18,831 | 17,933 | 898 | 169 | 0 |
| batmis1 `--edit -n 7` | 0.125 | 18,998 | 18,098 | 900 | 2 | 0 |
| batmis1 `--edit -n 7 --score` | 0.474 | 18,998 | 18,094 | 904 | 2 | 0 |

- **Speed:**
  - batmis1 `--edit -n 7` is 7–19× faster than bwa mem and 20–41× faster than bowtie2
    `--sensitive`;
  - it is 180–520× faster than bwa aln with the same budget;
  - with `--score` it is still 3–5× faster than bwa mem.
- **Hits:**
  - at `-n 7`, batmis1 maps all but 2–3 of the simulated reads. Those need more than 7 edits; bwa mem
    maps them by soft clipping. bowtie2 maps about the same number;
  - with the same budget, bwa aln maps the same reads as batmis1 at 4 edits. At 7 edits it misses
    118 (E. coli) and 167 (chr21) of them. The cause is not checked; it is likely bwa aln's
    backtracking limits (`-m`, `-R`);
  - no tool maps a random read.
- **Misplaced reads are repeat ties:**
  - 255 of bwa mem's 255 misplaced E. coli reads, and 904 of its 905 chr21 ones, have MAPQ ≤ 1;
    bowtie2's 257 and 892 of 898 do too;
  - batmis1's misplaced reads are mostly the same reads (E. coli 212 of 270, chr21 579 of 900 are
    also misplaced by bwa mem). The rest are equally good copies picked differently.
- **Scratch tools:** `scratchpad/edit/vs_tools/run.sh`, `hits.py`.

### Test suite: `benchmark/edit_score/`

- **What it is:** the standalone suite (README there). It runs:
  - `--edit` against Columba and a brute-force referee (bit-parallel Myers over the whole genome);
  - `--score` against BWA-MEM and Bowtie 2, both score-matched and at their defaults, and against
    the best score at Columba's loci;
  - on 150 bp simulated reads (exact edits per read; Illumina-like with indels) and real reads
    (ARTIC SARS-CoV-2, E. coli SRR29746198, HG002).
- **Rescoring:** every record of every tool is rescored against the genome.
- **Results:** the workstation pilot is in `benchmark/edit_score/results/workstation/report.md`.
- **Passes on the E. coli and chr21 simulated sets, ARTIC and real E. coli, K = 1–7:**
  - every referee locus is found, except tandem-repeat overlaps that Columba also merges;
  - no record is over K, and every first hit has the fewest edits;
  - `--score -m 1` equals the best score at Columba's loci;
  - no read is better placed by BWA-MEM or Bowtie 2 within the edit budget.
- **Found 1, fixed (94e1b6a): poly-G reads stalled `--edit`.**
  - **The read:** HG002 read SRR15395856.8616 (148 Gs of 150, a NovaSeq two-colour artifact) ran
    for over an hour at `-n 3 -m 0` against chr21. A pure poly-G read hung `-n 2` and above, with
    `-m 0`, `-m 1` and `--score`.
  - **Cause:** the index stores a reference N as C, so poly-G (as poly-C) matches every base of
    chr21's N runs. That gave one SA range of about 8.7M rows per gap and index direction,
    0.18–0.5G rows per read, all decoded and aligned, and none reportable. Output's check for
    windows already aligned was also linear per candidate (quadratic per read).
  - **Fix:**
    - **N-run ranges:** a range inside the SA interval of C^T (T = read length − `-n`) is dropped
      before decoding when no C^T window of the genome is free of N (`Setup_N_Rows`). That is
      exact: every row of such a range lies over an N. `EDIT_N_ROWS=0` keeps them.
    - **Windows over N:** a window whose core holds an N is not aligned.
    - **Windows already aligned:** these are kept ordered by centre (n log n).
  - **Result:**
    - **Speed:** the poly-G reads now take 0.07–0.14 s.
    - **Output:** byte-identical on 32 realistic-read runs. Columba is 71/72 with and without
      `--score`, the 6 mismatch suites and `make test` pass, and output on ordinary reads is
      0–6% slower.
    - **HG002 pilot:** every check is now exact against Columba and the other tools.
  - **The search had the same problem (f199d3b).** The HG002 `-n 7` gap to Columba (250 s per
    million reads against 54–75) was not repeats.
    - **Where it was:** the 12% of no-hit reads with a poly-G tail (a G or C run of at least 20)
      cost 3.35 s per 1,743 reads, against 0.12 s per 13,266 for the rest (Columba: 0.03 s and
      0.25 s). Their extensions followed the C run into the N runs, kept ranges of about 8.7M rows
      and spent their edits there, deferred and resumed every round. Chain resumes in round 7
      were 815 nodes per read, against 42 in Hamming mode.
    - **The fix:** `Setup_N_Rows` also finds M, the shortest run with no N-free C^M window. A node
      whose range lies inside the SA interval of C^M has just matched C^M (backward search keeps
      the newest bases first), so every alignment through it covers an N. `Edit_Node` drops it
      (`In_N_Search`).
    - **Result:**
      - **The poly-G-tail reads:** 3.38 s → 0.020 s per 1,743.
      - **HG002 20k, `-n 7 -m 1`:** 4.43 s → 0.84 s (Columba best: 1.34 s).
      - **HG002 20k, `-n 7 -m 0`:** 4.65 s → 1.12 s (Columba all: 1.01 s).
      - **HG002 20k, `-n 4`:** about 4× faster.
      - **Output:** byte-identical. Columba is 71/72, and the mismatch suites and `make test` pass.
    - **Hamming mode had the same weakness, milder.** It is closed the same way.
      - **HG002 20k, `-n 7 -m 0`:** the poly-G-tail reads went from search 0.336 s to 0.019 s,
        and the whole set from search 0.772 s to 0.436 s and output 0.333 s to 0.011 s.
      - **Unchanged output:** byte-identical at `-n 1` to `-n 7`, `-m 0` and `-m 1`, and the 6
        mismatch suites pass.
      - **Ordinary reads:** within noise, −0.6% to +1.1% over 9 runs on chr21. Only ranges of
        at least 1,024 rows are checked (`N_SEARCH_MIN_ROWS`). An ungated check cost 2% at `-n 7`.
      - **`-m` counting:** a hit over an N no longer counts toward `-m`. It never did on these
        reads' output.
- **Found 2: genome ends (SARS-CoV-2, its 3′ poly-A end):**
  - **A missed locus:** one read hangs one base past the genome end. It is missed at `-n 1`
    (Columba finds it) and found at `-n 2`.
  - **Scores below the best:** 1–3 reads per K score below the best alignment at their locus.
    Near genome ends the edit DP fallback is scored from its CIGAR, not by the WFA.
- **Tools' own scores:**
  - **BWA-MEM's AS** is its local extension's best, which can exceed its printed CIGAR's
    end-to-end score.
  - **Bowtie 2's default `--gbar 4`** keeps gaps away from read ends, so its alignments are not
    always the best at their locus. The matched runs use `--gbar 1`.
- **Time:** s per million reads, one thread, `-n 7`.

| set | `--edit -m 1` | `--edit -m 0` | `--score -m 1` | Columba best | Columba all | BWA-MEM | Bowtie 2 `--sensitive` |
|---|---:|---:|---:|---:|---:|---:|---:|
| real E. coli | 3.2 | 13.3 | 4.4 | 5.8 | 28.3 | 25.3 | 95.3 |
| real ARTIC | 2.7 | 8.5 | 3.4 | 3.4 | 18.5 | 13.5 | 72.2 |
| E. coli indels | 4.6 | 13.1 | 11.1 | 12.8 | 29.8 | 37.9 | 101.7 |
| chr21 indels | 6.2 | 80.5 | 22.5 | 30.5 | 79.1 | 112.6 | 226.7 |
| HG002 on chr21 | 62.6 | 83.5 | 91.2 | 74.9 | 54.1 | 253.7 | 152.9 |

### Merging into master: Hamming speed and batmis2

- **The rule:** the merge into master was to go ahead only if `--edit` did not slow mismatch-only
  (Hamming) mapping; else `batmis_lev1`/`batmis_lev2` would be separate binaries.
- **Before:** Hamming mode on the branch was 3–5% slower than master's batmis1 on every set, `-n 0`
  included (no edit code runs there). The fix (f528337) had three parts:
  - **`SARange` back to 56 bytes.** `-n` is at most 7, so `MAX_MISMATCHES_BOUND` = 8, and
    `Mismatch_Char` / `Edit_Type` take 16 bits each.
  - **The 2 KB `Mm_Lane::Later`** and the other edit state are cleared only under `--edit`.
  - **Layout:** the edit members sit at the lane's end, and `Mm_Run`'s round bookkeeping is out
    of line behind one flag. Instruction counts had been equal (+0.3%) while cycles were +3.3%,
    so this cost was layout, not work.
- **batmis2** (5355c2a) took batmis1's changes by a three-way merge (3 conflicts, both sides kept).
  The edit branches carry `Other_Start`, `Switched_Range` keeps the seed's edit fields, and its
  `SARange` stays 72 bytes.
- **Checks:**
  - batmis2 `--edit` output is byte-identical to batmis1 `--edit` (32 runs);
  - `BATMIS2_VERIFY` checked 1.2M `Other_Start` values in edit mode and 2.5M in Hamming mode, with
    no failure;
  - Hamming output is identical to master in both mappers (6 suites, HG002 `-n 1..7`).

| Hamming, median of 5 alternating runs, one core | batmis1 vs master | batmis2 vs master |
|---|---|---|
| E. coli 150 bp (realistic, u4, random), K 0–7, `-m 0/1` | −1.5 to +2.4% | −0.3 to −4.2% |
| chr21 (realistic; check sets 40, 100, 150 bp) | −3.4 to +1.2% | −0.1 to −5.6% |
| HG002 against chr21 (poly-G tails, the N-run fix) | −15 to −75% | −15 to −72% |

- **batmis2 `--edit` against batmis1 `--edit`:** 3–12% slower. That is about the gap between the
  two mappers in Hamming mode (master's batmis2 is 10–15% slower than batmis1 on these sets).
- **The decision:** one binary each. Hamming is at master's speed, so no separate
  `batmis_lev1`/`batmis_lev2`.

## Not done yet

- **`-m 1`:** not checked yet.
- **chr21 at `-n 7`:** 1.1–1.5× Columba, all of it in reads with repeated seeds. Ideas:
  - remembering failures per locus, which needs a whole-read check on a first failure;
  - a cheap lower bound (e.g. q-gram counts) before the search;
  - a row limit chosen per genome (by its repeat content), since a limit by the budget
    left gains on chr21 only by losing as much on E. coli.
- **Hit limit:** `-m` is applied after folding, but extensions still count their rows
  toward MaxHits while searching.
- **batmis2:** not ported.
