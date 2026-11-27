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

Search and output time in seconds, one core, 2,000 reads of 150 bp per class. The indexes
store every SA row; on an E. coli index that samples every 8th row, the times are within
10%.

| genome | -n | class | batmis1 `--edit` | batmis1 mismatches | Columba edit |
|---|---|---|---:|---:|---:|
| E. coli | 2 | e0 | 0.020 | 0.008 | 0.030 |
| | 2 | i1d1 | 0.020 | 0.007 | 0.024 |
| | 2 | m4 | 0.008 | 0.006 | 0.018 |
| | 2 | random | 0.005 | 0.005 | 0.009 |
| | 4 | e0 | 0.035 | 0.011 | 0.041 |
| | 4 | i1d1 | 0.035 | 0.012 | 0.036 |
| | 4 | m4 | 0.034 | 0.011 | 0.029 |
| | 4 | random | 0.008 | 0.008 | 0.011 |
| | 5 | e0 | 0.043 | 0.013 | 0.046 |
| | 5 | m4 | 0.043 | 0.014 | 0.035 |
| | 7 | e0 | 0.064 | 0.020 | 0.071 |
| | 7 | i1d1 | 0.063 | 0.023 | 0.058 |
| | 7 | m4 | 0.062 | 0.023 | 0.050 |
| | 7 | random | 0.014 | 0.014 | 0.017 |
| chr21 | 2 | e0 | 0.027 | 0.012 | 0.062 |
| | 2 | m4 | 0.010 | 0.009 | 0.032 |
| | 4 | e0 | 0.070 | 0.022 | 0.079 |
| | 4 | i1d1 | 0.056 | 0.020 | 0.068 |
| | 4 | m4 | 0.049 | 0.017 | 0.054 |
| | 7 | e0 | 0.52 | 0.060 | 0.17 |
| | 7 | i1d1 | 0.38 | 0.051 | 0.15 |
| | 7 | m4 | 0.27 | 0.047 | 0.12 |
| | 7 | random | 0.018 | 0.018 | 0.030 |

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
- The failed-check cache then took chr21 `-n 7` exact reads from 0.56 s to 0.52 s.
- **What is left on chr21 at `-n 7`:** checks at repeat copies that fail, 85% of the time
  in `Shift_Hamming` and `First_Mismatch`.
  - 135 checks per read, 89% failing, against 1.6 per read on E. coli.
  - 70% of failing checks start with 6 or 7 of the 7 changes left, at copies that agree
    with the read over only 0–19 bases of the region.
  - A failing copy is checked 2.9 times on average (up to 624), by different cases,
    prefixes and program steps.

## Not done yet

- **`-m 1`:** not checked yet.
- **chr21 at `-n 7`:** 2.3–3.1× Columba. Ideas:
  - remembering failures per locus, which needs a whole-read check on a first failure;
  - a cheap lower bound (e.g. q-gram counts) before the search;
  - a row limit chosen per genome (by its repeat content), since a limit by the budget
    left gains on chr21 only by losing as much on E. coli.
- **Hit limit:** `-m` is applied after folding, but extensions still count their rows
  toward MaxHits while searching.
- **batmis2:** not ported.
