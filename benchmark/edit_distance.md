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
- **The same rule keeps the bounds from failed half searches valid.** If read[0, d) does not
  occur, a hit has a change charged before d. The bounds give the 1|1 windows and the
  LH/RH narrow windows.
- **Two window checks are left out in edit mode.** A window can hold more changes than it
  has positions, since deletions can stack at one base. So `Windows_Possible` and
  `Window_Keep` are not used to drop cases or nodes. `Windows_Hold` still checks the end
  of a windowed path.
- **Exact seeds are still exact strings,** so the searches, shared walks, stored ranges and
  the lookup table are unchanged.
- **The half and quarter same-count drops are off in edit mode.**
  - A deletion charged to a region's first base lies outside the region. So the region
    can match exactly at a locus whose alignment still has a change charged to it.
  - Found on chr21: RH matched exactly, the read's deletion sat at the LH/RH boundary, and
    the half rule dropped the only cases that charge it.
  - The exact read stays a super-seed: no leading deletion is ever taken, and an exact
    locus is its own best alignment. So the k|0 drop and the middle third's drop remain.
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
- **Located single rows (`Edit_Verify`):** a located single-row path is one genome locus. So
  instead of walking on, the whole read is checked there. This is your shifted-Hamming
  idea, made exact as Landau–Vishkin:
  - for each change count and each diagonal (a shift of the read against the genome),
    the furthest read base is extended with the word compare that the Hamming located
    path uses (`First_Mismatch`, 32 bases a word);
  - a substitution stays on its diagonal, and an indel moves to the next one;
  - this costs O(K²) word compares.

  A per-read list of windows already checked skips repeats at the same locus.
- **Index switches (`Mm_Start_Switch`):** the seed is re-searched in the other index as its
  genome string. That is the segment with its recorded changes applied, with deletions
  ordered by walk direction.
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

- **The one chr21 miss is at a sequence of Ns.** Columba aligns the read's last 7 bases
  against N at NM 6. BatMis, as in mismatch mode, drops locations that cover an N.

The mismatch mode is unchanged: sorted SAM is identical to master over the usual matrix,
and `make test` passes.

## Speed

Search and output time in seconds, one core, 2,000 reads per class:

| genome | -n | class | batmis1 `--edit` | batmis1 mismatches | Columba edit |
|---|---|---|---:|---:|---:|
| E. coli 150 bp | 2 | e0 | 0.041 | 0.015 | 0.061 |
| | 2 | i1d1 | 0.039 | 0.013 | 0.044 |
| | 2 | m4 | 0.013 | 0.012 | 0.033 |
| | 2 | random | 0.010 | 0.010 | 0.017 |
| | 4 | e0 | 0.075 | 0.012 | 0.041 |
| | 4 | i1d1 | 0.054 | 0.013 | 0.039 |
| | 4 | m4 | 0.043 | 0.012 | 0.031 |
| | 4 | random | 0.009 | 0.008 | 0.012 |
| | 7 | e0 | 0.59 | 0.021 | 0.065 |
| | 7 | i1d1 | 0.33 | 0.024 | 0.060 |
| | 7 | m4 | 0.15 | 0.024 | 0.056 |
| | 7 | random | 0.015 | 0.015 | 0.016 |

(The `-n 2` row predates the state table.)

How we got here, on exact reads:
- **First version:** 30 s at `-n 4`, almost all of it in a full DP per located path and per
  output candidate.
- **Banded DP plus the window list:** 3 s.
- **Canonical rules plus skipping at output:** 0.16 s.
- **Landau–Vishkin in the search:** 0.12 s.
- **State table:** 0.075 s.
- **At `-n 7`:** 1.38 s became 0.59 s, and nodes per read went from 8,800 to 1,300.

What is left at `-n 7`:
- **Wide nodes near the seeds' starts.** Indels keep a node's range: an insertion keeps
  the same range, and a deletion splits it four ways. So shallow trees stay wide much
  longer than with substitutions.
- **Deferrals.** Every node at a stage's count is deferred, since an indel is always
  possible.

## Not done yet

- **`-m 1`:** not checked yet.
- **Speed at `-n 5..7` on near-exact reads:** 3–9× Columba. Ideas:
  - defer only nodes that can still take a change in their remaining tag;
  - share the state table across a read's steps where tags and counts agree;
  - an exact-locus rule: once the read's best locus is known with 0 changes, prune wide
    nodes whose strings occur only there.
- **Hit limit:** `-m` is applied after folding, but extensions still count their rows
  toward MaxHits while searching.
- **batmis2:** not ported.
