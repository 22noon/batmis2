# Memory: why it rose with -n, and what bounds it now

## The problem

The interim HPC report (`interim_1127`, built from master before the `levenshtein` merge) showed peak
memory rising steeply with K, and more steeply with threads:

| batmis1 | K=1 | K=4 | K=5 | K=7 |
|---|---:|---:|---:|---:|
| real HG002 100 bp, first hit, 16 threads | 7.1 GB | 17.8 GB | 27.3 GB | 69.1 GB |
| human simulated 100 bp, all hits, 16 threads | 6.2 GB | 14.5 GB | 22.5 GB | 62.1 GB |
| human simulated 100 bp, all hits, 1 thread | 5.6 GB | 8.7 GB | 11.5 GB | 13.7 GB |

- **Threads:** HG002 first hit at K=4 used 13.6 GB with 2 threads and 19.0 GB with 32.
- **batmis2:** the same.

## Three causes

### 1. Reads with a poly-G tail walking reference N runs (fixed in 94e1b6a, f199d3b, 8c15713)

- **What happened:** the index stores N as C, so a poly-G read (poly-C on the reverse strand)
  matched every base of the N runs. Its ranges of millions of rows were deferred round after round,
  then decoded.
- **Measured on chr21, 200k HG002 reads, 16 threads:**
  - master: from 823 MB to 1,429 MB at `-m 1`, and from 825 MB to 2,660 MB at `-m 0`, between K=1
    and K=7;
  - with the N-run pruning: flat, 863–925 MB.
- **On human** (about 20× chr21's N), this is the likely bulk of the HG002 first-hit growth.

### 2. Each read slot kept the largest lists any of its reads ever needed (fixed here)

- **The structure:** `Run_Batched` keeps `results`, 13 lists × 2 strands per read slot, for a block of
  `2 × threads × 4096` reads (131k at 16 threads). `Batch_Search` cleared them for every read, which
  keeps their capacity.
- **The ratchet:** `End_Stage` swaps buffers between lists. So each slot ended up holding the
  largest deferred-node lists of every read that ever passed through it.
- **The effect:** memory grew with the number of reads mapped, not with what one block needs.
  - The same 10k 40 bp reads repeated (`-n 5 -m 0`, one thread): 560 MB for 10k reads, 1,223 MB
    for 100k, and 1,667 MB for 200k.
  - At the end, the slots held 227 MB of deferred lists, 138 MB of hit lists and 76 MB of
    candidates.
  - `MALLOC_TRIM_THRESHOLD_=0` changed nothing: the memory was in use, not cached by malloc.
- **The fix:**
  - **Lane-owned lists.** A read's 13 lists now belong to the lane that searches it
    (`Mm_Lane::Local`, by strand). They are reused read after read, so they stay in cache and are
    bounded by the lanes, not the slots.
  - **Slots keep only output lists.** At the end of the read only `RL_EXACT`'s and `RL_HITS`'s hits,
    the only lists output reads, are copied to its slot (`Slot_Lists` = 2).
  - **Released after output.** Once a read is written, its slot's hit lists and candidates give back
    their memory if they grew past 32 and 16 entries (`Release_Ranges`).
  - **Lane moves.** When `Batch_Search` moves a lane (`std::swap`), the pointers into its lists
    (`Res`, `Other.Res`, the running task's `Out`) are rebased.
- **What didn't work:**
  - Freeing the lists at each read's end, or past a threshold when a slot is reused, cost 2–5% in
    search: it reallocates per read, and with 16 threads malloc contends.
  - Lending lane buffers to the slots cost about 5%: the slot's 13 cold lists are touched again at
    the read's end.
  - Keeping the lane's lists on the heap instead of in the lane cost 1–3%.

### 3. All-hits output was formatted for a whole block at once (bounded here)

- **The old way:** after the search, each thread decoded all of its part's rows (`Sa_Decode`) and
  formatted all its SAM records before the main thread wrote any. That is about 400 bytes per hit.
- **Now:** the block is written in rounds of consecutive reads whose rows sum to at most 2M
  (`BATMIS_OUT_ROWS` overrides it). A read with more rows is a round of its own. Each round is split
  among the threads and written in order.
  - Output is byte-identical, also with one read per round.
  - A block that fits one round (every first-hit run) is done exactly as before.

## Result

Peak memory, chr21, 40 bp reads at K=5 (the same 10k reads repeated):

| | 10k reads | 200k reads |
|---|---:|---:|
| batmis1 `-m 0`, 1 thread, before → after | 561 → 472 MB | 1,667 → 506 MB |
| batmis1 `-m 0`, 16 threads | 915 → 668 MB | 3,954 → 1,913 MB |
| batmis1 `-m 1`, 16 threads | 716 → 553 MB | 999 → 663 MB |
| batmis2 `-m 0`, 1 thread | 590 → 475 MB | 1,982 → 520 MB |
| batmis2 `-m 0`, 16 threads | 943 → 690 MB | 4,553 → 2,005 MB |

- **With one thread** memory no longer grows with the reads mapped (472, 467, 468 MB for 10k, 50k,
  200k), nor with K.
- **With 16 threads** what remains is the block's live data: the output hit lists of 131k reads, and
  one round of output.

Time (one core, 200k reads, median of 5–7 alternating runs, against the same source built before):

| | batmis1 search | batmis1 total | batmis2 search | batmis2 total |
|---|---:|---:|---:|---:|
| E. coli `-n 2 -m 0` | +1.2% | +0.7% | +0.6% | +0.1% |
| E. coli `-n 7 -m 1` | −1.3% | −1.7% | −0.6% | −1.2% |
| chr21 `-n 4 -m 1` | −0.7% | −1.9% | +1.4% | +0.1% |
| chr21 `-n 7 -m 0` | −0.1% | −0.5% | +0.5% | +0.1% |

Output is 3–11% faster, the 13 cold slot lists per read no longer being touched.

**Checks:**
- **Hamming:** the 6 mismatch suites for both mappers against master's builds, and HG002 `-n 1..7`
  `-m 0/1` byte-identical for both.
- **`--edit`:** 32 runs byte-identical, and batmis2 `--edit` identical to batmis1's.
- **Other:** Columba 71/72, `BATMIS2_VERIFY` with no failures, `make test`, and SAM, BAM and text
  output identical with forced output rounds.

**Still to confirm on the HPC:** GRCh38 (there is no human index locally). Rerun
`sim_human_100_timing` all hits and `real_hg002_100` first hit at K = 4, 5, 7 with 16 threads, and
compare peak memory with the table above.
