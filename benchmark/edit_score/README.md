# Edit distance and score tests: batmis1 and batmis2 against Columba, BWA-MEM and Bowtie 2

Two tests of batmis1 and batmis2 (`mappers:` in the config), on 150 bp simulated and real reads:

- **Levenshtein distance** (`--edit -n K`): against Columba (`-m edit`), with a brute-force referee on
  the small genomes.
- **Score** (`--edit --score <scheme> -n K`): against BWA-MEM and Bowtie 2 run with the same scores,
  against their defaults, and against the best score at Columba's loci.

`benchmark/edit_distance.md` describes `--edit` and `--score`; this suite is standalone (it does not use
the paper harness) and only calls `benchmark/paper/simulate_reads.py` and `prepare_reads.py`.

## Running

```sh
export EDIT_WORK=/scratch/$USER/edit_score   # genomes, indexes, reads, truth, runs
export EDIT_TOOLS=/path/to/tools             # PREFIX of benchmark/paper/build_tools.sh
cd benchmark/edit_score
python3 edit_score.py all                    # config_workstation.yaml
python3 edit_score.py -c config_hpc.yaml list
sbatch --export=ALL,EDIT_TOOLS=$EDIT_TOOLS edit_score.sbatch   # the HPC config on one node
```

On several nodes sharing one `EDIT_WORK`: run the data steps once
(`STEPS="fetch build reads index truth"`), then one job per node with disjoint selections, e.g.
`STEPS=run SETS=sim_human_indel,real_hg002,sim_human_edits` on one and the small genomes on
another; `edit_score.sbatch` passes `SETS`, `KIND`, `TOOL` and `THREADS` to `run` and `list`.
On the HPC the binaries are `build_tools.sh`'s (`$EDIT_TOOLS/bin/batmis/`), the same as the
paper benchmark's, and `index_from: ${BENCH_WORK}/index` links the paper benchmark's indexes of
the same genomes instead of building them again.

Steps: `fetch` (genomes), `build` (`brute_edit`, `rescore` into `$EDIT_WORK/bin`), `reads`, `index`,
`truth` (referee), `run [--kind correct|timing]`, `compare`, `report`; `list` shows the run matrix and
what is done, `run --dry-run` prints the commands. `--set a,b` and `--tool REGEX` select. Every step
skips what exists (a run counts as done when its `run.json` says ok), so it can be resumed.

Needs: Python 3 with PyYAML and numpy, g++ with OpenMP, curl, `/usr/bin/time`, `taskset`.

## Data (150 bp)

| set | genome | reads | what it tests |
|---|---|---|---|
| `sim_*_edits` | SARS-CoV-2, E. coli, chr21 (human on the HPC) | read i has exactly i mod 8 edits (substitutions, insertions, deletions, uniform), plus 10% random reads | sensitivity per edit count |
| `sim_*_indel` | E. coli, chr21 (human) | Illumina-like substitutions (0.1% to 1.5% along the read), 0.1% indels, 10% random | realistic reads with a known origin |
| `real_sarscov2_artic` | SARS-CoV-2 | ERR4207974 R1 (COG-UK ARTIC, NextSeq 550) | amplicons |
| `real_ecoli_mg1655` | E. coli | SRR29746198 R1 (MG1655 resequencing, NovaSeq 6000, 2×151) | real bacterial reads |
| `real_hg002_chr21` / `real_hg002` | chr21 (workstation) / GRCh38 (HPC) | SRR15395856 R1 (GIAB HG002, NovaSeq 6000, 2×151) | real human reads; against chr21 most reads have no hit |

Real reads are the run's first reads, trimmed to 150 bp; reads with N are dropped. Correctness runs
use `correct_reads` (simulated: a separate set), timing runs `reads`; the referee covers the first
`referee_reads` correctness reads.

## The referee (`brute_edit.cpp`)

Every genome end position where the read (or its reverse complement) aligns with at most K edits,
read end to end and genome free at both ends: Myers' bit-parallel algorithm in Hyyrö's block form,
with Ukkonen's cut-off, over the whole genome (about 70 ms per read on E. coli, 0.7 s on chr21, one
core). It was checked against a plain DP on SARS-CoV-2. A reference N matches nothing.

A **referee locus** is an end whose edits are the least within K positions either side (the leftmost
of equal ones). A record matches it when, on the same contig and strand, its end is within K.

## Rescoring (`rescore.cpp`)

Every record of every tool is recomputed against the genome, so no tool's own AS or NM is trusted:

- `own_edits`, `own_score`: the record's own CIGAR, under the scheme;
- `min_edits`, `opt_score`: the fewest edits and the best end-to-end score of the whole read near the
  record's locus (genome window [pos - clip - K - 8, end + clip + K + 8), affine Gotoh);
- `over_n`: the aligned genome bases hold an N.

A score is sum over aligned bases (match ? +M : -B) - sum over gaps (O + E · length), which is
Bowtie 2's AS (M = 0), BWA-MEM's AS for an end-to-end alignment, and batmis1's M · L - cost. The
schemes are batmis1's (`Score_Scheme`, `src/batmis1.cpp`): bwa-mem (1, 4, 6, 1) and bowtie2 (0, 6, 5, 3).

## Test 1: Levenshtein distance against Columba

Runs per K (1–7): batmis1 `--edit -m 0` and `-m 1`; Columba `-m edit -a all -e K` and `-a best -I
<identity>` (the highest whole identity that admits K edits; its records beyond K are ignored).
Columba's `-x` above 0 is not used: its output is broken (`benchmark/edit_distance.md`).

| column | meaning |
|---|---|
| referee loci | loci within K edits, on the referee's reads |
| batmis1 missed / Columba missed | referee loci with no matching record, by cause |
| batmis1 unconfirmed | batmis1 records whose end the referee does not have within their own edits (0 expected) |
| batmis1 lacks Columba's / Columba lacks batmis1's | on every read, records of one with no record of the other with start or end within K |
| records over K | records whose own CIGAR needs more than K edits (0 expected) |
| first hit best / worse / missing | the first hit's edits against the read's fewest (referee, else the union of both all-hits runs) |
| true origin | simulated reads: correct (within 25 bp, same strand), misplaced where the origin is as good (a tie), misplaced to a better locus, unmapped |

Causes: `over_n` (the locus covers a reference N), `overlapping` (the tool reports another locus of
the read within L: tandem repeats), `contig_edge` (within K of a contig end), `unexplained`.

## Test 2: Score against BWA-MEM, Bowtie 2 and Columba

Runs per scheme and K (4, 7): batmis1 `--edit --score <scheme> -m 1` and `-m 0`. Tools (no K):

| run | command |
|---|---|
| BWA-MEM end-to-end | `bwa mem -L 10000,10000` (clipping off; default scores = bwa-mem); `-a` for all hits |
| BWA-MEM default | `bwa mem` |
| Bowtie 2 matched | `--end-to-end --ignore-quals --mp 6,6 --rdg 5,3 --rfg 5,3 --np 1 --gbar 1`, `--sensitive` and `--very-sensitive`; `-k 100` for all hits |
| Bowtie 2 default | `--end-to-end`, `--sensitive` and `--very-sensitive` |

- **Columba check:** per read, the best `opt_score` over Columba `-a all`'s loci within K edits is the
  best score within the edit budget. batmis1 `-m 1` must reach exactly it.
- **Per tool, per read** (batmis1 `-m 1` against the tool's first record; a clipped record is compared
  by the best end-to-end score at its locus): equal; batmis1 higher, because the tool's locus is worse
  or its alignment there is not the best; tool higher, with the tool's locus needing more than K edits
  (outside batmis1's budget: expected) or within K (a batmis1 miss); only one maps.
- **tool AS ≠ CIGAR / not optimal:** the tool's records whose AS differs from the CIGAR's score, and
  whose alignment is not the best at their locus.
- **All hits:** batmis1 `-m 0`'s loci within K against the tool's all-hits records within K.

Notes for reading the tables:
- BWA-MEM's AS is the best score of its local extension, which can exceed the end-to-end score of the
  CIGAR it prints (a mismatch near the end: extension stops before it, the alignment still runs to
  the end). The comparison uses the rescored `own_score`.
- Bowtie 2 by default allows no gap within 4 bases of a read end (`--gbar 4`); the matched runs use
  `--gbar 1`.
- batmis1's cheapest alignment of a locus may use more than K edits (the locus is admitted by its
  fewest edits, then scored); such records are not counted as over K in this test.

## Timing

Every thread count of `threads:` (HPC: 1 and 16), pinned to cores `cpu`..`cpu`+t-1. Each tool,
K, mode and thread count is run `repeats` times on a one-read file, then `repeats` times on the
timing reads; the map time is the best run minus the best one-read run (index loading excluded),
and `s per million reads` divides it by the reads that run used. Peak memory is from
`/usr/bin/time -v`. Correctness runs use `correct_threads`.

Timing runs are sized (`benchmark/paper/sizing.py`, `sizing:` in the config) to take about
`target_s` (HPC: 10 min). The timing reads of a set are its first `reads` reads (HPC: 10M human,
5M otherwise); a run uses their first n (nested subsets). r1 is the probe: its size comes from
the measured smaller K of the same tool, mode and thread count (cost per read at the highest
one, times the growth per K between the two highest), or `start_reads` for the first K. Under
`min_s` with reads left it runs again at the size its own speed says fits `target_s`; over
`probe_limit_s` it is cut. r2.. use r1's final size. A run that times out runs once more with a
tenth of the reads (`attempts` in its `run.json`, `retried` in the report); only when that
times out too are larger K of that tool, mode and threads skipped.

batmis2's output is byte-identical to batmis1's by design, so its correctness runs are a spot
check (every genome but human, `mapper_check_genomes`): the report compares its rescored
records with batmis1's and flags any difference.

## Output

`$EDIT_WORK/runs/correct/<set>/<tool>/k<K>/<mode>/r0/run.json` and
`$EDIT_WORK/runs/timing/<set>/<tool>/k<K>/<mode>/t<threads>/<rep>/run.json` (command, status, wall,
peak memory, reads, node and CPU model, batmis's search/output split) and, for correctness runs, `records_<scheme>.tsv`
(rescored records; SAM files are deleted unless `keep_sam`). `compare` writes
`<results>/compare/<set>.json`, `report` writes `<results>/report.md`, which starts with every check
that needs a look.
