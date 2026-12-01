// batmis2: batmis1 (batmis1.cpp) with bidirectional SA ranges.
// Every SARange also keeps Other_Start, the start of the same string's range in the other
// index (revfmi <-> fwfmi), so a range is one in both: a step with c moves it past the
// rows of the range whose BWT character is $ or below c (Get_SARange, Branch_Detect); a
// single-row step leaves it; a 1-base range starts at the same row in both indexes; an
// index switch ends at the seed's own Start. Two uses (Switch_Walk, Both_Rows): an index
// switch reads the switched range off the seed instead of re-walking the seed in the
// other index, and a single row is located from either index's sampled row. The search
// is otherwise batmis1's, with the same hits (byte-identical output with --switch-walk
// --own-row). -DBATMIS2_VERIFY checks Other_Start and every other-row locate against
// the other index. What follows is batmis1's description.
//
// batmis1: the BatMis short-read mapper on a pair of one-direction FM indexes, the
// reverse index rev<genome>.bwt/.fmv and the forward index <genome>.bwt/.fmv (built by
// index/bwt_build_index): exact search, and with -n 1 to 7 hits with up to that many
// mismatches.
// By default it also loads the SA samples (.sa) and the packed genome (.pac):
// a single-row path that reaches a sampled row is finished by comparing the read
// with the genome there (see Locate). --no-ref skips them to save memory.
#include <algorithm>
#include <climits>
#include <array>
#include <cassert>
#include <cctype>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <map>
#include <memory>
#include <string>
#include <string_view>
#include <vector>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <functional>
#include <mutex>
#include <pthread.h>
#include <thread>

extern "C" {
#include "MemManager.h"
#include "BWT.h"
}

#include "fm_occ.hpp"
#include "genome_map.hpp"
#include "sam_writer.hpp"

#include <zlib.h>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

namespace {

constexpr int MAXTAG = 4096;
constexpr int MAX_MISMATCH_SEARCH = 7;  // -n up to this (Mm_Builder)
// Changes a range records (SARange::Mismatch_Pos): -n is at most MAX_MISMATCH_SEARCH, so 8 hold
// every one, and the 2-bit fields of 8 changes fit 16 bits (SARange stays 56 bytes).
constexpr int MAX_MISMATCHES_BOUND = MAX_MISMATCH_SEARCH + 1;
// Ranges with End-Start below this count their BWT characters directly (Count_Range)
// instead of a second stored-count lookup. Counting is faster up to ~256 rows (cold) and
// ~400 rows (cached), and much slower beyond; see benchmark/branch_threshold.md.
#ifdef BATMAN_BRANCHTHRESHOLD
constexpr int BRANCHTHRESHOLD = BATMAN_BRANCHTHRESHOLD;
#else
constexpr int BRANCHTHRESHOLD = 128;
#endif
constexpr unsigned char NO_BASE = 4;

// An SA range during the search. Level-1 bases of the current segment (lh, rh or
// the whole read) are accounted for, with Mismatches mismatches at Mismatch_Pos
// (read positions) against the genome bases in Mismatch_Char (2 bits each).
// Skip marks a single-row path (Start == End). With the reference loaded (Use_Ref)
// it also means located: Start = End stay on the sampled row (never 0) and Pos is
// the read's 0-based start in the forward genome, the same for revfmi and fwfmi.
// A located tag needs no rows any more: Search_* hands it to Extend_* (main
// resets Level to 1 for the next segment), and a deferred one is compared again
// at Pos when resumed. Only a finished hit has the rest of its mismatches recorded.
struct SARange {
    unsigned long Start;
    unsigned long End;
    int Level;
    char Mismatches;
    unsigned char Skip;          // nonzero: single row; with the reference, located (Pos valid)
    unsigned char Forbidden_Base = NO_BASE;  // threshold reject: base already tried at Level
    int Stage;                   // a reported mismatch hit: its stage (Result_List, Hit_Stage)
    unsigned char Mismatch_Pos[MAX_MISMATCHES_BOUND];
    uint16_t Mismatch_Char;
    // --edit: each recorded change's kind (Edit_Kind, 2 bits each, as Mismatch_Char), the
    // genome bases matched minus the read bases (insertions -1, deletions +1), and the last
    // step's kind (0: a match or substitution) for the canonical rules. They sit in what was
    // padding: an SARange is copied at every search step, and 64 bytes cost Hamming 3-5%.
    uint16_t Edit_Type = 0;
    signed char Gap = 0;
    unsigned char Last_Op = 0;
    unsigned long Pos;           // located: forward-genome start of the read
    unsigned long Other_Start = 0;  // the same string's range start in the other index
    int Anchor = 0;  // the string's start in the read (revfmi ranges) or its end (fwfmi): Locate_Other
};
static_assert(sizeof(SARange) <= 72, "SARange grew: it is copied at every search step (72 bytes, as without --edit)");
static_assert(2 * MAX_MISMATCHES_BOUND <= 16, "Mismatch_Char / Edit_Type hold 2 bits per change");

// --edit: a change's kind. A substitution or insertion is charged to its read base; a
// deletion (a genome base not in the read) between read bases i-1 and i is charged to i,
// taken before consuming i walking right (EDIT_DEL_R) and after consuming i walking left
// (EDIT_DEL_L), so that every alignment's changes fall in the same read regions whichever
// way it is walked.
enum Edit_Kind : unsigned { EDIT_SUB = 0, EDIT_INS = 1, EDIT_DEL_R = 2, EDIT_DEL_L = 3 };

struct Range {
    unsigned Start;
    unsigned End;
    int Label;
    unsigned Other;  // Other_Start
};

// A result list of the mismatch search (Result_List). The caller clears it before each search.
struct ForwardResults {
    std::vector<SARange> hits;        // exactly Count mismatches
    std::vector<SARange> mismatches;  // deferred parents at Count mismatches: resume at Level, skipping Forbidden_Base
    unsigned long hitCount = 0;       // locations in hits
};

// Empties a list; one that grew past Keep entries also gives its memory back.
// The lists are reused read after read (Batch_Search's slots, block after block): cleared only,
// each kept the largest capacity any read in its slot ever needed, so memory grew with the
// reads mapped (a few KB a read at -n 5 -m 0) instead of staying at one block's needs.
template <class T>
inline void Release_Ranges(std::vector<T>& V, std::size_t Keep = 16) {
    if (V.capacity() > Keep) std::vector<T>().swap(V);
    else V.clear();
}

// A lane's list emptied for its next read; one that some read grew past a million ranges is freed.
inline void Trim_Ranges(std::vector<SARange>& V) {
    if (V.capacity() > (std::size_t(1) << 20)) std::vector<SARange>().swap(V);
    else V.clear();
}

// Each read's result lists for -n 1 to 7 (Res[RL_LISTS]). The stages run in output
// order and add their hits to RL_HITS; End_Stage tags each with its stage, and keeps
// the stage's rejects (collected in RL_HITS.mismatches) as its chain's latest round,
// so each chain of resumed rejects holds one round, whatever the mismatch count.
enum Result_List : unsigned {
    RL_EXACT,              // 0|0 hits; its rejects are the forward chain's first round
    RL_HITS,               // every mismatch hit, in stage order; the running stage's rejects
    RL_FWD,                // the chains' latest rejects, one list each (Mm_Builder): 0|k,
    RL_BWD,                // k|0, then the seed families' in order (1|k, k|1, 2|k, k|2, 3|k for -n 7)
    RL_CHAINS_END = RL_FWD + 7,
    RL_SEED_1 = RL_CHAINS_END,  // the running stage's seeds: in the crossing's index,
    RL_SEED_2,                  // switched to it, and (2- and 3-mismatch seeds extended in
    RL_SEED_3,                  // two steps) before the switch
    RL_SEED_4,
    RL_LISTS,
    RL_NONE = 0xFF         // End_Stage: drop the rejects
};
static_assert(RL_EXACT == 0 && RL_HITS == 1, "output's lists come first (Batch_Search's Out)");

// A mismatch stage's output: the index its ranges are in (F revfmi, B fwfmi) and the
// mismatch count. Its hits carry its position in the search's table as SARange::Stage.
struct Hit_Stage {
    const char* Dir;
    int Mismatches;
};
// Tags the hits added since Tagged with Stage.
inline void Tag_Hits(ForwardResults* Res, std::size_t& Tagged, int Stage) {
    std::vector<SARange>& Hits = Res[RL_HITS].hits;
    for (; Tagged < Hits.size(); Tagged++) Hits[Tagged].Stage = Stage;
}

// Ends a stage: tags its hits, keeps its rejects as list Keep's (replacing that chain's
// previous round; RL_NONE drops them) and drops its seeds.
inline void End_Stage(ForwardResults* Res, std::size_t& Tagged, int Stage, unsigned Keep) {
    Tag_Hits(Res, Tagged, Stage);
    std::vector<SARange>& Rejects = Res[RL_HITS].mismatches;
    if (Keep != RL_NONE) Res[Keep].mismatches.swap(Rejects);
    Rejects.clear();
    for (unsigned k : {RL_SEED_1, RL_SEED_2, RL_SEED_3, RL_SEED_4}) {
        Res[k].hits.clear();
        Res[k].mismatches.clear();
        Res[k].hitCount = 0;
    }
}

MMPool* mmPool = nullptr;
using ActiveBWT = BWT;

// SA sampling of the loaded indexes: the SA value of every SA_Interval-th row is stored
// (saValue[row >> SA_Shift]). 8 for large genomes; index/bwt_build_index samples smaller ones
// more densely within a memory budget (--sa-budget). Set at load by Set_Sampling.
unsigned SA_Interval = 8, SA_Shift = 3;
unsigned long SA_Mask = 7;
inline bool Sampled(unsigned long Row) { return (Row & SA_Mask) == 0; }
inline unsigned long Sample_Index(unsigned long Row) { return Row >> SA_Shift; }

// Takes the interval of the loaded SA samples: false unless it is one power of two, at most
// 64 (Sa_Decode's spans), in both indexes (fw may be absent).
bool Set_Sampling(const ActiveBWT* rev, const ActiveBWT* fw) {
    const unsigned s = rev->saInterval;
    if (!s || s > 64 || (s & (s - 1)) || (fw && fw->saInterval != s)) return false;
    SA_Interval = s;
    SA_Mask = s - 1;
    SA_Shift = static_cast<unsigned>(__builtin_ctz(s));
    return true;
}
ActiveBWT* revfmi = nullptr;
ActiveBWT* fwfmi = nullptr;  // loaded only for -n 1

int LOOKUP_DEPTH = 6;  // --lookup: requested table depth
int LOOKUPSIZE = 6;    // depth in use, set by Build_Tables
int STRINGLENGTH = 36;

// Start-of-search tables, 4^LOOKUPSIZE entries each, filled by Build_Tables: the SA
// range of every LOOKUPSIZE-base prefix in revfmi (Forward, first base in the low
// bits) and suffix in fwfmi (Backward, last base in the low bits). Start and End
// sit together, so a lookup is one cache line. Depth: benchmark/lookup_table.md.
struct Lookup_Entry {
    unsigned Start;
    unsigned End;
    unsigned Other;  // Other_Start
};
std::vector<Lookup_Entry> Forward_Lookup;
std::vector<Lookup_Entry> Backward_Lookup;
thread_local unsigned Branch_Characters[4] = {0, 0, 0, 0};  // Branch_Detect: per thread
thread_local SARange Branch_Ranges[4];

// Reference for located singletons (see Locate). Off with --no-ref.
bool Use_Ref = false;
// Known positions (Known_Find) for single-row paths, with the reference: --known. Off by
// default: it pays only where single rows walk far to a sampled row (benchmark/known_positions.md).
bool Use_Known = false;
int Known_Limit = MAX_MISMATCH_SEARCH;  // -n: a position kept has at most this many mismatches
// Same_Count (benchmark/same_count.md): a seed case inside a half is dropped once its exact
// string is as rare as the exact half (or quarter), and RH's k|0 cases once RH is as rare
// as the exact read. Off with --no-same-count.
bool Use_Same = true;
// --switch-walk: index switches re-walk the seed's string in the other index, as
// batmis1 (Mm_Start_Switch); off (the default), they read it off the seed's
// Other_Start (Switched_Range).
bool Switch_Walk = false;
// A single row is located from either index's row (default; --own-row: its own index's
// only, as batmis1): the other row stays put on a single-row path, so it is
// tested where the path becomes single (Mm_Search_Enter, Mm_Single_Enter), the moving own
// row after each step. Needs both indexes' SA samples (fwfmi loaded for -n 0 too).
bool Both_Rows = true;
// Whether the backward table (fwfmi) is needed: -n 1 and up.
bool Need_Backward = true;
// --edit: edit (Levenshtein) distance up to -n instead of mismatches (needs the reference
// and SAM/BAM output; benchmark/edit_distance.md). Edit_Limit is -n.
bool Use_Edit = false;
int Edit_Limit = 0;
// --edit: Same_Count for seeds inside LH (EDIT_SAME=0 turns it off, for measuring).
bool Use_Edit_Same = !std::getenv("EDIT_SAME") || std::atoi(std::getenv("EDIT_SAME")) != 0;
// --edit: the read's failed rest checks are remembered (EDIT_FAILS=0 turns it off, for measuring).
bool Use_Edit_Fails = !std::getenv("EDIT_FAILS") || std::atoi(std::getenv("EDIT_FAILS")) != 0;
// --edit: a windowed extension's row check keeps its case's window counts (EDIT_CAPS=0: off, for measuring).
bool Use_Edit_Caps = !std::getenv("EDIT_CAPS") || std::atoi(std::getenv("EDIT_CAPS")) != 0;
// SA intervals of reference N runs (Setup_N_Rows, --edit and Hamming): c^T for output's ranges (N_Rows,
// N_Rows_Drop) and c^M for the search's nodes (N_Search, N_Search_Prune); [0] revfmi, [1] fwfmi.
struct N_Rows_Interval {
    unsigned long Start = 0, End = 0;
};
N_Rows_Interval N_Rows[2], N_Search[2];
bool N_Rows_Drop = false, N_Search_Prune = false;
int N_Search_Length = 0;  // M
// Whether an extension node's range (in Fmi) lies inside the N-run interval (N_Search).
// Only a wide range is looked at: a node inside the N runs keeps millions of rows (the runs' c^M
// windows), while almost every node of an ordinary extension has a few, and those then cost
// one compare of what the pop has just loaded. Pruning fewer nodes stays exact.
constexpr unsigned long N_SEARCH_MIN_ROWS = 1024;
inline bool In_N_Search(const SARange& R, const ActiveBWT* Fmi) {
    if (__builtin_expect(R.End - R.Start < N_SEARCH_MIN_ROWS, 1)) return false;
    if (!N_Search_Prune || R.Skip || !R.Start) return false;
    const N_Rows_Interval& I = N_Search[Fmi == revfmi ? 0 : 1];
    return R.Start >= I.Start && R.End <= I.End;
}
// --edit: a row a hand-on step finishes is aligned whole, so every hit's count is its whole
// read's (Edit_Verify). On with a hit limit (-m > 0), where a partial count can lose the read;
// off for all hits (-m 0), where output realigns anyway and it costs 1-8%. EDIT_FULL=0/1 forces it.
bool Use_Edit_Full = std::getenv("EDIT_FULL") && std::atoi(std::getenv("EDIT_FULL")) != 0;
// --edit with -m > 0: a hit counts toward MaxHits only once every round before its count has
// run, so the first hits are the best (Mm_Step::Round; EDIT_SETTLE=0: off, for measuring).
bool Edit_Settle = false;
bool Track_Rounds = false;  // Edit_Settle or --strata: Mm_Run follows the rounds (set once in main)
// --edit --strata x: report only hits with at most the read's best changes plus x; the search
// stops at the first round past that (Mm_Run). -1: every hit within -n.
int Edit_Strata = -1;
// --score [scheme]: affine scores for ranking --edit's alignments, in an aligner's terms: a
// match M, a mismatch -B, a gap of length g -(O + g E). The read is aligned whole, so that
// score is M L less a cost: a mismatch A = B + M, an insertion O + g EI (EI = E + M: its bases
// lose their matches), a deletion O + g ED (ED = E); AS:i is M L - cost (Score_Scheme). The
// search and its loci are unchanged; each locus is
// aligned for its cheapest alignment (Edit_Align_WFA, bounded by the fewest-change one's cost),
// and loci fold and rank by cost. EDIT_WFA=0 scores the fewest-change alignment instead.
bool Use_Score = false;
// --score with -m: hits count once no unfound alignment can cost less (EDIT_COST_STOP=0: once
// none can have fewer changes, as without --score; for measuring).
bool Use_Cost_Stop = !std::getenv("EDIT_COST_STOP") || std::atoi(std::getenv("EDIT_COST_STOP")) != 0;
int Score_A = 5, Score_O = 6, Score_EI = 2, Score_ED = 1, Score_M = 1;  // BWA-MEM's 1,4,6,1

// --score: sets the costs from a scheme: bwa-mem (match 1, mismatch 4, gap 6 + g), bowtie2
// end-to-end (0, 6, 5 + 3g), bwa-aln (0, 3, 11 + 4g), minimap2 short reads (2, 8, 12 + 2g; its
// second gap cost 32 + g is never the lower within -n 7), or M,B,O,E, or A,O,E (no match score).
bool Score_Scheme(const char* S) {
    int M = 0, B = 0, O = 0, E = 0;
    if (std::strcmp(S, "bwa-mem") == 0) M = 1, B = 4, O = 6, E = 1;
    else if (std::strcmp(S, "bowtie2") == 0) M = 0, B = 6, O = 5, E = 3;
    else if (std::strcmp(S, "bwa-aln") == 0) M = 0, B = 3, O = 11, E = 4;
    else if (std::strcmp(S, "minimap2") == 0) M = 2, B = 8, O = 12, E = 2;
    else if (std::sscanf(S, "%d,%d,%d,%d", &M, &B, &O, &E) == 4) {
    } else if (std::sscanf(S, "%d,%d,%d", &B, &O, &E) == 3) M = 0;
    else return false;
    if (M < 0 || B < 0 || O < 0 || E < 1 || B + M < 1) return false;
    Score_M = M, Score_A = B + M, Score_O = O, Score_EI = E + M, Score_ED = E;
    return true;
}

// --score: the cost of an alignment from its BAM CIGAR and its changes (NM).
int Score_Cost(const std::vector<uint32_t>& Cigar, int Changes) {
    int Cost = 0, Gap = 0;
    for (uint32_t c : Cigar) {
        const int Op = bam_cigar_op(c), Len = static_cast<int>(bam_cigar_oplen(c));
        if (Op == BAM_CINS || Op == BAM_CDEL) {
            Cost += Score_O + (Op == BAM_CINS ? Score_EI : Score_ED) * Len;
            Gap += Len;
        }
    }
    return Cost + Score_A * (Changes - Gap);
}

// --score: the least cost of an alignment with at least E changes: all substitutions, or one
// gap holding one change and the rest each as cheap as they come.
int Score_Least(int E) {
    if (E <= 0) return 0;
    const int Ext = std::min(Score_EI, Score_ED);
    return std::min(E * Score_A, Score_O + Ext + (E - 1) * std::min(Score_A, Ext));
}

// --edit --max-gaps G: alignments may hold at most G gaps (contiguous indels; 0: any). The
// walk drops paths past it (Gap_Opens), the row check (Shift_Search::Search_G) and output's
// aligners (Edit_Align_WFA_G) keep to it, and a locus is reported only if an alignment within
// -n changes and G gaps exists.
int Edit_Max_Gaps = 0;
// The search's own limit (EDIT_GAP_SEARCH=1: Edit_Max_Gaps; default 0, the search unlimited).
// Limiting the walk and the row checks is exact but no faster: paths past the limit are
// cheap dead ends, and keeping to it needs deletion runs unshifted and gaps carried through
// matching bases (benchmark/edit_distance.md). Unlimited, the search finds every locus
// within -n, so every one within the gaps too; output and the -m stop keep to the limit.
int Search_Max_Gaps = 0;
// --edit: ranges of at most this many rows are checked row by row (Edit_Node).
unsigned long Edit_Rows = std::getenv("EDIT_ROWS") ? std::strtoul(std::getenv("EDIT_ROWS"), nullptr, 10) : 8;
// Without the reference, but with the SA samples loaded (SAM/BAM output): a single-row
// path records its genome position in Pos at the first sampled row (Mark_Sampled).
bool Track_Pos = false;
constexpr unsigned long NO_POS = ~0UL;  // Pos unknown (Track_Pos: the read runs off the genome)

// A reported hit as output reads it: an SARange's output fields, 32 bytes for 72. A block's
// reads keep their hits from the search to their output (Run_Batched), and at high -n in
// repeats those are most of its memory; the search's own fields are left behind. A
// single-row hit (Skip) has no End and keeps Pos in its place.
struct Out_Hit {
    unsigned long Start;
    unsigned long End_Or_Pos;
    unsigned char Mismatch_Pos[MAX_MISMATCHES_BOUND];
    uint16_t Mismatch_Char;
    uint16_t Stage;
    char Mismatches;
    unsigned char Skip;
    signed char Gap;
    unsigned long Last() const { return Skip ? Start : End_Or_Pos; }  // its last row
    unsigned long Pos() const { return Skip ? End_Or_Pos : NO_POS; }
};
static_assert(sizeof(Out_Hit) == 32, "Out_Hit grew: a block keeps one per reported hit");

inline Out_Hit To_Out_Hit(const SARange& h) {
    Out_Hit o;
    o.Start = h.Start;
    o.End_Or_Pos = h.Skip ? h.Pos : h.End;
    std::memcpy(o.Mismatch_Pos, h.Mismatch_Pos, sizeof o.Mismatch_Pos);
    o.Mismatch_Char = h.Mismatch_Char;
    o.Stage = static_cast<uint16_t>(h.Stage);
    o.Mismatches = h.Mismatches;
    o.Skip = h.Skip;
    o.Gap = h.Gap;
    return o;
}

// A read's output list in a block (Run_Batched): RL_EXACT's or RL_HITS's hits, as Out_Hit.
struct Out_List {
    std::vector<Out_Hit> hits;
};
// The forward genome (.pac): 2 bits a base, first base in bits 7-6, followed by 16 bytes of
// padding. Mapped (Use_Mmap) or read into Pac_Buffer (LoadPac).
struct Reference {
    const uint8_t* p = nullptr;
    const uint8_t* data() const { return p; }
    uint8_t operator[](std::size_t i) const { return p[i]; }
};
Reference Pac;
std::vector<uint8_t> Pac_Buffer;  // --no-mmap
unsigned long Text_Length = 0;
uint64_t Read_Packed[MAXTAG / 32 + 1];  // current read: 32 bases a word, first base in bits 63-62

int EncodeBase(char c) {
    switch (std::toupper(static_cast<unsigned char>(c))) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return -1;
    }
}

// EncodeBase as a table (Run_Batched encodes every base of the input).
const std::array<signed char, 256> Base_Codes = [] {
    std::array<signed char, 256> T;
    for (int c = 0; c < 256; c++) T[c] = static_cast<signed char>(EncodeBase(static_cast<char>(c)));
    return T;
}();

ActiveBWT* initFMI(const char* bwtCodeFileName, const char* bwtOccValueFileName, const char* saValueFileName = nullptr) {
    const int poolSize = 524288;
    MMMasterInitialize(3, 0, FALSE, nullptr);
    mmPool = MMPoolCreate(poolSize);
    return BWTLoad(mmPool, bwtCodeFileName, bwtOccValueFileName, saValueFileName, nullptr, nullptr, nullptr);
}

// Packed defaults to the current read's Read_Packed; batched searches pass their own.
void Pack_Read(std::string_view Read, uint64_t* Packed = Read_Packed) {
    std::memset(Packed, 0, (Read.size() + 31) / 32 * sizeof(uint64_t));
    for (std::size_t i = 0; i < Read.size(); i++) {
        Packed[i / 32] |= static_cast<uint64_t>(Read[i]) << (62 - 2 * (i % 32));
    }
}

// The 32 genome bases from G0, packed as Read_Packed (first base in bits 63-62).
inline uint64_t Genome_Word(unsigned long G0) {
    const uint8_t* P = Pac.data() + G0 / 4;
    uint64_t G;
    std::memcpy(&G, P, 8);
    G = __builtin_bswap64(G);
    const unsigned Shift = 2 * (G0 % 4);
    if (Shift) G = (G << Shift) | (P[8] >> (8 - Shift));
    return G;
}

inline unsigned Ref_Base(unsigned long G) { return Pac[G / 4] >> (6 - 2 * (G % 4)) & 3; }

// --edit: the BAM CIGAR and MD:Z of an alignment given as operations in read order (M a
// match, X a substitution, I an insertion, D a deletion) from genome position Start.
void Ops_Cigar_MD(const std::vector<char>& Ops, long Start, std::vector<uint32_t>* Cigar, std::string* MD) {
    if (Cigar) {
        Cigar->clear();
        for (std::size_t n = 0; n < Ops.size();) {
            const char Op = Ops[n] == 'X' ? 'M' : Ops[n];
            std::size_t r = 0;
            while (n < Ops.size() && (Ops[n] == 'X' ? 'M' : Ops[n]) == Op) n++, r++;
            Cigar->push_back(bam_cigar_gen(r, Op == 'M' ? BAM_CMATCH : Op == 'I' ? BAM_CINS : BAM_CDEL));
        }
    }
    if (MD) {  // matches counted, mismatches and deletions as genome bases (N off the genome)
        auto Base_At = [](long G) { return G >= 0 && G < static_cast<long>(Text_Length) ? Ref_Base(static_cast<unsigned long>(G)) : 4u; };
        MD->clear();
        int Run = 0;
        long g = Start;
        bool In_Del = false;
        for (char Op : Ops) {
            if (Op == 'M') {
                Run++, g++;
                In_Del = false;
            } else if (Op == 'X') {
                *MD += std::to_string(Run);
                *MD += "ACGTN"[Base_At(g++)];
                Run = 0;
                In_Del = false;
            } else if (Op == 'D') {
                if (!In_Del) *MD += std::to_string(Run) + "^";
                *MD += "ACGTN"[Base_At(g++)];
                Run = 0;
                In_Del = true;
            } else {
                In_Del = false;
            }
        }
        *MD += std::to_string(Run);
    }
}

// --edit: the best alignment of Read (base codes) with at most K changes, the whole read
// against a genome substring starting in [G - Slack, G + Slack] (semi-global), by a DP
// over the diagonals such an alignment can use. Returns the changes (K + 1: none within K);
// Start gets the genome start, Cigar (if given) the BAM CIGAR, MD (if given) the MD:Z
// string. Ties go to the smallest end, and gaps are placed leftmost.
int Edit_Align(const char* Read, int L, long G, int Slack, int K, long& Start, std::vector<uint32_t>* Cigar = nullptr,
               std::string* MD = nullptr) {
    static thread_local std::vector<unsigned char> D, Text;
    const long Lo = G - Slack;              // column j is genome Lo + j - 1 (row i, read base i - 1)
    const int Dmin = -K, Dmax = 2 * Slack + K;  // j - i on a valid path
    const int B = Dmax - Dmin + 1;
    const unsigned char Cap = 250;
    D.assign(static_cast<std::size_t>(L + 1) * B, Cap);
    const int W = L + Dmax + 1;
    Text.resize(W + 1);
    for (int j = 1; j <= W; j++) {
        const long g = Lo + j - 1;
        Text[j] = g >= 0 && g < static_cast<long>(Text_Length) ? static_cast<unsigned char>(Ref_Base(g)) : 4;
    }
    auto At = [&](int i, int k) -> unsigned char& { return D[static_cast<std::size_t>(i) * B + k]; };
    for (int j = 0; j <= 2 * Slack; j++) At(0, j - Dmin) = 0;  // free start
    for (int i = 1; i <= L; i++) {
        const unsigned char c = static_cast<unsigned char>(Read[i - 1]);
        unsigned char Row_Min = Cap;
        for (int k = 0; k < B; k++) {
            const int j = i + Dmin + k;
            if (j < 0) continue;
            int v = Cap;
            if (j > 0) v = At(i - 1, k) + (c != Text[j]);          // diagonal
            if (k + 1 < B) v = std::min(v, At(i - 1, k + 1) + 1);  // insertion: (i-1, j)
            if (k > 0) v = std::min(v, At(i, k - 1) + 1);          // deletion: (i, j-1)
            At(i, k) = static_cast<unsigned char>(std::min<int>(v, Cap));
            Row_Min = std::min(Row_Min, At(i, k));
        }
        if (Row_Min > K) return K + 1;
    }
    int Best = K + 1, End = -1;
    for (int k = 0; k < B; k++)
        if (At(L, k) < Best) Best = At(L, k), End = k;
    if (Best > K) return K + 1;
    std::vector<char> Ops;  // reversed
    int i = L, k = End;
    while (i > 0) {
        const int j = i + Dmin + k, v = At(i, k);
        if (j > 0 && At(i - 1, k) + (Read[i - 1] != Text[j]) == v) {
            Ops.push_back(Read[i - 1] != Text[j] ? 'X' : 'M');
            i--;
        } else if (k + 1 < B && At(i - 1, k + 1) + 1 == v) {
            Ops.push_back('I');
            i--, k++;
        } else {
            Ops.push_back('D');
            k--;
        }
    }
    const int j0 = Dmin + k;  // row 0's column
    Start = Lo + j0;
    if (Cigar || MD) {
        std::reverse(Ops.begin(), Ops.end());
        Ops_Cigar_MD(Ops, Start, Cigar, MD);
    }
    return Best;
}

// For read word W against genome word G: the low bit of each base's pair (bit
// 62-2k for base k) is set where the bases differ, for bases k in [Lo, Hi) only.
inline uint64_t Mismatch_Bits(uint64_t G, int W, int Lo, int Hi, const uint64_t* Packed = Read_Packed) {
    uint64_t X = G ^ Packed[W];
    X = (X | (X >> 1)) & 0x5555555555555555ULL;
    return X & (~0ULL >> (2 * Lo)) & (Hi == 32 ? ~0ULL : ~(~0ULL >> (2 * Hi)));
}

// Mismatches between read[A..B) and genome[S+A..S+B), 32 bases at a time:
// XOR with the genome, fold each base's two bits into one, popcount.
unsigned Genome_Mismatches(unsigned long S, int A, int B, const uint64_t* Packed = Read_Packed) {
    unsigned D = 0;
    for (int W = A / 32; W * 32 < B; W++) {
        D += __builtin_popcountll(Mismatch_Bits(Genome_Word(S + W * 32), W, std::max(A - W * 32, 0), std::min(B - W * 32, 32), Packed));
    }
    return D;
}

// Appends the mismatches of read[A..B) against the genome at Tag.Pos to Tag's
// Mismatch_Pos/Mismatch_Char, in the order a walk would meet them: ascending
// read position for Right, descending otherwise.
void Record_Mismatches(SARange& Tag, bool Right, int A, int B, const uint64_t* Packed = Read_Packed) {
    auto Add = [&](int ReadPos, unsigned GenomeBase) {
        if (Tag.Mismatches >= MAX_MISMATCHES_BOUND) return;
        Tag.Mismatch_Char |= GenomeBase << (Tag.Mismatches * 2);
        Tag.Mismatch_Pos[Tag.Mismatches] = ReadPos;
        Tag.Mismatches++;
    };
    if (A >= B) return;
    if (Right) {
        for (int W = A / 32; W * 32 < B; W++) {
            const uint64_t G = Genome_Word(Tag.Pos + W * 32);
            for (uint64_t Bits = Mismatch_Bits(G, W, std::max(A - W * 32, 0), std::min(B - W * 32, 32), Packed); Bits; ) {
                const int K = (__builtin_clzll(Bits) - 1) / 2;	// lowest read position first
                Add(W * 32 + K, (G >> (62 - 2 * K)) & 3);
                Bits &= ~(1ULL << (62 - 2 * K));
            }
        }
    } else {
        for (int W = (B - 1) / 32; W >= A / 32; W--) {
            const uint64_t G = Genome_Word(Tag.Pos + W * 32);
            for (uint64_t Bits = Mismatch_Bits(G, W, std::max(A - W * 32, 0), std::min(B - W * 32, 32), Packed); Bits; Bits &= Bits - 1) {
                const int K = (62 - __builtin_ctzll(Bits)) / 2;	// highest read position first
                Add(W * 32 + K, (G >> (62 - 2 * K)) & 3);
            }
        }
    }
}

// A singleton path at a sampled row (Sampled(Start)) can stop walking: the
// stored SA value gives the read's genome position, and the rest of the read is
// compared with the packed genome. Done bases of the segment read[Offset..Offset+Len)
// are matched. Right: revfmi, which indexes the reversed genome; the row stands for
// read[0..Offset+Done). Otherwise fwfmi; the row stands for read[Offset+Len-Done..).
// Returns false if the read would run off the genome (where the walk meets $).
// Locate at any row whose SA value P is known (Row_Sa).
bool Locate_At(long P, SARange& Tag, bool Right, int Offset, int Len, int Done) {
    const long S = Right ? static_cast<long>(Text_Length) - (Offset + Done) - P : P - (Offset + Len - Done);
    Tag.Skip = 1;
    Tag.End = Tag.Start;
    if (S < 0 || S + STRINGLENGTH > static_cast<long>(Text_Length)) return false;
    Tag.Pos = S;
    return true;
}

// The SA value of any row: LF steps back to a sampled row (as Sa_Decode's single walks).
inline long Row_Sa(const ActiveBWT* fmi, unsigned long Row) {
    long Steps = 0;
    while (!Sampled(Row)) {
        if (Row == fmi->inverseSa0) return Steps;  // the whole text's row: SA value 0
        Row = BWTPsiMinusValue(fmi, static_cast<unsigned>(Row));
        Steps++;
    }
    return static_cast<long>(fmi->saValue[Sample_Index(Row)]) + Steps;
}

#ifdef BATMIS2_VERIFY
extern unsigned long Other_Checked, Other_Failed;
#endif

// Other: from the other index's row (Other_Start) instead: fwfmi's gives the string's
// start in T, read position Anchor for a revfmi range; revfmi's gives n - its end, read
// position Anchor for an fwfmi range (Both_Rows).
bool Locate(const ActiveBWT* fmi, SARange& Tag, bool Right, int Offset, int Len, int Done, bool Other = false) {
    long S;
    if (Other) {
        const ActiveBWT* O = Right ? fwfmi : revfmi;
        const long P = O->saValue[Sample_Index(Tag.Other_Start)];
        S = Right ? P - Tag.Anchor : static_cast<long>(Text_Length) - P - Tag.Anchor;
#ifdef BATMIS2_VERIFY
        // Against the own row's walk (BWTSaValue).
        const long Q = BWTSaValue(fmi, static_cast<unsigned>(Tag.Start));
        const long Own = Right ? static_cast<long>(Text_Length) - (Offset + Done) - Q : Q - (Offset + Len - Done);
        Other_Checked++;
        if (Own != S && Other_Failed++ < 5)
            std::fprintf(stderr, "Verify_Other: other row locates at %ld, own row at %ld (Right %d Offset %d Len %d Done %d Anchor %d Mismatches %d)\n",
                         S, Own, Right, Offset, Len, Done, Tag.Anchor, Tag.Mismatches);
#endif
    } else {
        const long P = fmi->saValue[Sample_Index(Tag.Start)];
        S = Right ? static_cast<long>(Text_Length) - (Offset + Done) - P : P - (Offset + Len - Done);
    }
    Tag.Skip = 1;
    Tag.End = Tag.Start;
    if (S < 0 || S + STRINGLENGTH > static_cast<long>(Text_Length)) return false;
    Tag.Pos = S;
    return true;
}

// Whether a single row's other-index row is sampled, to locate from (Both_Rows).
inline bool Other_Sampled(const SARange& T) {
    return Use_Ref && Both_Rows && T.Other_Start && Sampled(T.Other_Start);
}

// A single-row path without the reference reaching a sampled row: from now on Skip (a
// single row; the walk goes on). With Track_Pos, also the read's forward-genome start in
// Pos, read from the SA sample as Locate does (NO_POS if the read would run off the
// genome): later steps follow the same occurrence, so it stays valid, and the hit needs
// no SA walk at output. Done bases of the segment are matched at this row.
inline void Mark_Sampled(const ActiveBWT* fmi, SARange& Tag, bool Right, int Offset, int Len, int Done) {
    Tag.Skip++;
    Tag.End = Tag.Start;
    if (Track_Pos && !Locate(fmi, Tag, Right, Offset, Len, Done)) Tag.Pos = NO_POS;
}

// Mismatches in the part of the segment a located Tag has not matched yet.
unsigned Rest_Mismatches(const SARange& Tag, bool Right, int Offset, int Len, int Done, const uint64_t* Packed = Read_Packed) {
    return Right ? Genome_Mismatches(Tag.Pos, Offset + Done, Offset + Len, Packed)
                 : Genome_Mismatches(Tag.Pos, Offset, Offset + Len - Done, Packed);
}

// The first read position in [A, B) that differs from the genome at S, in the order a
// walk meets them (Right: lowest, else highest), or -1.
int First_Mismatch(unsigned long S, int A, int B, bool Right, const uint64_t* Packed = Read_Packed) {
    if (A >= B) return -1;
    if (Right) {
        for (int W = A / 32; W * 32 < B; W++)
            if (const uint64_t Bits = Mismatch_Bits(Genome_Word(S + W * 32), W, std::max(A - W * 32, 0), std::min(B - W * 32, 32), Packed))
                return W * 32 + (__builtin_clzll(Bits) - 1) / 2;
    } else {
        for (int W = (B - 1) / 32; W >= A / 32; W--)
            if (const uint64_t Bits = Mismatch_Bits(Genome_Word(S + W * 32), W, std::max(A - W * 32, 0), std::min(B - W * 32, 32), Packed))
                return W * 32 + (62 - __builtin_ctzll(Bits)) / 2;
    }
    return -1;
}

// Whether the rest of the segment matches at a located Tag (as Rest_Mismatches == 0).
// If not, Tag.Level is set to the failure depth: the segment's first Level bases (in
// the search direction) do not occur, since the located row was their only prefix.
bool Located_Matches(SARange& Tag, bool Right, int Offset, int Len, int Done, const uint64_t* Packed = Read_Packed) {
    const int X = Right ? First_Mismatch(Tag.Pos, Offset + Done, Offset + Len, true, Packed)
                        : First_Mismatch(Tag.Pos, Offset, Offset + Len - Done, false, Packed);
    if (X < 0) return true;
    Tag.Level = Right ? X - Offset + 1 : Offset + Len - X;
    return false;
}

// An exact search at a sampled row: matches if the rest of the segment does.
// On failure Tag.Level is the failure depth (Located_Matches; the whole segment when
// the read would run off the genome).
bool Search_Located(const ActiveBWT* fmi, SARange& Tag, bool Right, int Offset, int Len, int Done,
                    const uint64_t* Packed = Read_Packed) {
    if (!Locate(fmi, Tag, Right, Offset, Len, Done)) {
        Tag.Level = Len;
        return false;
    }
    return Located_Matches(Tag, Right, Offset, Len, Done, Packed);
}

// An extension of a located Tag, whose first Level-1 segment bases are matched with
// Mismatches mismatches. As the walk would: a hit at exactly Count
// mismatches (with the rest of its mismatches recorded); above Count, deferred
// unchanged, to be compared again when resumed with a larger Count.
void Extend_Located(const SARange& Tag, bool Right, int Offset, int Len, int Count, ForwardResults& Out,
                    const uint64_t* Packed = Read_Packed) {
    const int Done = Tag.Level - 1;
    const unsigned D = Tag.Mismatches + Rest_Mismatches(Tag, Right, Offset, Len, Done, Packed);
    if (D == static_cast<unsigned>(Count)) {
        SARange Hit = Tag;
        if (Right) Record_Mismatches(Hit, true, Offset + Done, Offset + Len, Packed);
        else Record_Mismatches(Hit, false, Offset, Offset + Len - Done, Packed);
        Out.hits.push_back(Hit);
        Out.hitCount++;
    } else if (D > static_cast<unsigned>(Count)) {
        Out.mismatches.push_back(Tag);
    }
}

// Prefetches the occurrence and BWT words an Occ lookup reads for row Index
// (as BWTPrefetchOccValueExplicit/BWTPrefetchBWT in index/BWT.c).
PREFETCH_ONLY void Prefetch_Row(const ActiveBWT* fmi, unsigned long Index) {
    Index -= (Index > fmi->inverseSa0);
    const unsigned long Explicit = (Index + OCC_INTERVAL / 2 - 1) / OCC_INTERVAL;
    __builtin_prefetch(fmi->occValue + Explicit / OCC_VALUE_PER_WORD * ALPHABET_SIZE);
    __builtin_prefetch(fmi->occValueMajor + Explicit * OCC_INTERVAL / OCC_INTERVAL_MAJOR * ALPHABET_SIZE);
    __builtin_prefetch(fmi->bwtCode + Index / CHAR_PER_WORD);
    __builtin_prefetch(fmi->bwtCode + Explicit * OCC_INTERVAL / CHAR_PER_WORD);
}

// Counts each base among the BWT characters of rows Start..End. Row inverseSa0
// holds $, which is not stored in bwtCode, so it is skipped (as in BWTOccValue).
inline void Count_Range(const ActiveBWT* fmi, unsigned long Start, unsigned long End, unsigned Count[4]) {
    fm_occ::Count_Codes(fmi->bwtCode, Start - (Start > fmi->inverseSa0), End + 1 - (End + 1 > fmi->inverseSa0), Count);
}

#ifdef BATMIS2_VERIFY
// Checks Other_Start of a range of up to 32 rows in fmi: the other index's rows from
// Other give the same occurrences, a string length apart (fwfmi gives starts, revfmi
// n - ends). Counts the checks and failures (printed at exit).
unsigned long Other_Checked = 0, Other_Failed = 0;
void Verify_Other(const ActiveBWT* fmi, unsigned long Start, unsigned long End, unsigned long Other) {
    if (!fwfmi || !Start || End < Start || End - Start >= 32) return;
    const ActiveBWT* O = fmi == revfmi ? fwfmi : revfmi;
    std::vector<long> A, B;
    for (unsigned long r = Start; r <= End; r++) {
        const long v = BWTSaValue(fmi, static_cast<unsigned>(r));
        A.push_back(fmi == fwfmi ? v : static_cast<long>(Text_Length) - v);
    }
    for (unsigned long r = Other; r <= Other + (End - Start); r++) {
        const long v = BWTSaValue(O, static_cast<unsigned>(r));
        B.push_back(O == fwfmi ? v : static_cast<long>(Text_Length) - v);
    }
    std::sort(A.begin(), A.end());
    std::sort(B.begin(), B.end());
    const std::vector<long>& Starts = fmi == fwfmi ? A : B;
    const std::vector<long>& Ends = fmi == fwfmi ? B : A;
    Other_Checked++;
    for (std::size_t k = 0; k < A.size(); k++)
        if (Ends[k] - Starts[k] != Ends[0] - Starts[0] || Ends[0] <= Starts[0]) {
            if (Other_Failed++ < 5) std::fprintf(stderr, "Verify_Other: rows %lu..%lu other %lu differ\n", Start, End, Other);
            return;
        }
}
struct Verify_Report {
    ~Verify_Report() { std::fprintf(stderr, "Verify_Other: checked=%lu failed=%lu\n", Other_Checked, Other_Failed); }
} Verify_Report_At_Exit;
#endif

// Get_SARange with Other_Start: it moves past the range's rows whose BWT character is $
// or smaller than newChar, which come first in the other index. Ranges below
// BRANCHTHRESHOLD have the counts already; wider ones take all four bases' Occ at both
// ends (batmis1 takes newChar's alone), the bidirectional step's extra cost.
void Get_SARange(long newChar, unsigned long& start, unsigned long& end, unsigned long& other, ActiveBWT* fmi) {
    const unsigned long Dollar = fmi->inverseSa0 >= start && fmi->inverseSa0 <= end;
    unsigned count[4];
    if (end - start < BRANCHTHRESHOLD) {
        Count_Range(fmi, start, end, count);
        if (!count[newChar]) {
            start = 0;
            return;
        }
        start = fmi->cumulativeFreq[newChar] + fm_occ::Occ_One(fmi, start, newChar) + 1;
        end = start + count[newChar] - 1;
    } else {
        unsigned At_Start[4], At_End[4];
        fm_occ::Occ_All(fmi, start, At_Start);
        fm_occ::Occ_All(fmi, end + 1, At_End);
        for (int b = 0; b < 4; b++) count[b] = At_End[b] - At_Start[b];
        start = fmi->cumulativeFreq[newChar] + At_Start[newChar] + 1;
        end = fmi->cumulativeFreq[newChar] + At_End[newChar];
        if (end < start) {
            start = 0;
            return;
        }
    }
    other += Dollar;
    for (int b = 0; b < newChar; b++) other += count[b];
#ifdef BATMIS2_VERIFY
    Verify_Other(fmi, start, end, other);
#endif
}

inline void Get_SARange(long newChar, SARange& range, ActiveBWT* fmi) {
    Get_SARange(newChar, range.Start, range.End, range.Other_Start, fmi);
}

// Returns Base unchanged, as a value the compiler cannot relate to anything
// else. Take it from the read's base before comparing with the BWT character:
// the LF step on a match then uses the read's register, which is ready before
// the BWT load completes, so the occurrence lookup can start in parallel
// instead of waiting for that load (~2x faster singleton walks). Without it the
// compiler may pass the (equal) BWT character instead.
inline unsigned Read_Base(unsigned Base) { asm("" : "+r"(Base)); return Base; }

Range InitialBaseRange(ActiveBWT* fmi, int base) {
    Range range{};
    range.Start = fmi->cumulativeFreq[base] + 1;
    range.End = fmi->cumulativeFreq[base + 1];
    if (range.Start > range.End) range.Start = 0;
    range.Other = range.Start;  // a 1-base string: the same rows in both indexes
    return range;
}

void Build_Preindex_Forward(Range range, int level, int bit) {
    if (LOOKUPSIZE == level) {
        assert(range.Start <= range.End);
        range.Label = range.Label | (bit << (2 * (level - 1)));
        if (range.Start) {
            unsigned long start = range.Start, end = range.End, other = range.Other;
            Get_SARange(bit, start, end, other, revfmi);
            range.Start = static_cast<unsigned>(start);
            range.End = static_cast<unsigned>(end);
            range.Other = static_cast<unsigned>(other);
        }
        Forward_Lookup[range.Label] = {range.Start, range.End, range.Other};
        assert(range.Start <= range.End);
    } else {
        assert(range.Start <= range.End);
        range.Label = range.Label | (bit << (2 * (level - 1)));
        if (range.Start) {
            unsigned long start = range.Start, end = range.End, other = range.Other;
            Get_SARange(bit, start, end, other, revfmi);
            range.Start = static_cast<unsigned>(start);
            range.End = static_cast<unsigned>(end);
            range.Other = static_cast<unsigned>(other);
        }
        level++;
        for (int i = 0; i < 4; i++) {
            Build_Preindex_Forward(range, level, i);
        }
    }
}

// Same as Build_Preindex_Forward, on fwfmi: the lookup key is the last
// LOOKUPSIZE bases of the read, last base first.
void Build_Preindex_Backward(Range range, int level, int bit) {
    assert(range.Start <= range.End);
    range.Label = range.Label | (bit << (2 * (level - 1)));
    if (range.Start) {
        unsigned long start = range.Start, end = range.End, other = range.Other;
        Get_SARange(bit, start, end, other, fwfmi);
        range.Start = static_cast<unsigned>(start);
        range.End = static_cast<unsigned>(end);
        range.Other = static_cast<unsigned>(other);
    }
    if (LOOKUPSIZE == level) {
        Backward_Lookup[range.Label] = {range.Start, range.End, range.Other};
        assert(range.Start <= range.End);
    } else {
        level++;
        for (int i = 0; i < 4; i++) {
            Build_Preindex_Backward(range, level, i);
        }
    }
}

void Build_Tables(ActiveBWT* fmi) {
    // The -n 1 halves search on from Level LOOKUPSIZE+1, so the key must be shorter
    // than the left half. Reads too short for that (under 8 bp) keep the minimum 3.
    LOOKUPSIZE = std::max(3, std::min(LOOKUP_DEPTH, STRINGLENGTH / 2 - 1));
    Forward_Lookup.assign(1ul << (2 * LOOKUPSIZE), Lookup_Entry{});
    if (fwfmi && Need_Backward) Backward_Lookup.assign(1ul << (2 * LOOKUPSIZE), Lookup_Entry{});

    Range lRange{};
    for (int i = 0; i < 4; i++) {
        lRange = InitialBaseRange(fmi, i);
        lRange.Label = i;
        for (int j = 0; j < 4; j++) {
            Build_Preindex_Forward(lRange, 2, j);
        }
    }

    if (fwfmi && Need_Backward) {
        for (int i = 0; i < 4; i++) {
            lRange = InitialBaseRange(fwfmi, i);
            lRange.Label = i;
            for (int j = 0; j < 4; j++) {
                Build_Preindex_Backward(lRange, 2, j);
            }
        }
    }
}

// Search_Right along a single SA path (tag.End == tag.Start or tag.Skip).
// Kept out of line: inlining it into the read loop costs ~10%.
__attribute__((noinline)) bool Search_Right_Singleton(std::string_view currentTag, int offset, SARange& tag, ActiveBWT* fmi) {
    const int stringLength = static_cast<int>(currentTag.size());
    unsigned long index;
    unsigned int now;

    if (Sampled(tag.Start) && !tag.Skip) {
        if (Use_Ref) {
            if (!Search_Located(fmi, tag, true, offset, stringLength, tag.Level - 1)) return false;
            tag.Level = stringLength;
            return true;
        }
        Mark_Sampled(fmi, tag, true, offset, stringLength, tag.Level - 1);
    }

    for (;;) {
        // Row inverseSa0 holds $ (not stored in bwtCode): the path ends there.
        if (tag.Start == fmi->inverseSa0) {
            return false;
        }
        index = tag.Start - (tag.Start > fmi->inverseSa0);
        now = fmi->bwtCode[index / 16] << ((index % 16) * 2) >> (BITS_IN_WORD - 2);
        const unsigned int expected = static_cast<unsigned char>(currentTag[tag.Level - 1]);
        const unsigned base = Read_Base(expected);
        if (expected == now) {
            tag.Start = fmi->cumulativeFreq[base] + fm_occ::Occ_One(fmi, tag.Start, base) + 1;
            if (!tag.Skip && Sampled(tag.Start)) {
                if (Use_Ref) {
                    if (!Search_Located(fmi, tag, true, offset, stringLength, tag.Level)) return false;
                    tag.Level = stringLength;
                    return true;
                }
                Mark_Sampled(fmi, tag, true, offset, stringLength, tag.Level);
            }

            if (tag.Level == stringLength) {
                //if (!tag.Skip) {
                    tag.End = tag.Start;
                //}
                return true;
            }
            tag.Level++;
            continue;
        }
        return false;
    }
}

// Extends tag to the right over currentTag[Level-1] with no mismatches.
bool Search_Right(std::string_view currentTag, int offset, SARange& tag, ActiveBWT* fmi) {
    const int stringLength = static_cast<int>(currentTag.size());

    if (!tag.Start) {
        return false;
    }

    for (;;) {
        if (tag.End == tag.Start || tag.Skip) {
            return Search_Right_Singleton(currentTag, offset, tag, fmi);
        } else {
            Get_SARange(currentTag[tag.Level - 1], tag, fmi);

            if (tag.Start != 0) {
                if (tag.Level == stringLength) {
                    return true;
                }
                tag.Level++;
                continue;
            }
            return false;
        }
    }
}

void Branch_Detect (const struct SARange Tag,BWT *fmi,int Start)
{

	Branch_Characters[0]=0;Branch_Characters[1]=0;Branch_Characters[2]=0;Branch_Characters[3]=0;
	if(Tag.End-Tag.Start<BRANCHTHRESHOLD)//only small number of branches
	{
		// Occurrences at Start, plus the range's own characters (no second lookup).
		unsigned int ALIGN_16 Occ_Start[ALPHABET_SIZE];
		unsigned Count[4];
		fm_occ::Occ_All(fmi, Tag.Start, Occ_Start);
		Count_Range(fmi, Tag.Start, Tag.End, Count);
		// Other_Start: past the range's $ row and the smaller bases' rows.
		unsigned long Other = Tag.Other_Start + (fmi->inverseSa0 >= Tag.Start && fmi->inverseSa0 <= Tag.End);
		for (int Branch=0;Branch<4;Branch++)
		{
			Branch_Characters[Branch]=Count[Branch];
			if (Count[Branch])
			{
				Branch_Ranges[Branch].Start = fmi->cumulativeFreq[Branch] + Occ_Start[Branch] + 1;
				Branch_Ranges[Branch].End = Branch_Ranges[Branch].Start + Count[Branch]-1;// Calculate SAranges
				Branch_Ranges[Branch].Other_Start = Other;
#ifdef BATMIS2_VERIFY
				Verify_Other(fmi, Branch_Ranges[Branch].Start, Branch_Ranges[Branch].End, Other);
#endif
			}
			Other += Count[Branch];
		}
	}
	else
	{
		// Occurrences of all four bases at both ends.
		unsigned int ALIGN_16 Occ_Start[ALPHABET_SIZE], Occ_End[ALPHABET_SIZE];
		fm_occ::Occ_All(fmi, Tag.Start, Occ_Start);
		fm_occ::Occ_All(fmi, Tag.End + 1, Occ_End);
		unsigned long Other = Tag.Other_Start + (fmi->inverseSa0 >= Tag.Start && fmi->inverseSa0 <= Tag.End);
		for (int Branch=0;Branch<4;Branch++)
		{
				Branch_Ranges[Branch].Start = fmi->cumulativeFreq[Branch] + Occ_Start[Branch] + 1;
				Branch_Ranges[Branch].End = fmi->cumulativeFreq[Branch] + Occ_End[Branch];
				Branch_Ranges[Branch].Other_Start = Other;
				if(!(Branch_Ranges[Branch].End<Branch_Ranges[Branch].Start)) Branch_Characters[Branch]=1;
#ifdef BATMIS2_VERIFY
				if (Branch_Characters[Branch]) Verify_Other(fmi, Branch_Ranges[Branch].Start, Branch_Ranges[Branch].End, Other);
#endif
				Other += Occ_End[Branch] - Occ_Start[Branch];
		}

	}
}
// Range of the read's first LOOKUPSIZE bases in revfmi, from the lookup table,
// with Level at the next base to match. A read no longer than the lookup key is
// matched whole from its first base instead (the table is keyed on LOOKUPSIZE
// bases); its Level is then past the end of the read, and there is nothing left
// to search.
SARange Start_Range(std::string_view read) {
    SARange range{};
    const int length = static_cast<int>(read.size());
    if (length <= LOOKUPSIZE) {
        const Range first = InitialBaseRange(revfmi, read[0]);
        range.Start = first.Start;
        range.End = first.End;
        range.Other_Start = first.Other;
        for (int i = 1; i < length && range.Start; i++) Get_SARange(read[i], range, revfmi);
        range.Level = length + 1;
        return range;
    }
    int c = 0;
    for (int i = 0; i < LOOKUPSIZE; i++) c |= read[i] << (2 * i);
    range.Start = Forward_Lookup[c].Start;
    range.End = Forward_Lookup[c].End;
    range.Other_Start = Forward_Lookup[c].Other;
    range.Level = LOOKUPSIZE + 1;
    return range;
}

// Range of Seg in revfmi (Right: from its first bases) or fwfmi (from its last bases),
// from the lookup tables, with Level at the next base to match. A segment no longer
// than the lookup key is matched whole from its first (Right) or last base, and its
// Level is then past its end.
SARange Segment_Start(std::string_view Seg, bool Right) {
    if (Right) return Start_Range(Seg);
    SARange R{};
    const int Len = static_cast<int>(Seg.size());
    if (Len <= LOOKUPSIZE) {
        const Range Last = InitialBaseRange(fwfmi, Seg[Len - 1]);
        R.Start = Last.Start;
        R.End = Last.End;
        R.Other_Start = Last.Other;
        for (int i = 1; i < Len && R.Start; i++) Get_SARange(Seg[Len - 1 - i], R, fwfmi);
        R.Level = Len + 1;
        return R;
    }
    int bc = 0;
    for (int i = 0; i < LOOKUPSIZE; i++) bc |= Seg[Len - 1 - i] << (2 * i);
    R.Start = Backward_Lookup[bc].Start;
    R.End = Backward_Lookup[bc].End;
    R.Other_Start = Backward_Lookup[bc].Other;
    R.Level = LOOKUPSIZE + 1;
    return R;
}

// Read segments, as fractions u of a part of the read (Mm_Part). In a half, u counts from
// its outer end (LH: the read's start; RH: its end): u is at LH·u in LH and at
// LH + R·(1 − u) in RH (R = L − LH), floor in both, so RH's mirror of an LH segment has the
// same fractions. Across the whole read, u counts from its start. A segment is [Lo, Hi) in u.
// Mm_Step::Seg and Seg2 index the segment table, which the program builder fills.
enum Mm_Part : unsigned char { PART_READ, PART_LH, PART_RH };
struct Mm_Fraction {
    unsigned char Num, Den;
};
struct Mm_Segment_Spec {
    Mm_Part Part;
    Mm_Fraction Lo, Hi;
};
constexpr unsigned char SEG_ALL = 0, SEG_LH = 1, SEG_RH = 2;  // the table's first entries
std::vector<Mm_Segment_Spec> Segment_Table = {
    {PART_READ, {0, 1}, {1, 1}}, {PART_LH, {0, 1}, {1, 1}}, {PART_RH, {0, 1}, {1, 1}}};

inline int Part_Position(Mm_Part Part, Mm_Fraction U, int L) {
    const int LH = L / 2, R = L - LH;
    if (Part == PART_READ) return L * U.Num / U.Den;
    if (Part == PART_LH) return LH * U.Num / U.Den;
    return LH + R * (U.Den - U.Num) / U.Den;
}

// Segment Seg of a read of L bases: [Start, End).
inline void Segment_Bounds(unsigned Seg, int L, int& Start, int& End) {
    const Mm_Segment_Spec& S = Segment_Table[Seg];
    Start = Part_Position(S.Part, S.Part == PART_RH ? S.Hi : S.Lo, L);
    End = Part_Position(S.Part, S.Part == PART_RH ? S.Lo : S.Hi, L);
}

inline std::string_view Read_Segment_Of(std::string_view All, unsigned Seg, int& Offset) {
    int End;
    Segment_Bounds(Seg, static_cast<int>(All.size()), Offset, End);
    return All.substr(Offset, End - Offset);
}

// Mismatch windows for the windowed extensions: read positions [Lo, Hi) that must hold
// exactly Need mismatches. Positions outside every window must match.
struct Mm_Windows {
    int N = 0;
    int Lo[3], Hi[3], Need[3];
};

// A window set (Mm_Step::Win indexes the window table; 0 is none): up to three segments,
// each with its count and how the exact half searches' failure depths bound it
// (One_Mismatch passes: read[0, LH_Fail) and read[RH_Fail, L) do not occur, so a hit's
// first LH mismatch is before LH_Fail and its last RH mismatch at or after RH_Fail):
//   WIN_FREE        not bounded;
//   WIN_NARROW      it holds that first (LH) or last (RH) mismatch alone: Hi <= LH_Fail,
//                   or Lo >= RH_Fail;
//   WIN_AFTER_SEED  its case's seed is the half's exact outer part before it, so the case
//                   cannot hold once LH_Fail <= Lo (or RH_Fail >= Hi).
enum Mm_Window_Kind : unsigned char { WIN_FREE, WIN_NARROW, WIN_AFTER_SEED };
struct Mm_Window_Spec {
    unsigned char N;
    unsigned char Seg[3], Need[3];
    Mm_Window_Kind Kind[3];
};
std::vector<Mm_Window_Spec> Window_Table(1);  // 0: no window

// The windows of Set for a read of L bases, bounded by the failure depths.
inline Mm_Windows Window_Set(unsigned Set, int L, int LH_Fail, int RH_Fail) {
    const Mm_Window_Spec& S = Window_Table[Set];
    const int LH = L / 2;
    Mm_Windows W;
    for (int i = 0; i < S.N; i++) {
        int Lo, Hi;
        Segment_Bounds(S.Seg[i], L, Lo, Hi);
        const bool Left = Hi <= LH;
        if (S.Kind[i] == WIN_NARROW) {
            if (Left) Hi = std::min(Hi, LH_Fail);
            else Lo = std::max(Lo, RH_Fail);
        } else if (S.Kind[i] == WIN_AFTER_SEED) {
            if (Left && LH_Fail <= Lo) Hi = Lo;
            if (!Left && RH_Fail >= Hi) Lo = Hi;
        }
        W.Lo[W.N] = Lo;
        W.Hi[W.N] = Hi;
        W.Need[W.N] = S.Need[i];
        W.N++;
    }
    return W;
}

// Whether every window can hold its count (else the case has no hits).
inline bool Windows_Possible(const Mm_Windows& W) {
    for (int i = 0; i < W.N; i++)
        if (W.Hi[i] - W.Lo[i] < W.Need[i]) return false;
    return true;
}

inline int Window_Of(const Mm_Windows& W, int x) {
    for (int i = 0; i < W.N; i++)
        if (x >= W.Lo[i] && x < W.Hi[i]) return i;
    return -1;
}

inline int Window_Count(const SARange& T, const Mm_Windows& W, int w) {
    int c = 0;
    for (int i = 0; i < T.Mismatches && i < MAX_MISMATCHES_BOUND; i++)
        c += T.Mismatch_Pos[i] >= W.Lo[w] && T.Mismatch_Pos[i] < W.Hi[w];
    return c;
}

// Whether read position x may take a mismatch: it is in a window that has room.
inline bool Window_Can_Change(const SARange& T, const Mm_Windows& W, int x) {
    const int w = Window_Of(W, x);
    return w >= 0 && Window_Count(T, W, w) < W.Need[w];
}

// After position x is matched (Right: positions ascending, else descending): whether
// x's window can still reach its count with the positions it has left.
inline bool Window_Keep(const SARange& T, const Mm_Windows& W, int x, bool Right) {
    const int w = Window_Of(W, x);
    if (w < 0) return true;
    const int Left = Right ? W.Hi[w] - 1 - x : x - W.Lo[w];
    return Window_Count(T, W, w) + Left >= W.Need[w];
}

// A located hit: every window has its count and nothing else in [A, B) changed.
inline bool Windows_Hold(const SARange& T, const Mm_Windows& W, int A, int B) {
    for (int w = 0; w < W.N; w++)
        if (Window_Count(T, W, w) != W.Need[w]) return false;
    for (int i = 0; i < T.Mismatches && i < MAX_MISMATCHES_BOUND; i++)
        if (T.Mismatch_Pos[i] >= A && T.Mismatch_Pos[i] < B && Window_Of(W, T.Mismatch_Pos[i]) < 0) return false;
    return true;
}


// The search engine (--batch B, or auto: Batch_Chooser). Each step of
// a search waits for one cache miss, and one read's steps depend on each other, so B
// reads ("lanes") are searched at once: each round prefetches what every lane's next
// step reads, then steps every lane. A lane runs its read's pass program (Mm_Program,
// built by Mm_Builder) one task at a time: an exact search of a segment (with its
// singleton walk), a depth-first extension (deferring at its Count; its singleton walk
// and the located path), a windowed extension, or an index switch. Each task is a loop
// cut at each memory access, so a read's hits do not depend on B. Exact search (-n 0)
// gives the same ranges as Search_Right.
// Branch_Detect's globals are written and read within one step.
// See benchmark/batched_reads.md.
constexpr unsigned MAX_BATCH = 64;
constexpr unsigned KNOWN_MAX = 8;  // known positions kept per read strand (Known_Table)

enum Mm_Sub : unsigned char { MM_POP, MM_WIDE, MM_SINGLE, MM_LOCATE, MM_LOCATED, MM_SWITCH };
// A lane's task: an exact search, a depth-first extension (Count mismatches, deferring
// at the threshold), a windowed extension (Mm_Windows, no deferral) or an index switch.
enum Mm_Task : unsigned char { TASK_SEARCH, TASK_EXTEND, TASK_WINDOW, TASK_SWITCH };

// A read's pass program, on the read's segments (Segment_Table).
enum Mm_Op : unsigned char {
    OP_SEARCH,          // exact search of Seg (Right: forward table + revfmi; else backward table + fwfmi);
                        // with Win, skipped when those windows cannot hold (Windows_Possible); with
                        // Stored, the range kept in that slot by OP_SEARCH_KEEP, if there is one
    OP_SEARCH_KEEP,     // OP_SEARCH of Seg that keeps, in slot Stored, the range of its prefix (Right)
                        // or suffix Seg2 (Mm_Keep_Rest)
    OP_EXTEND,          // extend the last search's range over Seg with Count mismatches into list Out
    OP_COUNT_EXACT,     // the read's exact hit count from list From's hits (each capped at MaxHits)
    OP_RESUME,          // extend each range list From deferred, in order, as OP_EXTEND
    OP_CROSS,           // extend each hit of list From (a seed) over Seg, keeping its mismatches; with
                        // Switch, a seed not located first gets the other index's range of Seg2
                        // (with its mismatch applied) by a Start-only walk (Mm_Start_Switch)
    OP_END_STAGE,       // End_Stage: tag the stage's hits with stage Count, keep its rejects in list Out
    OP_STOP_IF_MAXHITS, // stop once the hits so far reach MaxHits
    OP_END
};
struct Mm_Step {
    Mm_Op Op;
    bool Right;
    unsigned char Seg, Count, Out, From;
    bool Limited;  // extensions stop at MaxHits (less the hits already counted)
    bool Switch;
    unsigned char Win, Seg2;  // Win: windowed extension, or a search's case (Window_Table); Seg2: OP_CROSS's switch
                              // segment, or OP_SEARCH_KEEP's kept segment
    unsigned char Stored;     // OP_SEARCH / OP_SEARCH_KEEP: 1 + the slot of the kept range (0: none)
    unsigned char Strand;     // two-strand programs (Zig_Zag): 0 the read, 1 its reverse complement
    unsigned char Walk_Make = 0;  // OP_SEARCH(_KEEP) walks: its Walk_Table entry, the later searches it serves (0: none)
    unsigned char Walk_Use = 0;   // OP_SEARCH: 1 + the shared-walk slot it is served from (Share_Walks)
    unsigned char Half = 0;       // OP_SEARCH: a seed case's, inside half 1 LH or 2 RH, the case
                                  // needing a mismatch there (Same_Count; 0: none)
    unsigned char Super = 0;      // OP_SEARCH: a seed case's, inside quarter Super (Quarter_Id), the
                                  // case needing a mismatch there too (Same_Count; 0: none)
    unsigned char Records = 0;    // OP_SEARCH of a whole quarter: its size goes to that quarter's
                                  // count (Quarter_Id; 0: none)
    unsigned char Round = 0;      // the count of the round the step is in: 0 up to OP_COUNT_EXACT,
                                  // then its next OP_END_STAGE's (Mm_Builder::Set_Rounds). Every
                                  // round before it has run, so a hit of at most this many changes
                                  // is as good as any left (--edit, Edit_Verify)
};
// The half's quarters whose exact sizes Same_Count uses (Mm_Lane::Same_Count[Strand][Id + 1]).
enum Quarter_Id : unsigned char { QUARTER_NONE, LQ_OUT, LQ_IN, RQ_OUT, RQ_IN };
constexpr unsigned MM_PROGRAM_MAX = 320;  // longest program (-n 7 zig-zag: 307 steps), for the stats
constexpr unsigned MM_LISTS = RL_LISTS;  // each read's lists (Result_List)

// The mismatch programs, built by one rule (benchmark/five_mismatch.md). A hit splits as
// i | j, i mismatches in LH and j in RH:
//   - 0|j and j|0: the exact half, then its rejects resumed round after round (a chain);
//   - i|j with 1 <= i <= j: seeds of LH with exactly i mismatches, crossing RH in round
//     2i and resumed as a chain after; i|j with i > j >= 1: the mirror, seeds of RH with
//     exactly j, crossing LH in round 2j + 1;
//   - seeds of a half with exactly s mismatches are the -n s search on that half, keeping
//     its exactly-s cases (Mm_Builder::Seeds);
//   - -n 2 alone finds 1|1 by the read's thirds instead.
// The stages run, and report, by mismatch count; with -m the run stops between rounds
// once the hits reach MaxHits.
struct Mm_Program {
    std::vector<Mm_Step> Steps;
    std::vector<Hit_Stage> Stages;
};

// Shared seed walks (Mm_Builder::Share_Walks, benchmark/shared_walks.md). An exact
// search whose string an earlier walk of the program also matches, from the same origin in
// the same direction, is served from that walk instead of searched again: the walk saves,
// at each depth a later search needs, the state that search would end in (its range, its
// single row or its located tag), and a failure, or the genome compare of a located walk,
// settles the later searches' outcome too. A point the walk cannot settle (the walk was
// skipped or served itself, the lookup table covered that depth, or the geometry does not
// hold at this read length) is unknown, and its search runs as before. Walk_Table[w]: the
// points of walk w (its consumers' segments and slots); entry 0 is none.
struct Walk_Point {
    unsigned char Seg, Slot;
};
constexpr unsigned WALK_SLOTS = 16;   // slots a program may use, per strand
constexpr unsigned WALK_POINTS = 8;   // points one walk may save
std::vector<std::vector<Walk_Point>> Walk_Table(1);
enum Walk_State : unsigned char { WALK_UNKNOWN, WALK_PENDING, WALK_FOUND, WALK_FAILED };

class Mm_Builder {
  public:
    explicit Mm_Builder(int K) : K(K) {}

    Mm_Program Build() {
        if (K == 0) {
            Add({OP_SEARCH, true, SEG_ALL});
        } else {
            One_Mismatch();
            if (K == 2) Two_Mismatch_Thirds();
            for (int C = 2; K >= 3 && C <= K; C++) {
                Add({OP_STOP_IF_MAXHITS});
                for (const Chain& Ch : Chains) {  // the chains' round C
                    Add({OP_RESUME, Ch.Right, Ch.Right ? SEG_RH : SEG_LH, U(C), RL_HITS, Ch.List, true});
                    End_Stage(Ch.Right, C, C < K ? Ch.List : RL_NONE);
                }
                Add({OP_STOP_IF_MAXHITS});
                Family(C % 2 ? PART_RH : PART_LH, C / 2, C);  // the round's new seeds
            }
        }
        Add({OP_END});
        Share_Walks();
        Set_Rounds();
        // Same_Count stops a Super search on its quarter's size, which may leave longer
        // prefixes unsettled: no such search may serve others.
        for (const Mm_Step& S : P.Steps)
            if (S.Super && S.Walk_Make) {
                std::fprintf(stderr, "-n %d: a Same_Count quarter search is a shared walk\n", K);
                std::exit(1);
            }
        return P;
    }

  private:
    struct Chain {
        unsigned char List;
        bool Right;  // resumed right over RH (else left over LH)
    };
    int K;
    Mm_Program P;
    std::vector<Chain> Chains;

    static unsigned char U(int X) { return static_cast<unsigned char>(X); }
    void Add(const Mm_Step& S) { P.Steps.push_back(S); }
    // Mm_Step::Round, from the end: each step takes its next OP_END_STAGE's count, and the
    // steps up to OP_COUNT_EXACT (the exact hits') round 0.
    void Set_Rounds() {
        unsigned char Round = static_cast<unsigned char>(K);
        for (std::size_t i = P.Steps.size(); i-- > 0;) {
            if (P.Steps[i].Op == OP_END_STAGE) Round = static_cast<unsigned char>(P.Stages[P.Steps[i].Count].Mismatches);
            P.Steps[i].Round = Round;
        }
        for (std::size_t i = 0; i < P.Steps.size(); i++) {
            P.Steps[i].Round = 0;
            if (P.Steps[i].Op == OP_COUNT_EXACT) break;
        }
    }
    // Marks the OP_SEARCH steps from step First on as seeds of half Side's cases
    // (Mm_Step::Half): each seed lies inside the half, and its case needs a mismatch there.
    void Mark_Half(std::size_t First, Mm_Part Side) {
        for (std::size_t i = First; i < P.Steps.size(); i++)
            if (P.Steps[i].Op == OP_SEARCH) P.Steps[i].Half = Side == PART_LH ? 1 : 2;
    }
    void End_Stage(bool Right, int Mismatches, unsigned Keep) {
        Add({OP_END_STAGE, false, 0, U(P.Stages.size()), U(Keep)});
        P.Stages.push_back({Right ? "F" : "B", Mismatches});
    }

    // Whether walk W matches search S's string on its way: the same direction and origin, S
    // no longer (its prefix in search order, or the same segment), at every read length of
    // 16-300 (Walk_Arm checks the read's own length again).
    static bool Covers(const Mm_Step& W, const Mm_Step& S) {
        if (W.Right != S.Right) return false;
        for (int L = 16; L <= 300; L++) {
            int A, B, C, D;
            Segment_Bounds(W.Seg, L, A, B);
            Segment_Bounds(S.Seg, L, C, D);
            if (W.Right ? (A != C || D > B) : (B != D || C < A)) return false;
        }
        return true;
    }

    // Shared seed walks (Walk_Table): each OP_SEARCH of a segment other than the read or a
    // half (whose failure depths bound the windows) that an earlier walk covers is served
    // from it, preferring a walk that always runs (no window, no kept range); the rest are
    // walks. A walk saves each segment it serves once, in a slot of its own.
    void Share_Walks() {
        std::vector<std::size_t> Walkers;
        std::vector<std::vector<Walk_Point>> Points;  // per walker
        unsigned Slots = 0;
        for (std::size_t i = 0; i < P.Steps.size(); i++) {
            Mm_Step& S = P.Steps[i];
            if (S.Op != OP_SEARCH && S.Op != OP_SEARCH_KEEP) continue;
            if (S.Op == OP_SEARCH && S.Seg != SEG_ALL && S.Seg != SEG_LH && S.Seg != SEG_RH) {
                std::size_t Best = Walkers.size();
                auto Sure = [&](std::size_t w) { return !P.Steps[Walkers[w]].Win && !P.Steps[Walkers[w]].Stored; };
                for (std::size_t w = 0; w < Walkers.size(); w++)
                    if (Covers(P.Steps[Walkers[w]], S) && (Best == Walkers.size() || (Sure(w) && !Sure(Best)))) Best = w;
                if (Best < Walkers.size()) {
                    std::vector<Walk_Point>& Pts = Points[Best];
                    std::size_t k = 0;
                    while (k < Pts.size() && Pts[k].Seg != S.Seg) k++;
                    if (k == Pts.size()) {
                        if (Slots == WALK_SLOTS || Pts.size() == WALK_POINTS) {
                            std::fprintf(stderr, "-n %d needs more shared-walk slots than WALK_SLOTS / WALK_POINTS allow\n", K);
                            std::exit(1);
                        }
                        Pts.push_back({S.Seg, U(Slots++)});
                    }
                    S.Walk_Use = U(Pts[k].Slot + 1);
                    continue;
                }
            }
            Walkers.push_back(i);
            Points.emplace_back();
        }
        for (std::size_t w = 0; w < Walkers.size(); w++) {
            if (Points[w].empty()) continue;
            if (Walk_Table.size() > 255) {
                std::fprintf(stderr, "too many shared walks for Walk_Make\n");
                std::exit(1);
            }
            Walk_Table.push_back(Points[w]);
            P.Steps[Walkers[w]].Walk_Make = U(Walk_Table.size() - 1);
        }
    }

    static unsigned char Segment(Mm_Part Part, Mm_Fraction Lo, Mm_Fraction Hi) {
        for (std::size_t i = 0; i < Segment_Table.size(); i++) {
            const Mm_Segment_Spec& S = Segment_Table[i];
            if (S.Part == Part && S.Lo.Num * Lo.Den == Lo.Num * S.Lo.Den && S.Hi.Num * Hi.Den == Hi.Num * S.Hi.Den)
                return U(i);
        }
        Segment_Table.push_back({Part, Lo, Hi});
        return U(Segment_Table.size() - 1);
    }
    struct Window {
        unsigned char Seg, Need;
        Mm_Window_Kind Kind;
    };
    static unsigned char Windows(std::initializer_list<Window> Ws) {
        Mm_Window_Spec W{};
        for (const Window& X : Ws) {
            W.Seg[W.N] = X.Seg;
            W.Need[W.N] = X.Need;
            W.Kind[W.N] = X.Kind;
            W.N++;
        }
        for (std::size_t i = 1; i < Window_Table.size(); i++) {
            const Mm_Window_Spec& S = Window_Table[i];
            if (S.N == W.N && std::equal(S.Seg, S.Seg + S.N, W.Seg) && std::equal(S.Need, S.Need + S.N, W.Need) &&
                std::equal(S.Kind, S.Kind + S.N, W.Kind))
                return U(i);
        }
        Window_Table.push_back(W);
        return U(Window_Table.size() - 1);
    }

    // 0|0, 0|1 from the deferred 0|0 ranges, then 1|0. The exact half scans keep a part's
    // range for later seeds: the read's outer thirds (-n 2), or the outer quarters.
    void One_Mismatch() {
        if (K == 1) {
            Add({OP_SEARCH, true, SEG_LH});
        } else {
            const unsigned char Kept = K == 2 ? Segment(PART_READ, {0, 1}, {1, 3}) : Segment(PART_LH, {0, 1}, {1, 2});
            Add({OP_SEARCH_KEEP, true, SEG_LH, 0, 0, 0, false, false, 0, Kept, 1});
        }
        Add({OP_EXTEND, true, SEG_RH, 0, RL_EXACT});
        Add({OP_COUNT_EXACT, false, 0, 0, 0, RL_EXACT});
        Add({OP_RESUME, true, SEG_RH, 1, RL_HITS, RL_EXACT, true});
        End_Stage(true, 1, RL_FWD);
        Add({OP_STOP_IF_MAXHITS});
        if (K == 1) {
            Add({OP_SEARCH, false, SEG_RH});
        } else {
            const unsigned char Kept = K == 2 ? Segment(PART_READ, {2, 3}, {1, 1}) : Segment(PART_RH, {0, 1}, {1, 2});
            Add({OP_SEARCH_KEEP, false, SEG_RH, 0, 0, 0, false, false, 0, Kept, 2});
        }
        Add({OP_EXTEND, false, SEG_LH, 1, RL_HITS, 0, true});
        End_Stage(false, 1, RL_BWD);
        Chains = {{RL_FWD, true}, {RL_BWD, false}};
    }

    // -n 2: 0|2 and 2|0 from the chains, then 1|1 by the read's thirds T1 = [0, a),
    // T2 = [a, b), T3 = [b, L) (a < LH < b), p in LH and q in RH:
    //   (a) p in [a, LH): T1 exact, extended right over [a, L);
    //   (b) p in T1, q in [LH, b): T3 exact, extended left over [0, b);
    //   (c) p in T1, q in T3: T2 exact, extended right over T3, switched to fwfmi and
    //       extended left over T1.
    void Two_Mismatch_Thirds() {
        Add({OP_STOP_IF_MAXHITS});
        Add({OP_RESUME, true, SEG_RH, 2, RL_HITS, RL_FWD, true});
        End_Stage(true, 2, RL_NONE);
        Add({OP_RESUME, false, SEG_LH, 2, RL_HITS, RL_BWD, true});
        End_Stage(false, 2, RL_NONE);
        const unsigned char T1 = Segment(PART_READ, {0, 1}, {1, 3}), T2 = Segment(PART_READ, {1, 3}, {2, 3}),
                            T3 = Segment(PART_READ, {2, 3}, {1, 1}), A_End = Segment(PART_READ, {1, 3}, {1, 1}),
                            Start_B = Segment(PART_READ, {0, 1}, {2, 3}), A_LH = Segment(PART_READ, {1, 3}, {1, 2}),
                            LH_B = Segment(PART_READ, {1, 2}, {2, 3});
        const unsigned char Win_A = Windows({{A_LH, 1, WIN_NARROW}, {SEG_RH, 1, WIN_NARROW}}),
                            Win_B = Windows({{T1, 1, WIN_NARROW}, {LH_B, 1, WIN_NARROW}}),
                            Win_C3 = Windows({{T3, 1, WIN_NARROW}}), Win_C1 = Windows({{T1, 1, WIN_NARROW}});
        Add({OP_STOP_IF_MAXHITS});
        Add({OP_SEARCH, true, T1, 0, 0, 0, false, false, Win_A, 0, 1});
        P.Steps.back().Half = 1;  // (a) needs p in [a, LH): T1 as rare as LH has no hit
        Add({OP_EXTEND, true, A_End, 0, RL_HITS, 0, true, false, Win_A});
        End_Stage(true, 2, RL_NONE);
        Add({OP_STOP_IF_MAXHITS});
        Add({OP_SEARCH, false, T3, 0, 0, 0, false, false, Win_B, 0, 2});
        P.Steps.back().Half = 2;  // (b) needs q in [LH, b): T3 as rare as RH has no hit
        Add({OP_EXTEND, false, Start_B, 0, RL_HITS, 0, true, false, Win_B});
        End_Stage(false, 2, RL_NONE);
        Add({OP_STOP_IF_MAXHITS});
        Add({OP_SEARCH, true, T2});
        Add({OP_EXTEND, true, T3, 0, RL_SEED_1, 0, false, false, Win_C3});
        Add({OP_CROSS, false, T1, 0, RL_HITS, RL_SEED_1, true, true, Win_C1, A_End});
        End_Stage(false, 2, RL_NONE);
    }

    // Round C's seed family: seeds of half Side with exactly S mismatches, crossing the other
    // half with Count C. RL_SEED_1 holds seeds in the crossing's index (revfmi for LH, which
    // crosses right; fwfmi for RH), RL_SEED_2 those switched to it first. Its rejects start a
    // new chain if a later round needs them.
    void Family(Mm_Part Side, int S, int C) {
        const bool D = Side == PART_LH;  // the crossing direction: right from LH, left from RH
        Seeds(Side, S);
        Add({OP_CROSS, D, D ? SEG_RH : SEG_LH, U(C), RL_HITS, RL_SEED_1, true, false});
        Add({OP_CROSS, D, D ? SEG_RH : SEG_LH, U(C), RL_HITS, RL_SEED_2, true, true, 0, D ? SEG_LH : SEG_RH});
        const unsigned char List = U(RL_FWD + Chains.size());
        if (C < K) {
            if (List >= RL_CHAINS_END) {
                std::fprintf(stderr, "-n %d needs more chain lists than RL_CHAINS_END allows\n", K);
                std::exit(1);
            }
            Chains.push_back({List, D});
        }
        End_Stage(D, C, C < K ? List : RL_NONE);
    }

    // Seeds of half Side with exactly S mismatches: the -n S search on the half, keeping its
    // exactly-S cases. The half's parts are fractions from its outer end (Mm_Segment_Spec),
    // so the RH cases are the LH ones mirrored. Quarters Q_out = [0, 1/2), Q_in = [1/2, 1);
    // thirds H_out = [0, 1/3), H_mid = [1/3, 2/3), H_in = [2/3, 1); p is the outer mismatch
    // (the first in LH, the last in RH), which alone the failure bound limits.
    //   S = 1, the -n 1 search on the half: Q_out exact, extended inward over Q_in; Q_in
    //          exact, extended outward over Q_out;
    //   S = 2, the -n 2 search on the half, as BatMis when both mismatches share a quarter:
    //          A, both in Q_out: Q_in exact, extended outward over Q_out;
    //          B, both in Q_in: Q_out exact (the half scan's), extended inward over Q_in;
    //          one in each, by the thirds (longer than BatMis's eighths):
    //          C1, p in [1/3, 1/2): H_out exact, extended inward over [1/3, 1);
    //          C2, p in H_out, the other in [1/2, 2/3): H_in exact, extended outward over [0, 2/3);
    //          C3, p in H_out, the other in H_in: H_mid exact, extended inward over H_in,
    //          switched and extended outward over H_out.
    void Seeds(Mm_Part Side, int S) {
        const std::size_t First = P.Steps.size();
        Seeds_Of(Side, S);
        Mark_Half(First, Side);
    }
    void Seeds_Of(Mm_Part Side, int S) {
        const bool D = Side == PART_LH;  // inward: right in LH, left in RH
        const unsigned char Slot = D ? 1 : 2;  // the half scan's kept outer quarter
        auto Seg = [&](int LoNum, int LoDen, int HiNum, int HiDen) {
            return Segment(Side, {U(LoNum), U(LoDen)}, {U(HiNum), U(HiDen)});
        };
        const unsigned char Q_Out = Seg(0, 1, 1, 2), Q_In = Seg(1, 2, 1, 1);
        if (S == 1) {
            const unsigned char W_In = Windows({{Q_In, 1, WIN_NARROW}}), W_Out = Windows({{Q_Out, 1, WIN_NARROW}});
            Add({OP_SEARCH, D, Q_Out, 0, 0, 0, false, false, W_In, 0, Slot});
            Add({OP_EXTEND, D, Q_In, 0, RL_SEED_1, 0, false, false, W_In});
            Add({OP_SEARCH, !D, Q_In});
            P.Steps.back().Records = D ? LQ_IN : RQ_IN;  // the inner quarter's size, for Same_Count
            Add({OP_EXTEND, !D, Q_Out, 0, RL_SEED_2, 0, false, false, W_Out});
            return;
        }
        if (S == 3) {
            Three_Seeds(D, Slot, Seg, Q_Out, Q_In);
            return;
        }
        if (S != 2) {
            std::fprintf(stderr, "-n %d needs seeds with %d mismatches in a half (not built)\n", K, S);
            std::exit(1);
        }
        const unsigned char H_Out = Seg(0, 1, 1, 3), H_Mid = Seg(1, 3, 2, 3), H_In = Seg(2, 3, 1, 1);
        const unsigned char W_A = Windows({{Q_Out, 2, WIN_FREE}}), W_B = Windows({{Q_In, 2, WIN_AFTER_SEED}}),
                            W_C1 = Windows({{Seg(1, 3, 1, 2), 1, WIN_NARROW}, {Q_In, 1, WIN_FREE}}),
                            W_C2 = Windows({{H_Out, 1, WIN_NARROW}, {Seg(1, 2, 2, 3), 1, WIN_FREE}}),
                            W_H_In = Windows({{H_In, 1, WIN_FREE}}), W_H_Out = Windows({{H_Out, 1, WIN_NARROW}});
        Add({OP_SEARCH, !D, Q_In});  // A
        Add({OP_EXTEND, !D, Q_Out, 0, RL_SEED_2, 0, false, false, W_A});
        Add({OP_SEARCH, D, Q_Out, 0, 0, 0, false, false, W_B, 0, Slot});  // B
        Add({OP_EXTEND, D, Q_In, 0, RL_SEED_1, 0, false, false, W_B});
        Add({OP_SEARCH, D, H_Out, 0, 0, 0, false, false, W_C1});  // C1
        P.Steps.back().Super = D ? LQ_OUT : RQ_OUT;  // needs p in [1/3, 1/2), in Q_out
        Add({OP_EXTEND, D, Seg(1, 3, 1, 1), 0, RL_SEED_1, 0, false, false, W_C1});
        Add({OP_SEARCH, !D, H_In, 0, 0, 0, false, false, W_C2});  // C2
        P.Steps.back().Super = D ? LQ_IN : RQ_IN;  // needs one in [1/2, 2/3), in Q_in
        Add({OP_EXTEND, !D, Seg(0, 1, 2, 3), 0, RL_SEED_2, 0, false, false, W_C2});
        Add({OP_SEARCH, D, H_Mid, 0, 0, 0, false, false, W_H_Out});  // C3
        Add({OP_EXTEND, D, H_In, 0, RL_SEED_3, 0, false, false, W_H_In});
        Add({OP_CROSS, !D, H_Out, 0, RL_SEED_2, RL_SEED_3, false, true, W_H_Out, Seg(1, 3, 1, 1)});
    }

    // Seeds with exactly 3 mismatches in a half: the -n 3 search on it, by its quarters
    // (Q_out, Q_in) and eighths E1 = [0, 1/4), E2 = [1/4, 1/2), E3 = [1/2, 3/4), E4 = [3/4, 1),
    // from its outer end; p is the outer mismatch, r the inner one:
    //   (0, 3) in (Q_out, Q_in): Q_out exact (the half scan's), extended inward over Q_in;
    //   (3, 0): Q_in exact, extended outward over Q_out;
    //   (1, 2), p in E2: E1 exact, extended inward over [1/4, 1);
    //   (1, 2), p in E1: E2 exact, extended outward over E1, switched and extended inward
    //           over Q_in;
    //   (2, 1), r in E3: E4 exact, extended outward over [0, 3/4);
    //   (2, 1), r in E4: E3 exact, extended inward over E4, switched and extended outward
    //           over Q_out.
    // The smallest seed is an eighth of the half: three mismatches at its quarter points
    // leave no longer exact part (benchmark/seven_mismatch.md).
    template <class Seg_Of>
    void Three_Seeds(bool D, unsigned char Slot, Seg_Of& Seg, unsigned char Q_Out, unsigned char Q_In) {
        const unsigned char E1 = Seg(0, 1, 1, 4), E2 = Seg(1, 4, 1, 2), E3 = Seg(1, 2, 3, 4), E4 = Seg(3, 4, 1, 1);
        const unsigned char W_03 = Windows({{Q_In, 3, WIN_AFTER_SEED}}), W_30 = Windows({{Q_Out, 3, WIN_FREE}}),
                            W_12a = Windows({{E2, 1, WIN_NARROW}, {Q_In, 2, WIN_FREE}}),
                            W_E1 = Windows({{E1, 1, WIN_NARROW}}), W_Q_In2 = Windows({{Q_In, 2, WIN_FREE}}),
                            W_21a = Windows({{Q_Out, 2, WIN_FREE}, {E3, 1, WIN_FREE}}),
                            W_E4 = Windows({{E4, 1, WIN_FREE}}), W_Q_Out2 = Windows({{Q_Out, 2, WIN_FREE}});
        Add({OP_SEARCH, D, Q_Out, 0, 0, 0, false, false, W_03, 0, Slot});  // (0, 3)
        Add({OP_EXTEND, D, Q_In, 0, RL_SEED_1, 0, false, false, W_03});
        Add({OP_SEARCH, !D, Q_In});  // (3, 0)
        Add({OP_EXTEND, !D, Q_Out, 0, RL_SEED_2, 0, false, false, W_30});
        Add({OP_SEARCH, D, E1, 0, 0, 0, false, false, W_12a});  // (1, 2), p in E2
        P.Steps.back().Super = D ? LQ_OUT : RQ_OUT;  // p in E2, in Q_out
        Add({OP_EXTEND, D, Seg(1, 4, 1, 1), 0, RL_SEED_1, 0, false, false, W_12a});
        Add({OP_SEARCH, !D, E2, 0, 0, 0, false, false, W_E1});  // (1, 2), p in E1
        P.Steps.back().Super = D ? LQ_OUT : RQ_OUT;  // p in E1, in Q_out
        Add({OP_EXTEND, !D, E1, 0, RL_SEED_3, 0, false, false, W_E1});
        Add({OP_CROSS, D, Q_In, 0, RL_SEED_1, RL_SEED_3, false, true, W_Q_In2, Q_Out});
        Add({OP_SEARCH, !D, E4, 0, 0, 0, false, false, W_21a});  // (2, 1), r in E3
        P.Steps.back().Super = D ? LQ_IN : RQ_IN;  // r in E3, in Q_in
        Add({OP_EXTEND, !D, Seg(0, 1, 3, 4), 0, RL_SEED_2, 0, false, false, W_21a});
        Add({OP_SEARCH, D, E3});  // (2, 1), r in E4
        P.Steps.back().Super = D ? LQ_IN : RQ_IN;  // r in E4, in Q_in
        Add({OP_EXTEND, D, E4, 0, RL_SEED_4, 0, false, false, W_E4});
        Add({OP_CROSS, !D, Q_Out, 0, RL_SEED_2, RL_SEED_4, false, true, W_Q_Out2, Q_In});
    }
};

// The program and stage table of -n K (0 to MAX_MISMATCH_SEARCH), built on first use (thread-safe).
const Mm_Program& Program_For(int K) {
    static const std::vector<Mm_Program> Programs = [] {  // built once, before any thread reads them
        std::vector<Mm_Program> P;
        for (int k = 0; k <= MAX_MISMATCH_SEARCH; k++) P.push_back(Mm_Builder(k).Build());
        return P;
    }();
    return Programs[K];
}
inline const Mm_Step* Program_Of(int K) { return Program_For(K).Steps.data(); }
inline const Hit_Stage* Stages_Of(int K) { return Program_For(K).Stages.data(); }

#ifdef BATMAN_BATCH_STATS
// Lane occupancy and step counts (build with -DBATMAN_BATCH_STATS; printed with --timing).
// Per thread; Run_Batched adds the workers' to the main thread's (Add).
struct Batch_Stats_Counts {
    unsigned long Rounds = 0, Lane_Rounds = 0, Drain_Rounds = 0, Lanes = 0;
    unsigned long Steps[MM_PROGRAM_MAX][4][6] = {};  // [program step][task][sub]
    unsigned long Skipped[MM_PROGRAM_MAX] = {};      // searches skipped by their windows
    unsigned long Known_Tries = 0, Known_Found = 0, Known_Checks = 0, Known_Adds = 0;  // Known_Find, Known_Add
    unsigned long Same_Served = 0, Same_Stopped = 0, Same_Depth = 0;  // Same_Count
    unsigned long Quarter_Served = 0, Quarter_Stopped = 0;           // ... of those, by a quarter alone
    unsigned long Exact_RH = 0;                                      // 1|0 extensions dropped (Mm_Exact_Only)
    unsigned long Exact_Seed = 0;                                    // seeds in neither half dropped by |R|
    void Add(const Batch_Stats_Counts& O) {
        Exact_RH += O.Exact_RH;
        Exact_Seed += O.Exact_Seed;
        Same_Served += O.Same_Served;
        Quarter_Served += O.Quarter_Served;
        Quarter_Stopped += O.Quarter_Stopped;
        Same_Stopped += O.Same_Stopped;
        Same_Depth += O.Same_Depth;
        Known_Tries += O.Known_Tries;
        Known_Found += O.Known_Found;
        Known_Checks += O.Known_Checks;
        Known_Adds += O.Known_Adds;
        Rounds += O.Rounds;
        Lane_Rounds += O.Lane_Rounds;
        Drain_Rounds += O.Drain_Rounds;
        Lanes = std::max(Lanes, O.Lanes);
        for (unsigned p = 0; p < MM_PROGRAM_MAX; p++) {
            for (unsigned t = 0; t < 4; t++)
                for (unsigned u = 0; u < 6; u++) Steps[p][t][u] += O.Steps[p][t][u];
            Skipped[p] += O.Skipped[p];
        }
    }
};
thread_local Batch_Stats_Counts Batch_Stats;
#endif

// A read strand's state in a lane (two-strand programs): the lane's fields of the same
// names hold the active strand's, Mm_Set_Strand swaps them with these.
struct Mm_Strand {
    std::string_view All;
    unsigned Index;
    ForwardResults* Res;
    unsigned long ReadHits;
    int LH_Fail, RH_Fail;
    SARange Stored[2];
    bool Stored_Valid[2];
    std::size_t Tagged;
    uint64_t Packed[MAXTAG / 32 + 1];
};

// Known positions of a read, by strand (indexed by the lane's Strand, not swapped): read
// starts that a Locate accepted. Kept apart from Mm_Lane, whose layout the walk's speed
// depends on.
struct Known_Table {
    unsigned char N[2];
    unsigned long Pos[2][KNOWN_MAX];
};

struct Mm_Lane {
    std::string_view All;
    unsigned Index;
    ForwardResults* Res;  // the read's result lists (-n 1), or null
    unsigned long ReadHits;
    const Mm_Step* Program;
    unsigned PC;
    bool InTask, Done_Read;
    std::size_t Resume;   // OP_RESUME / OP_CROSS: next deferred range or seed
    bool Switching;       // the task is an index switch (Tag points into Patched)
    bool Locate_Other;    // MM_LOCATE: from the other index's row (Both_Rows)
    int LH_Fail, RH_Fail; // the exact LH / RH searches' failure bounds (Window_Set)
    unsigned long Same_Target;         // the running search's Same_Count size (0: none)
    SARange Stored[2];    // OP_SEARCH_KEEP's kept ranges, if Stored_Valid
    bool Stored_Valid[2];
    bool Keeping;         // OP_SEARCH_KEEP is searching its kept segment (else the rest)
    // Shared walks: the running walk's points still pending, by depth from Ck_I (Ck_Next:
    // the next one's depth, 0 none), and each strand's saved states (Walk_St: Walk_State).
    unsigned char Ck_N, Ck_I, Ck_Slot[WALK_POINTS];
    int Ck_Depth[WALK_POINTS], Ck_Next;
    SARange Walk_Saved[2][WALK_SLOTS];
    unsigned char Walk_St[2][WALK_SLOTS];
    std::size_t Tagged;   // hits of Res[RL_HITS] tagged with their stage (End_Stage)
    // The current task.
    Mm_Task Task;
    bool Right, Found;
    ActiveBWT* Fmi;
    std::string_view Tag;
    int Offset, Count, Done;  // Done: bases matched when the sampled row was reached
    ForwardResults* Out;
    unsigned TaskMaxHits;
    std::vector<SARange> Stack;
    SARange Cur;
    Mm_Sub Sub;
    Mm_Windows W;            // TASK_WINDOW
    unsigned long Width;     // TASK_SWITCH: the range's width, the same in both indexes
    unsigned long Seed_Start;  // TASK_SWITCH: the seed's Start, the result's Other_Start
    unsigned long Seed_Other;  // TASK_SWITCH: the seed's Other_Start, where the walk must end
    uint64_t Packed[MAXTAG / 32 + 1];
    char Patched[MAXTAG];    // TASK_SWITCH: the read with the seed's mismatch applied
    int Patched_At;          // TASK_SWITCH: where in Patched the searched string starts
    // Two-strand programs: the active strand (the fields above) and the other one.
    bool Two_Strands;
    unsigned char Strand;
    Mm_Strand Other;
    std::unique_ptr<Known_Table> Known;  // the read's known positions (Known_Find)
    unsigned char Known_Here;            // Known->N[Strand]: the test before each lookup
    // Same_Count's sizes by strand (indexed by Strand, not swapped): the exact LH and RH
    // searches' (0: no match), then the exact quarters' by Quarter_Id + 1 (0: unknown).
    unsigned long Same_Count[2][6];
    unsigned long Exact_Count[2];        // the read's exact occurrences by strand, from OP_COUNT_EXACT (0: none)
    unsigned long Same_Hit;              // the size at which Same_Count dropped the last search (0: none)
    bool Same_By_Quarter;                // the target is a quarter's, smaller than the half's (statistics)
    bool Same_By_Exact;                  // the target is the exact read's: a seed in neither half (statistics)
    bool Known_Pending;                  // MM_LOCATE located Cur: Known_Add it at MM_LOCATED
    // The read's result lists while it is searched, strand by strand (RL_LISTS each; Res,
    // Other.Res and a task's Out point here). The lane's own: reused read after read, they stay
    // in cache and bounded by the lanes. At the end only RL_EXACT's and RL_HITS's hits, which
    // output reads, go to the read's slot. In the lane (in cache with it): when Batch_Search
    // moves a lane (std::swap), the pointers into them are rebased (a heap copy was 1-3% slower).
    ForwardResults Local[2 * RL_LISTS];
    // --edit's state, last: Hamming steps never touch it, and it is over 2 KB (Later), so it
    // stays off the cache lines of the fields above.
    std::vector<std::pair<long, int>> Edit_Seen[2];  // --edit: windows with a hit (centre, slack) by strand
    // --edit with -m (Edit_Settle): hits not yet counted toward MaxHits, by strand and changes,
    // and the round up to which hits count (Mm_Step::Round).
    unsigned Later[2][256];      // by key: changes, or with --score the cost
    int Released = 0;            // keys up to this count
    unsigned char Released_Round = 0;
    bool Edit_Decoded = false;                       // --edit: Cur's Pos is from Edit_Node's decode
    // --edit: the read's rest checks that failed, keyed by what Shift_Hamming depends on
    // (anchor diagonal, rest start, direction, strand), with the largest budget that failed.
    // Open addressing; Gen marks the read, so a new read clears it by Fail_Gen++.
    struct Edit_Fail {
        unsigned long Key;
        unsigned Sig;  // the case limits' signature (0: none)
        unsigned Gen;
        int B;
    };
    std::vector<Edit_Fail> Edit_Fails;
    unsigned Fail_Gen = 0, Fail_N = 0;
    // --edit: the extension states (range, read level, gap, last kind, forbidden base) the
    // current program step has expanded, with the fewest changes seen (Edit_Seen_State).
    struct Edit_State {
        unsigned long Start, End;
        int Level;
        unsigned Gen;
        signed char Gap;
        unsigned char Op, Fb, Changes;
    };
    std::vector<Edit_State> Edit_Memo;
    unsigned Edit_Gen = 0;
    int Edit_PC = -1;
};

// Makes strand S the lane's active one (between steps only): swaps the per-strand fields.
inline void Mm_Set_Strand(Mm_Lane& L, unsigned S) {
    if (S == L.Strand || !L.Two_Strands) return;
    Mm_Strand& O = L.Other;
    const std::size_t Words = (L.All.size() + 31) / 32;  // both strands have the read's length
    std::swap(L.All, O.All);
    std::swap(L.Index, O.Index);
    std::swap(L.Res, O.Res);
    std::swap(L.ReadHits, O.ReadHits);
    std::swap(L.LH_Fail, O.LH_Fail);
    std::swap(L.RH_Fail, O.RH_Fail);
    std::swap(L.Stored, O.Stored);
    std::swap(L.Stored_Valid, O.Stored_Valid);
    std::swap(L.Tagged, O.Tagged);
    if (Use_Ref) std::swap_ranges(L.Packed, L.Packed + Words, O.Packed);
    L.Strand = static_cast<unsigned char>(S);
    L.Known_Here = L.Known->N[S];
}

// The read base at Level and its read position, for the task's direction.
inline unsigned Mm_Base(const Mm_Lane& L, int Level) {
    return static_cast<unsigned char>(L.Right ? L.Tag[Level - 1] : L.Tag[L.Tag.size() - Level]);
}
inline int Mm_Read_Pos(const Mm_Lane& L, int Level) {
    return L.Right ? L.Offset + Level - 1 : L.Offset + static_cast<int>(L.Tag.size()) - Level;
}

// Known positions. A single-row path's string occurs once in the genome; if the read, with
// the path's own mismatches and no others, matches the genome over that string's interval
// (from Anchor) at a position already located for this read strand, that one occurrence is
// there. The path is then located at that position without walking to a sampled row: the
// compare that follows (MM_LOCATED) gives the same failure depth, mismatches and hit as the
// walk. See benchmark/known_positions.md.

// A Locate accepted Pos: keep it, unless known, the table is full, or the read has more
// mismatches there than -n allows. Such a position can give no hit, and most of them are
// where a seed of a read that maps elsewhere (or nowhere) happens to occur: looking them up
// would only read the genome there again.
[[gnu::noinline]] void Known_Add_Slow(Mm_Lane& L, unsigned long Pos, int Done) {
    Known_Table& K = *L.Known;
    unsigned char& N = K.N[L.Strand];
    for (unsigned e = 0; e < N; e++)
        if (K.Pos[L.Strand][e] == Pos) return;
    if (N == KNOWN_MAX) return;
#ifdef BATMAN_BATCH_STATS
    Batch_Stats.Known_Checks++;
#endif
    // From the word the task's compare reads first (the read position after the Done bases
    // matched), which most of the positions that fail need alone, and which that compare
    // then finds in cache.
    const int Len = static_cast<int>(L.All.size()), Words = (Len + 31) / 32;
    const int First = L.Right ? L.Offset + Done : L.Offset + static_cast<int>(L.Tag.size()) - Done - 1;
    int D = 0;
    for (int i = 0, W = std::min(std::max(First, 0) / 32, Words - 1); i < Words && D <= Known_Limit; i++, W = W + 1 == Words ? 0 : W + 1)
        D += __builtin_popcountll(Mismatch_Bits(Genome_Word(Pos + W * 32), W, 0, std::min(Len - W * 32, 32), L.Packed));
    if (D > Known_Limit) return;
    K.Pos[L.Strand][N++] = Pos;
    L.Known_Here = N;
#ifdef BATMAN_BATCH_STATS
    Batch_Stats.Known_Adds++;
#endif
}

// T, a single-row path not yet located, its task's first Level - 1 bases matched: if it lies
// at a known position (see above), locates it there (Pos, Skip, End = Start) and returns true.
// The genome is read here, not kept with the position: at the read's true position its words
// are in cache.
[[gnu::noinline]] bool Known_Find_Slow(Mm_Lane& L, SARange& T) {
    const Known_Table& K = *L.Known;
    const unsigned N = K.N[L.Strand];
#ifdef BATMAN_BATCH_STATS
    Batch_Stats.Known_Tries++;
#endif
    const int Done = T.Level - 1;
    const int A = L.Right ? T.Anchor : L.Offset + static_cast<int>(L.Tag.size()) - Done;
    const int B = L.Right ? L.Offset + Done : T.Anchor;
    if (A >= B || A < 0 || B > static_cast<int>(L.All.size())) return false;
    for (unsigned e = 0; e < N; e++) {
        const unsigned long Pos = K.Pos[L.Strand][e];
        unsigned D = 0;
        for (int W = A / 32; W * 32 < B && D <= static_cast<unsigned>(T.Mismatches); W++)
            D += __builtin_popcountll(Mismatch_Bits(Genome_Word(Pos + W * 32), W, std::max(A - W * 32, 0), std::min(B - W * 32, 32), L.Packed));
        if (D != static_cast<unsigned>(T.Mismatches)) continue;
        bool Same = true;
        for (int i = 0; i < T.Mismatches && Same; i++) {
            const int x = T.Mismatch_Pos[i];
            const unsigned g = (Genome_Word(Pos + x) >> 62) & 3;  // the genome's base at x
            Same = x >= A && x < B && g != ((L.Packed[x / 32] >> (62 - 2 * (x % 32))) & 3) &&
                   g == ((T.Mismatch_Char >> (2 * i)) & 3);
        }
        if (!Same) continue;
        T.Pos = Pos;
        T.Skip = 1;
        T.End = T.Start;
#ifdef BATMAN_BATCH_STATS
        Batch_Stats.Known_Found++;
#endif
        return true;
    }
    return false;
}

// Out of line, so that the walk's loops keep their code as before; most calls end at the test.
inline void Known_Add(Mm_Lane& L, unsigned long Pos, int Done) {
    if (Use_Known) Known_Add_Slow(L, Pos, Done);
}
// At MM_LOCATED, whose genome words Mm_Prefetch has fetched: keeps a position MM_LOCATE
// has just located (not one Known_Find gave, nor a tag located before).
inline void Known_Located(Mm_Lane& L, const SARange& T, int Done) {
    if (!L.Known_Pending) return;
    L.Known_Pending = false;
    Known_Add(L, T.Pos, Done);
}
inline bool Known_Find(Mm_Lane& L, SARange& T) {
    return L.Known_Here && Known_Find_Slow(L, T);
}

// Shared walks (Mm_Builder::Share_Walks). Point I of the running walk: state St, and T
// the state its search would end in.
inline void Walk_Set(Mm_Lane& L, unsigned I, const SARange* T, unsigned char St) {
    L.Walk_St[L.Strand][L.Ck_Slot[I]] = St;
    if (T) L.Walk_Saved[L.Strand][L.Ck_Slot[I]] = *T;
}
inline void Walk_Next(Mm_Lane& L) { L.Ck_Next = L.Ck_I < L.Ck_N ? L.Ck_Depth[L.Ck_I] : 0; }

// A search step starts: no walk running; P's own points (if it is a walk) unknown.
inline void Walk_Reset(Mm_Lane& L, const Mm_Step& P) {
    L.Ck_N = L.Ck_I = 0;
    L.Ck_Next = 0;
    if (P.Walk_Make)
        for (const Walk_Point& W : Walk_Table[P.Walk_Make]) L.Walk_St[L.Strand][W.Slot] = WALK_UNKNOWN;
}

// Walk P starts, its steps matching from base First (the lookup table covered the ones
// before): its points that lie on it at this read length, and that a step will reach, pending.
inline void Walk_Arm(Mm_Lane& L, const Mm_Step& P, int First) {
    if (!P.Walk_Make) return;
    const int Len = static_cast<int>(L.All.size());
    int A, B;
    Segment_Bounds(P.Seg, Len, A, B);
    for (const Walk_Point& W : Walk_Table[P.Walk_Make]) {
        int a, b;
        Segment_Bounds(W.Seg, Len, a, b);
        const int D = b - a;
        if (D < First || (P.Right ? (a != A || b > B) : (b != B || a < A))) continue;  // unknown: searched itself
        unsigned i = L.Ck_N++;
        for (; i && L.Ck_Depth[i - 1] > D; i--) {
            L.Ck_Depth[i] = L.Ck_Depth[i - 1];
            L.Ck_Slot[i] = L.Ck_Slot[i - 1];
        }
        L.Ck_Depth[i] = D;
        L.Ck_Slot[i] = W.Slot;
        L.Walk_St[L.Strand][W.Slot] = WALK_PENDING;
    }
    Walk_Next(L);
}

// The walk has matched T.Level bases, T being as a search of that length would end.
inline void Walk_Capture(Mm_Lane& L, const SARange& T) {
    while (L.Ck_I < L.Ck_N && L.Ck_Depth[L.Ck_I] == T.Level) Walk_Set(L, L.Ck_I++, &T, WALK_FOUND);
    Walk_Next(L);
}

// A located walk's genome compare over its Len bases: the first Fail - 1 match (Fail is
// Len + 1 if all do). Points within them are found at located tag T; the rest fail, or,
// if all matched, stay pending (beyond Len: an OP_SEARCH_KEEP's kept part).
inline void Walk_Settle(Mm_Lane& L, const SARange& T, int Len, int Fail) {
    for (; L.Ck_I < L.Ck_N; L.Ck_I++) {
        const int D = L.Ck_Depth[L.Ck_I];
        if (D < Fail && D <= Len) Walk_Set(L, L.Ck_I, &T, WALK_FOUND);
        else if (Fail <= Len) Walk_Set(L, L.Ck_I, nullptr, WALK_FAILED);
        else break;
    }
    Walk_Next(L);
}

// The walk failed: every pending point lies past the failure.
inline void Walk_Fail(Mm_Lane& L) {
    for (; L.Ck_I < L.Ck_N; L.Ck_I++) Walk_Set(L, L.Ck_I, nullptr, WALK_FAILED);
    Walk_Next(L);
}

// The walk's step has finished: anything still pending is unknown.
inline void Walk_Done(Mm_Lane& L) {
    for (; L.Ck_I < L.Ck_N; L.Ck_I++) Walk_Set(L, L.Ck_I, nullptr, WALK_UNKNOWN);
    L.Ck_N = L.Ck_I = 0;
    L.Ck_Next = 0;
}

// Same_Count. Every occurrence of a half H contains each of its substrings X at the same
// offset, so |X| >= |H| (range sizes), and if they are equal every occurrence of X lies in
// one of H: wherever X matches exactly, so does H. A seed case of H (Mm_Step::Half) needs a
// mismatch in H, so once its exact seed is as rare as H, the case has no hit: the seed's
// search stops there as not found. A search's range only shrinks, and each longer prefix
// of the seed lies in H too, so the test can end the search at the first depth it holds.
// (The same test on the exact branches of the cases' extensions is valid too, but saved
// under 1%: benchmark/same_count.md.)
inline unsigned long Range_Count(const SARange& T) {
    return T.Skip ? 1UL : (T.End >= T.Start ? T.End - T.Start + 1UL : 0UL);  // as OP_COUNT_EXACT
}

// The size Same_Count compares step P's seed with (a seed case's step), or 0: none. A seed
// inside a quarter Q of half H (P.Super) is compared with Q, when Q's size is known: X ⊂ Q
// keeps |X| >= |Q| >= |H|, so the search can meet |Q| but never pass it to |H|. Otherwise
// with H. A seed in neither half (T2 at -n 2) is compared with the exact read R: X ⊂ R
// as rare as R lies only in exact R, and every case needs a mismatch.
inline unsigned long Same_Target_Of(const Mm_Lane& L, const Mm_Step& P) {
    if (!Use_Same) return 0;
    if (!P.Half) return P.Seg == SEG_LH || P.Seg == SEG_RH ? 0 : L.Exact_Count[L.Strand];
    const unsigned long* C = L.Same_Count[L.Strand];
    // --edit: aligning a super-seed region exactly on the seed's diagonal costs no more, but
    // joining it to the rest at its left end may take deletions just before its first base,
    // which are charged to it (benchmark/edit_distance.md). Its right end joins by changes
    // charged outside it. So only regions starting at the read's start (no leading deletion)
    // stay super-seeds: LH and its outer quarter.
    if (Use_Edit) {
        if (P.Half != 1 || !Use_Edit_Same) return 0;
        return P.Super == LQ_OUT && C[LQ_OUT + 1] ? C[LQ_OUT + 1] : C[0];
    }
    return P.Super && C[P.Super + 1] ? C[P.Super + 1] : C[P.Half - 1];
}

// A search of a whole quarter (P.Records) has finished: its exact size for Same_Count. If
// Same_Count stopped it on the half's size, the quarter, between that prefix and the half,
// has that size too; otherwise 0 when it did not match.
inline void Mm_Quarter_Done(Mm_Lane& L, const Mm_Step& P) {
    if (P.Records) L.Same_Count[L.Strand][P.Records + 1] = L.Found ? Range_Count(L.Cur) : L.Same_Hit;
}

// RH exact and as rare as the exact read R (Exact_Count): every exact RH lies inside an
// exact R, so the 1|0 extension of RH over LH and its chain (k|0) find only the 0|0 hits.
[[gnu::noinline]] bool Mm_Exact_Only(Mm_Lane& L, const Mm_Step& P) {
    if (!Use_Same || P.Right || P.Seg != SEG_LH || Range_Count(L.Cur) != L.Exact_Count[L.Strand])
        return false;
#ifdef BATMAN_BATCH_STATS
    Batch_Stats.Exact_RH++;
#endif
    return true;
}

// An exact search of half P.Seg has finished (L.Found, L.Cur): its size for Same_Count.
inline void Mm_Half_Done(Mm_Lane& L, const Mm_Step& P) {
    if (P.Seg == SEG_LH || P.Seg == SEG_RH) L.Same_Count[L.Strand][P.Seg == SEG_RH] = L.Found ? Range_Count(L.Cur) : 0;
}

// The top of an exact search's loop: a wide range steps both ends, a single row walks.
inline void Mm_Search_Enter(Mm_Lane& L) {
    SARange& T = L.Cur;
    if (T.End != T.Start && !T.Skip) {
        L.Sub = MM_WIDE;
        return;
    }
    L.Sub = MM_SINGLE;
    if (Use_Ref && !T.Skip && Known_Find(L, T)) {  // at a known position: as a located row
        L.Done = T.Level - 1;
        L.Sub = MM_LOCATED;
        return;
    }
    if (!T.Skip && (Sampled(T.Start) || Other_Sampled(T))) {
        if (Use_Ref) {
            L.Done = T.Level - 1;
            L.Locate_Other = !Sampled(T.Start);
            L.Sub = MM_LOCATE;
            return;
        }
        Mark_Sampled(L.Fmi, T, L.Right, L.Offset, static_cast<int>(L.Tag.size()), T.Level - 1);
    }
}

// Ends a search task: Found, and (left searches) a zero Start on failure.
inline bool Mm_Search_End(Mm_Lane& L, bool Found) {
    L.Found = Found;
    if (!Found && L.Ck_I < L.Ck_N) Walk_Fail(L);
    if (!Found && !L.Right) L.Cur.Start = 0;
    return true;
}

// One step of a search task. Returns true when the task has finished.
inline bool Mm_Search_Step(Mm_Lane& L) {
    SARange& T = L.Cur;
    const int Len = static_cast<int>(L.Tag.size());
    switch (L.Sub) {
        case MM_WIDE:
            Get_SARange(Mm_Base(L, T.Level), T, L.Fmi);
            if (!T.Start) return Mm_Search_End(L, false);
            if (L.Same_Target && T.End - T.Start + 1 == L.Same_Target) {  // as rare as the half or quarter: no hit
#ifdef BATMAN_BATCH_STATS
                Batch_Stats.Same_Stopped++;
                Batch_Stats.Same_Depth += T.Level;
#endif
#ifdef BATMAN_BATCH_STATS
                Batch_Stats.Quarter_Stopped += L.Same_By_Quarter;
                Batch_Stats.Exact_Seed += L.Same_By_Exact;
#endif
                L.Same_Hit = L.Same_Target;
                return Mm_Search_End(L, false);
            }
            if (T.Level == L.Ck_Next) Walk_Capture(L, T);
            if (T.Level == Len) return Mm_Search_End(L, true);
            T.Level++;
            Mm_Search_Enter(L);
            return false;
        case MM_SINGLE: {
            if (T.Start == L.Fmi->inverseSa0) return Mm_Search_End(L, false);
            const unsigned long Index = T.Start - (T.Start > L.Fmi->inverseSa0);
            const unsigned Now = L.Fmi->bwtCode[Index / 16] << ((Index % 16) * 2) >> (BITS_IN_WORD - 2);
            const unsigned Expected = Mm_Base(L, T.Level);
            const unsigned Base = Read_Base(Expected);
            if (Expected != Now) return Mm_Search_End(L, false);
            T.Start = L.Fmi->cumulativeFreq[Base] + fm_occ::Occ_One(L.Fmi, T.Start, Base) + 1;
            if (!T.Skip && Sampled(T.Start)) {
                if (Use_Ref) {
                    L.Done = T.Level;
                    L.Locate_Other = false;
                    L.Sub = MM_LOCATE;
                    return false;
                }
                Mark_Sampled(L.Fmi, T, L.Right, L.Offset, Len, T.Level);
            }
            if (T.Level == L.Ck_Next) {  // a shared walk's point: as a search of this length ends
                SARange C = T;
                if (L.Right || !C.Skip) C.End = C.Start;
                Walk_Capture(L, C);
            }
            if (T.Level == Len) {
                if (L.Right || !T.Skip) T.End = T.Start;  // a left walk keeps a marked End
                return Mm_Search_End(L, true);
            }
            T.Level++;
            return false;
        }
        case MM_LOCATE:
            if (!Locate(L.Fmi, T, L.Right, L.Offset, Len, L.Done, L.Locate_Other)) {
                T.Level = Len;  // as Search_Located
                return Mm_Search_End(L, false);
            }
            L.Known_Pending = true;
            L.Sub = MM_LOCATED;
            return false;
        case MM_LOCATED:
            Known_Located(L, T, L.Done);
            if (!Located_Matches(T, L.Right, L.Offset, Len, L.Done, L.Packed)) {
                if (L.Ck_I < L.Ck_N) Walk_Settle(L, T, Len, T.Level);
                return Mm_Search_End(L, false);
            }
            if (L.Ck_I < L.Ck_N) Walk_Settle(L, T, Len, Len + 1);
            if (L.Right) T.Level = Len;
            return Mm_Search_End(L, true);
        default:
            return true;
    }
}

// End of a singleton walk inside an extension, with its task's MaxHits check.
inline bool Mm_Single_Done(Mm_Lane& L) {
    L.Sub = MM_POP;
    return L.TaskMaxHits && L.Out->hitCount >= L.TaskMaxHits;
}

// A single-row node of an extension (L.Cur popped), up to its walk. Returns true when the
// task has finished; leaves Sub at MM_SINGLE to walk, or MM_LOCATE / MM_LOCATED.
inline bool Mm_Single_Enter(Mm_Lane& L) {
    SARange& T = L.Cur;
    if (T.Start == 0) return Mm_Single_Done(L);
    if (Use_Ref && (T.Skip || Known_Find(L, T))) {
        L.Sub = MM_LOCATED;
        return false;
    }
    L.Sub = MM_SINGLE;
    if (!T.Skip && (Sampled(T.Start) || Other_Sampled(T))) {
        if (Use_Ref) {
            L.Locate_Other = !Sampled(T.Start);
            L.Sub = MM_LOCATE;
            return false;
        }
        Mark_Sampled(L.Fmi, T, L.Right, L.Offset, static_cast<int>(L.Tag.size()), T.Level - 1);
    }
    return false;
}

// --edit: records a change on T (Mismatch_Pos / Mismatch_Char / Edit_Type).
// --max-gaps: the gaps of T's path, whatever order its changes were recorded in: a run of
// insertions at adjacent read bases is one, and so are deletions charged to one read base.
inline int Gap_Opens(const SARange& T) {
    int Ins[MAX_MISMATCHES_BOUND], Del[MAX_MISMATCHES_BOUND], NI = 0, ND = 0;
    for (int m = 0; m < T.Mismatches && m < MAX_MISMATCHES_BOUND; m++) {
        const unsigned Kind = (T.Edit_Type >> (2 * m)) & 3;
        if (Kind == EDIT_INS) Ins[NI++] = T.Mismatch_Pos[m];
        else if (Kind != EDIT_SUB) Del[ND++] = T.Mismatch_Pos[m];
    }
    std::sort(Ins, Ins + NI);
    std::sort(Del, Del + ND);
    int Gaps = 0;
    for (int i = 0; i < NI; i++) Gaps += i == 0 || Ins[i] != Ins[i - 1] + 1;
    for (int i = 0; i < ND; i++) Gaps += i == 0 || Del[i] != Del[i - 1];
    return Gaps;
}

inline void Mm_Edit(SARange& T, Edit_Kind Kind, unsigned Base, int Pos) {
    if (T.Mismatches < MAX_MISMATCHES_BOUND) {
        T.Mismatch_Char |= Base << T.Mismatches * 2;
        T.Edit_Type |= static_cast<unsigned>(Kind) << T.Mismatches * 2;
        T.Mismatch_Pos[T.Mismatches] = static_cast<unsigned char>(Pos);
    }
    T.Mismatches++;
    if (Kind == EDIT_INS) T.Gap--;
    else if (Kind != EDIT_SUB) T.Gap++;
    T.Last_Op = static_cast<unsigned char>(Kind == EDIT_SUB ? 0 : Kind == EDIT_INS ? 1 : 2);
}

// --edit: a located single-row path (L.Cur, Pos from Locate as if ungapped). Its occurrence
// is one genome locus, so instead of walking on, the whole read is aligned there
// (Edit_Align, the window widened by the path's gaps and -n): a hit with the locus's best
// alignment if it has at most -n changes, put straight in RL_HITS (output aligns it again).
// --edit: the fewest changes (at most B; B + 1: more) for the rest of the read from read
// position I on, walking Right (to L) or left (to 0), on diagonal S (read base i against
// genome S + i), by Hamming with one-base shifts: First_Mismatch finds the first mismatch
// x, where a substitution goes on past x, a deletion (one genome base skipped) moves to
// the next diagonal in the walk direction, and an insertion (x skipped) to the one before.
// Taking each match as far as it goes before a change never loses an alignment, so the
// search is exact. A path that reaches a diagonal with as many changes as an earlier one
// but no further along the read is dropped: the earlier one's completions are as cheap
// (the same lemma), and it was searched against a best no lower than now. Without that
// the depth-first search grows as 3^B, which repeat copies that fail reach with most of
// their budget.
struct Shift_Search {
    const uint64_t* Packed;
    int L, Best;
    bool Right;
    long S0;
    int Reach[2 * MAX_MISMATCH_SEARCH + 3][MAX_MISMATCH_SEARCH + 2];  // [diagonal][changes]: furthest x (walk order)
    // The case's limits (Edit_Caps): inside the windowed segment [Seg_Lo, Seg_Hi), the
    // changes up to x in walk order are at most the room left in the windows that start at
    // or before x; positions outside the windows there take none. Past the segment only B.
    // The limit grows along the walk, and the search takes each change as late as it can,
    // so it never rejects an alignment that keeps the limits.
    int NW = 0, Seg_Lo = 0, Seg_Hi = 0, WLo[3], WHi[3], WRoom[3];

    int Cap(int X) const {
        if (X < Seg_Lo || X >= Seg_Hi) return INT_MAX;
        int C = 0;
        for (int w = 0; w < NW; w++)
            if (Right ? WLo[w] <= X : X < WHi[w]) C += WRoom[w];
        return C;
    }

    // --max-gaps: Search with the gaps counted. Opens: gaps so far; Kind (1 insertion, 2
    // deletion) and KX: the gap that a change of that kind at read base KX would extend.
    // The furthest reach is kept per (diagonal, changes, gaps, whether it can extend).
    int Max_Gaps = 0;
    unsigned Gen = 0;
    struct Reach_G { int R; unsigned Gen; } RG[2 * MAX_MISMATCH_SEARCH + 3][MAX_MISMATCH_SEARCH + 2][4][3];
    void Search_G(long S, int I, int Used, int Opens, int Kind, int KX) {
        const int Step = Right ? 1 : -1;
        // A gap ending at I goes on through I even where I matches (one gap, not two with a
        // match between): Search only branches at mismatches.
        if (Kind && KX == I && Used + 1 < Best && (NW < 0 || Used + 1 <= Cap(I))) {
            if (Kind == 2) Search_G(S + Step, I, Used + 1, Opens, 2, I);
            else if (Right ? I + 1 >= L : I - 1 < 0) Best = Used + 1;
            else Search_G(S - Step, I + Step, Used + 1, Opens, 1, I + Step);
        }
        const int X = Right ? First_Mismatch(static_cast<unsigned long>(S), I, L, true, Packed)
                            : First_Mismatch(static_cast<unsigned long>(S), 0, I + 1, false, Packed);
        if (X < 0) {
            Best = std::min(Best, Used);
            return;
        }
        if (Used + 1 >= Best) return;
        if (NW >= 0 && Used + 1 > Cap(X)) return;
        const int Contig = Kind && KX == X ? Kind : 0;
        Reach_G& R = RG[S - S0 + MAX_MISMATCH_SEARCH + 1][Used][Opens][Contig];
        const int Far = Right ? X : -X;
        if (R.Gen == Gen && Far <= R.R) return;
        R = {Far, Gen};
        auto Try = [&](long S2, int I2, int Opens2, int Kind2, int KX2) {
            if (Used + 1 >= Best || Opens2 > Max_Gaps) return;
            if (Right ? I2 >= L : I2 < 0) Best = Used + 1;
            else Search_G(S2, I2, Used + 1, Opens2, Kind2, KX2);
        };
        Try(S, X + Step, Opens, 0, 0);                                         // substitution
        Try(S + Step, X, Opens + (Contig == 2 ? 0 : 1), 2, X);                  // deletion
        Try(S - Step, X + Step, Opens + (Contig == 1 ? 0 : 1), 1, X + Step);    // insertion
    }

    void Search(long S, int I, int Used) {
        const int X = Right ? First_Mismatch(static_cast<unsigned long>(S), I, L, true, Packed)
                            : First_Mismatch(static_cast<unsigned long>(S), 0, I + 1, false, Packed);
        if (X < 0) {
            Best = std::min(Best, Used);
            return;
        }
        if (Used + 1 >= Best) return;
        if (NW >= 0 && Used + 1 > Cap(X)) return;  // every move here is a change charged to X
        int& R = Reach[S - S0 + MAX_MISMATCH_SEARCH + 1][Used];
        const int Far = Right ? X : -X;
        if (Far <= R) return;
        R = Far;
        const int Step = Right ? 1 : -1;
        auto Try = [&](long S2, int I2) {
            if (Used + 1 >= Best) return;
            if (Right ? I2 >= L : I2 < 0) Best = Used + 1;
            else Search(S2, I2, Used + 1);
        };
        Try(S, X + Step);         // substitution
        Try(S + Step, X);         // deletion
        Try(S - Step, X + Step);  // insertion
    }
};

// The case limits of a windowed extension's check (Shift_Search::Cap): its windows'
// room left after the path's changes, for those reaching into the rest. NW = -1: none.
struct Edit_Caps {
    int NW = -1, Seg_Lo = 0, Seg_Hi = 0, WLo[3], WHi[3], WRoom[3];
};

int Shift_Hamming(const uint64_t* Packed, int L, long S, int I, bool Right, int B, const Edit_Caps& C, int Opens = 0,
                  int Kind = 0) {
    static thread_local Shift_Search Q;
    Q.NW = C.NW;
    Q.Seg_Lo = C.Seg_Lo;
    Q.Seg_Hi = C.Seg_Hi;
    for (int w = 0; w < C.NW; w++) {
        Q.WLo[w] = C.WLo[w];
        Q.WHi[w] = C.WHi[w];
        Q.WRoom[w] = C.WRoom[w];
    }
    Q.Packed = Packed;
    Q.L = L;
    Q.Right = Right;
    Q.S0 = S;
    Q.Best = B + 1;
    if (Search_Max_Gaps) {  // with its prefix's gaps, and the one it ends on at I (Kind) to extend
        Q.Max_Gaps = Search_Max_Gaps;
        if (++Q.Gen == 0) {
            for (auto& A : Q.RG) for (auto& Bq : A) for (auto& Cq : Bq) for (auto& D : Cq) D.Gen = 0;
            Q.Gen = 1;
        }
        Q.Search_G(S, I, 0, Opens, Kind, I);
        return Q.Best;
    }
    for (auto& Row : Q.Reach)
        for (int& r : Row) r = INT_MIN;
    Q.Search(S, I, 0);
    return Q.Best;
}

// The read's failed-check slot for Key (Edit_Fails): its entry, or the empty one it goes in.
Mm_Lane::Edit_Fail& Edit_Fail_Slot(Mm_Lane& L, unsigned long Key, unsigned Sig) {
    if (2 * (L.Fail_N + 1) > L.Edit_Fails.size()) {  // grow to keep it at most half full
        std::vector<Mm_Lane::Edit_Fail> Old(std::max<size_t>(256, 2 * L.Edit_Fails.size()), Mm_Lane::Edit_Fail{0, 0, 0, 0});
        Old.swap(L.Edit_Fails);
        L.Fail_N = 0;
        for (const auto& F : Old)
            if (F.Gen == L.Fail_Gen) { Edit_Fail_Slot(L, F.Key, F.Sig) = F; L.Fail_N++; }
    }
    const size_t Mask = L.Edit_Fails.size() - 1;
    size_t i = ((Key ^ Sig * 0xC2B2AE3D27D4EB4FULL) * 0x9E3779B97F4A7C15ULL) >> 20 & Mask;
    while (L.Edit_Fails[i].Gen == L.Fail_Gen && (L.Edit_Fails[i].Key != Key || L.Edit_Fails[i].Sig != Sig)) i = (i + 1) & Mask;
    return L.Edit_Fails[i];
}

int Edit_Align_LV(const uint64_t* W, int L, long G, int Slack, int K, long& Start, std::vector<uint32_t>* Cigar,
                  std::string* MD);

int Edit_Window_Cost(const uint64_t* W, const char* Read, int L, long G, int Slack);
int Fewest_Changes(const uint64_t* W, int L, long G, int Slack, long& Start, std::vector<uint32_t>* Cigar, std::string* MD);

// --score with -m: the cost of a range hit's own path (its recorded changes; adjacent
// insertions, or deletions charged to one read base, are one gap), at least its locus's
// cheapest.
int Path_Cost(const SARange& T) {
    int Cost = 0, Prev_Kind = -1, Prev_Pos = -2;
    for (int m = 0; m < T.Mismatches && m < MAX_MISMATCHES_BOUND; m++) {
        const int Kind = (T.Edit_Type >> (2 * m)) & 3, Pos = T.Mismatch_Pos[m];
        const int Ext = Kind == EDIT_INS ? Score_EI : Score_ED;
        if (Kind == EDIT_SUB) Cost += Score_A;
        else if (Kind == Prev_Kind && (Kind == EDIT_INS ? std::abs(Pos - Prev_Pos) == 1 : Pos == Prev_Pos)) Cost += Ext;
        else Cost += Score_O + Ext;
        Prev_Kind = Kind, Prev_Pos = Pos;
    }
    return Cost;
}

// --edit with -m: counts a final hit of Rows rows, now or once its key's rounds have run.
inline void Edit_Count(Mm_Lane& L, ForwardResults& To, const SARange& T, unsigned long Rows) {
    // A path past --max-gaps is no alignment the output may report: it never counts early.
    const int Key = Edit_Max_Gaps && Gap_Opens(T) > Edit_Max_Gaps ? 255 : Use_Score && Use_Cost_Stop ? Path_Cost(T) : T.Mismatches;
    if (Edit_Settle && &To == &L.Res[RL_HITS] && Key > L.Released) L.Later[L.Strand][std::min(Key, 255)] += Rows;
    else To.hitCount += Rows;
}

inline void Edit_Verify(Mm_Lane& L) {
    const SARange& T = L.Cur;
    const int Len = static_cast<int>(L.All.size());
    const int Need = Edit_Limit + std::abs(static_cast<int>(T.Gap)) + 1;  // where the path's alignments can start
    const long Guess = static_cast<long>(T.Pos) - (L.Right ? T.Gap : 0);
    // A window that already gave this read strand a hit and holds every start this one
    // needs: output aligns that window to its best already.
    for (const auto& W : L.Edit_Seen[L.Strand])
        if (Guess - Need >= W.first - W.second && Guess + Need <= W.first + W.second) return;
    const int Slack = Need + Edit_Limit;
    const int B = Edit_Limit - T.Mismatches;
    if (B < 0) return;
    // The path fixes the alignment of what it matched; only the rest of the read is
    // searched, from the row's end on its diagonal Pos. A row located elsewhere (an exact
    // seed's, or an earlier stage's) with gaps, whose Pos may be its other end's diagonal,
    // is aligned whole instead.
    const long S = static_cast<long>(T.Pos);
    int E;
    if (S - Edit_Limit < 0 || S + Len + Edit_Limit + 64 > static_cast<long>(Text_Length) || (!L.Edit_Decoded && T.Gap)) {
        long Start;
        E = Edit_Align(L.All.data(), Len, Guess, Slack, Edit_Limit, Start);
    } else {
        const int Done = T.Level - 1, Tag_Len = static_cast<int>(L.Tag.size());
        const int I = L.Right ? L.Offset + Done : L.Offset + Tag_Len - Done - 1;
        const bool Ended = L.Right ? I >= Len : I < 0;
        int R = 0;
        if (!Ended) {
            // A windowed extension's case limits the rest's changes inside its segment: its
            // windows' counts, less the path's changes there. Past the segment, the case's later
            // steps (and their chains) allow up to -n.
            Edit_Caps C;
            unsigned Sig = 0;
            if (Use_Edit_Caps && L.Task == TASK_WINDOW) {
                C.NW = 0;
                C.Seg_Lo = L.Offset;
                C.Seg_Hi = L.Offset + Tag_Len;
                Sig = 1u << 31 | static_cast<unsigned>(L.PC) << 12;
                for (int w = 0; w < L.W.N; w++) {
                    if (L.Right ? L.W.Hi[w] <= I : L.W.Lo[w] > I) continue;  // all walked
                    const int Room = std::max(0, L.W.Need[w] - Window_Count(T, L.W, w));
                    C.WLo[C.NW] = L.W.Lo[w];
                    C.WHi[C.NW] = L.W.Hi[w];
                    C.WRoom[C.NW] = Room;
                    Sig |= static_cast<unsigned>(std::min(Room, 7)) << (3 * w);
                    C.NW++;
                }
                Sig |= static_cast<unsigned>(C.NW) << 9;
            }
            int Opens = 0, Kind = 0;
            if (Search_Max_Gaps) {
                // The prefix's gaps; one ending next to I may go on into the rest (an insertion
                // just before I, or deletions charged to I or, walking left, to I + 1).
                Opens = Gap_Opens(T);
                for (int m = 0; m < T.Mismatches && m < MAX_MISMATCHES_BOUND; m++) {
                    const unsigned K2 = (T.Edit_Type >> (2 * m)) & 3;
                    const int P = T.Mismatch_Pos[m];
                    if (K2 == EDIT_INS && P == (L.Right ? I - 1 : I + 1)) Kind = 1;
                    else if (K2 != EDIT_SUB && K2 != EDIT_INS && (P == I || P == (L.Right ? I : I + 1))) Kind = Kind ? Kind : 2;
                }
                if (Opens > Search_Max_Gaps) return;
            }
            if (Search_Max_Gaps) Sig ^= (static_cast<unsigned>(Opens) << 4 | static_cast<unsigned>(Kind)) * 0x9E3779B1u + 1;
            // The check depends only on (S, I, direction, strand), the limits and B: one that
            // failed with at least this budget fails again, whatever path reached it.
            Mm_Lane::Edit_Fail* F = nullptr;
            if (Use_Edit_Fails) {
                const unsigned long Key = static_cast<unsigned long>(S) << 15 | static_cast<unsigned long>(I) << 2 |
                                          static_cast<unsigned long>(L.Strand) << 1 | (L.Right ? 1 : 0);
                F = &Edit_Fail_Slot(L, Key, Sig);
                if (F->Gen == L.Fail_Gen) {
                    if (F->B >= B) return;
                } else {
                    *F = {Key, Sig, L.Fail_Gen, -1};
                    L.Fail_N++;
                }
            }
            R = Shift_Hamming(L.Packed, Len, S, I, L.Right, B, C, Opens, Kind);
            if (R > B) {
                if (F) F->B = B;
                return;
            }
        }
        E = T.Mismatches + R;
        // A step that hands its rows on (the 2- and 3-change seeds' first step, RL_SEED_2 up)
        // has checked only its own side: the rest of the read, past the seed, is the next
        // step's. The row is finished here with that partial count (a lower bound; output
        // aligns the window whole). Use_Edit_Full aligns it whole here for the true count.
        if (E <= Edit_Limit && Use_Edit_Full && L.Out >= &L.Res[RL_SEED_2] && L.Out < &L.Res[RL_LISTS]) {
            long Start;
            E = Fewest_Changes(L.Packed, Len, Guess, Slack, Start, nullptr, nullptr);
            if (E == -2) E = Edit_Align(L.All.data(), Len, Guess, Slack, Edit_Limit, Start);
        }
    }
    if (E > Edit_Limit) return;
    L.Edit_Seen[L.Strand].push_back({Guess, Slack});
    // Output aligns it again over the same window: Pos the window's centre, Gap its width.
    SARange H = T;
    H.Skip = 1;
    H.End = H.Start;
    H.Pos = static_cast<unsigned long>(Guess);
    H.Mismatches = static_cast<char>(E);
    H.Mismatch_Char = H.Edit_Type = 0;
    // The 0|0 step's exact occurrences go to its list (RL_EXACT), for OP_COUNT_EXACT and the
    // exact-read rules; a skipped window can only undercount them, which keeps them safe.
    ForwardResults& To = E == 0 && L.Out == &L.Res[RL_EXACT] ? *L.Out : L.Res[RL_HITS];
    To.hits.push_back(H);
    // With -m, a hit with more changes than the rounds run so far allow waits for its round
    // before it counts toward MaxHits (Mm_Run): a later round may still find a better one.
    // With --score the key is the window's cheapest cost (Edit_Window_Cost): an alignment with
    // R or more changes costs at least Score_Least(R).
    // With --max-gaps the key keeps to the gaps (the search does not): the window's fewest
    // changes within them, 255 (never counted early) when there are none within -n.
    int Key = E;
    if (Edit_Settle && Use_Score && Use_Cost_Stop) Key = Edit_Window_Cost(L.Packed, L.All.data(), Len, Guess, Slack);
    else if (Edit_Settle && Edit_Max_Gaps) {
        long St;
        const int C = Fewest_Changes(L.Packed, Len, Guess, Slack, St, nullptr, nullptr);
        Key = C >= 0 && C <= Edit_Limit ? C : C == -2 ? E : 255;
    }
    if (Edit_Settle && Key > L.Released) L.Later[L.Strand][std::min(Key, 255)]++;
    else To.hitCount++;
}

// --edit: a hit or a child node of an extension (Window: of a windowed one).
inline bool Edit_Push(Mm_Lane& L, SARange& T, bool Window, bool Consumed) {
    const int Len = static_cast<int>(L.Tag.size());
    // A left walk takes a deletion charged to x just after consuming x; for the tag's
    // first base (Offset, consumed last) that is past the tag: Level Len + 1 (Edit_Tag_End).
    if (Consumed && T.Level == Len && !L.Right && L.Offset > 0) {
        T.Level = Len + 1;
        L.Stack.push_back(T);
        return false;
    }
    if (Consumed && T.Level == Len) {
        if (Window ? !Windows_Hold(T, L.W, L.Offset, L.Offset + Len) : T.Mismatches != L.Count) return false;
        L.Out->hits.push_back(T);
        Edit_Count(L, *L.Out, T, T.Skip ? 1 : T.End - T.Start + 1);
        return L.TaskMaxHits && L.Out->hitCount >= L.TaskMaxHits;
    }
    if (Consumed) T.Level++;
    L.Stack.push_back(T);
    return false;
}

// --edit: a left walk's node that has consumed its whole tag (Level Len + 1, Edit_Push):
// the hit if it has its count, and deletions charged to the tag's first base (Offset),
// which the walk takes only now. At the count (not windowed) the node is deferred, its
// deletions for the next round. Returns true when MaxHits stops the task.
inline bool Edit_Tag_End(Mm_Lane& L, SARange Range, bool Window) {
    const int Len = static_cast<int>(L.Tag.size()), a = L.Offset;
    if (Window ? Windows_Hold(Range, L.W, L.Offset, L.Offset + Len) : Range.Mismatches == L.Count) {
        SARange H = Range;
        H.Level = Len;
        L.Out->hits.push_back(H);
        Edit_Count(L, *L.Out, H, H.Skip ? 1 : H.End - H.Start + 1);
        if (L.TaskMaxHits && L.Out->hitCount >= L.TaskMaxHits) return true;
    }
    if (Range.Last_Op == 1) return false;  // a deletion next to an insertion: one substitution
    if (!Window && Range.Mismatches >= L.Count) {
        Range.Forbidden_Base = NO_BASE;
        L.Out->mismatches.push_back(Range);
        return false;
    }
    if (Window ? !Window_Can_Change(Range, L.W, a) : Range.Mismatches >= L.Count) return false;
    Branch_Detect(Range, L.Fmi, L.Offset);
    struct { unsigned long Start, End, Other; } Branches[4];
    unsigned char Has[4];
    for (int b = 0; b < 4; b++) {
        Branches[b].Start = Branch_Ranges[b].Start;
        Branches[b].End = Branch_Ranges[b].End;
        Branches[b].Other = Branch_Ranges[b].Other_Start;
        Has[b] = Branch_Characters[b] != 0;
    }
    for (int b = 0; b < 4; b++) {
        if (!Has[b]) continue;
        SARange T = Range;
        T.Forbidden_Base = NO_BASE;
        T.Start = Branches[b].Start;
        T.End = Branches[b].End;
        T.Other_Start = Branches[b].Other;
        Mm_Edit(T, EDIT_DEL_L, b, a);
        if (Search_Max_Gaps && Gap_Opens(T) > Search_Max_Gaps) continue;
        if (Edit_Push(L, T, Window, false)) return true;
    }
    return false;
}

// --edit: whether this program step's extensions have already expanded T's state (the same
// SA range at the same read level, gap, last kind and forbidden base) with no more changes:
// the same genome strings and the same rest of the read, so the same completions at no
// greater cost. Records it otherwise. Not for windowed extensions, whose windows count
// the changes' positions.
inline bool Edit_Seen_State(Mm_Lane& L, const SARange& T) {
    constexpr unsigned Size = 1u << 12, Probes = 8;
    if (L.Edit_Memo.size() != Size) L.Edit_Memo.assign(Size, Mm_Lane::Edit_State{0, 0, 0, 0, 0, 0, 0, 0});
    if (L.Edit_PC != L.PC) {
        L.Edit_PC = L.PC;
        if (++L.Edit_Gen == 0) {
            for (auto& S : L.Edit_Memo) S.Gen = 0;
            L.Edit_Gen = 1;
        }
    }
    uint64_t h = T.Start * 0x9E3779B97F4A7C15ULL ^ (T.End + 0x632BE59BD9B4E019ULL) * 0xBF58476D1CE4E5B9ULL;
    h ^= static_cast<uint64_t>(T.Level) << 32 ^ static_cast<uint64_t>(static_cast<unsigned char>(T.Gap)) << 16 ^
         static_cast<uint64_t>(T.Last_Op) << 8 ^ T.Forbidden_Base;
    h ^= h >> 29;
    const unsigned char C = static_cast<unsigned char>(T.Mismatches);
    for (unsigned k = 0; k < Probes; k++) {
        Mm_Lane::Edit_State& S = L.Edit_Memo[(h + k) & (Size - 1)];
        if (S.Gen != L.Edit_Gen) {
            S = {T.Start, T.End, T.Level, L.Edit_Gen, T.Gap, T.Last_Op, T.Forbidden_Base, C};
            return false;
        }
        if (S.Start == T.Start && S.End == T.End && S.Level == T.Level && S.Gap == T.Gap && S.Op == T.Last_Op &&
            S.Fb == T.Forbidden_Base) {
            if (S.Changes <= C) return true;
            S.Changes = C;
            return false;
        }
    }
    return false;  // the table is full here: expand it
}

// --edit: one node of an extension (Window: a windowed one), in place of the Hamming
// loop: a located (or sampled) single row is aligned at its locus (Edit_Verify); otherwise
// the node branches into a match, substitutions, an insertion of the next read base and
// deletions of each genome base, each change charged as Edit_Kind says. An insertion next
// to a deletion is never taken (one substitution is cheaper). An extension (not windowed)
// at its count takes the exact step only and defers the node, whose other moves the next
// round (OP_RESUME, Forbidden_Base the exact base) tries. Returns true when MaxHits stops
// the task.
inline bool Edit_Node(Mm_Lane& L, SARange Range, bool Window) {
    const int Len = static_cast<int>(L.Tag.size());
    if (Use_Ref && Range.Skip) {
        L.Cur = Range;
        L.Edit_Decoded = false;
        L.Sub = MM_LOCATED;
        return false;
    }
    // A single row is one genome locus: decoded here (no branching on), the rest of the
    // read is checked there by shifted Hamming (Edit_Verify).
    if (Use_Ref && Range.End == Range.Start) {
        L.Cur = Range;
        if (!Locate_At(Row_Sa(L.Fmi, Range.Start), L.Cur, L.Right, L.Offset, Len, Range.Level - 1)) return false;
        L.Edit_Decoded = true;
        L.Sub = MM_LOCATED;
        return false;
    }
    // A node that has just matched c^M lies over N runs at every occurrence (N_Search_Prune):
    // nothing it leads to can be reported.
    if (In_N_Search(Range, L.Fmi)) return false;
    // A range of a few rows is as many loci: each row is checked as a single row. Under
    // edits such ranges branch on for long without narrowing (benchmark/edit_distance.md:
    // most nodes at -n 7 have 2-16 rows). Repeat-rich genomes prefer a lower limit, where
    // the walk shares more between copies that mostly fail.
    if (Use_Ref && Range.End - Range.Start < Edit_Rows) {
        const SARange Saved = L.Cur;  // a cross extension's caller keeps its search range there
        for (unsigned long r = Range.Start; r <= Range.End; r++) {
            L.Cur = Range;
            L.Cur.Start = r;
            L.Cur.Other_Start = 0;  // a row of the range: its other-index row is not known
            if (!Locate_At(Row_Sa(L.Fmi, r), L.Cur, L.Right, L.Offset, Len, Range.Level - 1)) continue;
            L.Edit_Decoded = true;
            Edit_Verify(L);
        }
        L.Cur = Saved;
        return false;
    }
    if (!Window && Edit_Seen_State(L, Range)) return false;
    if (Range.Level > Len) return Edit_Tag_End(L, Range, Window);
    const int x = Mm_Read_Pos(L, Range.Level);
    const unsigned Expected = Mm_Base(L, Range.Level);
    // Canonical insertions: just after inserting read base c, a next read base equal to c is
    // not matched or substituted (inserting this one and matching the other instead costs the
    // same), only inserted, within the tag (and one window).
    const int Prev = L.Right ? x - 1 : x + 1;
    const bool Ins_Run = Range.Last_Op == 1 && Range.Level > 1 && Mm_Base(L, Range.Level - 1) == Expected &&
                         (!Window || Window_Of(L.W, Prev) == Window_Of(L.W, x));
    if (!Window && Range.Mismatches >= L.Count) {  // at the count: the exact step, the node deferred
        if (Ins_Run) {
            Range.Forbidden_Base = static_cast<unsigned char>(Expected);
            L.Out->mismatches.push_back(Range);
            return false;
        }
        SARange Temp = Range;
        Get_SARange(Expected, Temp, L.Fmi);
        Range.Forbidden_Base = static_cast<unsigned char>(Expected);
        L.Out->mismatches.push_back(Range);
        if (!Temp.Start) return false;
        Temp.Forbidden_Base = NO_BASE;
        Temp.Last_Op = 0;
        return Edit_Push(L, Temp, false, true);
    }
    auto Can = [&](const SARange& T, int Pos) {
        return Window ? Window_Can_Change(T, L.W, Pos) : T.Mismatches < L.Count;
    };
    // a deletion is charged to x walking right (before x), to the base just matched walking left
    const int Del_Pos = L.Right ? x : x + 1;
    bool Del_Ok = Range.Last_Op != 1 && (L.Right ? x > 0 : Range.Level > 1) && Can(Range, Del_Pos);
    const bool Ins_Ok = Range.Last_Op != 2 && Can(Range, x);
    // Canonical deletions, inside the tag (and one window): a deletion of a genome base equal
    // to x is taken after matching x instead (never worse).
    // With --max-gaps the shift is off: inside a run of deletions it would split one gap in two.
    const bool Del_Shift = !Search_Max_Gaps && Range.Level < Len && (!Window || Window_Of(L.W, Del_Pos) == Window_Of(L.W, L.Right ? x + 1 : x));
    Branch_Detect(Range, L.Fmi, L.Offset);
    struct { unsigned long Start, End, Other; } Branches[4];
    unsigned char Has[4];
    for (int b = 0; b < 4; b++) {
        Branches[b].Start = Branch_Ranges[b].Start;
        Branches[b].End = Branch_Ranges[b].End;
        Branches[b].Other = Branch_Ranges[b].Other_Start;
        Has[b] = Branch_Characters[b] != 0;
    }
    for (int b = 0; b < 4; b++) {
        if (!Has[b]) continue;
        if (!Ins_Run && static_cast<unsigned>(b) != Range.Forbidden_Base &&
            (static_cast<unsigned>(b) == Expected || Can(Range, x))) {
            SARange T = Range;
            T.Forbidden_Base = NO_BASE;
            T.Start = Branches[b].Start;
            T.End = Branches[b].End;
            T.Other_Start = Branches[b].Other;
            if (static_cast<unsigned>(b) != Expected) Mm_Edit(T, EDIT_SUB, b, x);
            else T.Last_Op = 0;
            if (Edit_Push(L, T, Window, true)) return true;
        }
        if (Del_Ok && !(Del_Shift && static_cast<unsigned>(b) == Expected)) {
            SARange T = Range;
            T.Forbidden_Base = NO_BASE;
            T.Start = Branches[b].Start;
            T.End = Branches[b].End;
            T.Other_Start = Branches[b].Other;
            Mm_Edit(T, L.Right ? EDIT_DEL_R : EDIT_DEL_L, b, Del_Pos);
            if (!(Search_Max_Gaps && Gap_Opens(T) > Search_Max_Gaps) && Edit_Push(L, T, Window, false)) return true;
        }
    }
    if (Ins_Ok) {
        SARange T = Range;
        T.Forbidden_Base = NO_BASE;
        Mm_Edit(T, EDIT_INS, Expected, x);
        if (!(Search_Max_Gaps && Gap_Opens(T) > Search_Max_Gaps) && Edit_Push(L, T, Window, true)) return true;
    }
    return false;
}

// One step of an extension task. Returns true when the task has finished.
inline bool Mm_Extend_Step(Mm_Lane& L) {
    const int Len = static_cast<int>(L.Tag.size());
    ForwardResults& Out = *L.Out;
    switch (L.Sub) {
        case MM_POP: {
            if (L.Stack.empty()) return true;
            SARange Range = L.Stack.back();
            L.Stack.pop_back();
            if (Use_Edit) return Edit_Node(L, Range, false);
            if (In_N_Search(Range, L.Fmi)) return false;  // inside N runs: nothing to report (N_Search_Prune)
            if (Range.End == Range.Start || Range.Skip) {
                L.Cur = Range;
                if (Mm_Single_Enter(L)) return true;
                if (L.Sub != MM_SINGLE) return false;
                return Mm_Extend_Step(L);  // its row was prefetched for this step
            }
            if (Range.Mismatches == L.Count) {  // at threshold: exact step only
                const unsigned char Expected = Mm_Base(L, Range.Level);
                SARange Temp = Range;
                Get_SARange(Expected, Temp, L.Fmi);
                if (!Temp.Start || Temp.End - Temp.Start != Range.End - Range.Start) {
                    Range.Forbidden_Base = Expected;
                    Out.mismatches.push_back(Range);
                }
                if (!Temp.Start) return false;
                Temp.Forbidden_Base = NO_BASE;
                if (Temp.Level == Len) {
                    Out.hits.push_back(Temp);
                    Out.hitCount += Temp.Skip ? 1 : Temp.End - Temp.Start + 1;
                    return L.TaskMaxHits && Out.hitCount >= L.TaskMaxHits;
                }
                Temp.Level++;
                L.Stack.push_back(Temp);
                return false;
            }
            Branch_Detect(Range, L.Fmi, L.Offset);
            for (int Branch = 0; Branch < 4; Branch++) {
                if (!Branch_Characters[Branch] || Branch == Range.Forbidden_Base) continue;
                SARange Temp = Range;
                Temp.Forbidden_Base = NO_BASE;
                Temp.Start = Branch_Ranges[Branch].Start;
                Temp.End = Branch_Ranges[Branch].End;
                Temp.Other_Start = Branch_Ranges[Branch].Other_Start;
                if (Mm_Base(L, Temp.Level) != static_cast<unsigned>(Branch)) {
                    Temp.Mismatch_Char = Temp.Mismatch_Char | (Branch << Temp.Mismatches * 2);
                    Temp.Mismatch_Pos[Temp.Mismatches] = Mm_Read_Pos(L, Temp.Level);
                    Temp.Mismatches++;
                }
                if (Temp.Mismatches > L.Count) continue;
                if (Temp.Level == Len) {
                    if (Temp.Mismatches == L.Count) {
                        Out.hits.push_back(Temp);
                        Out.hitCount += Temp.Skip ? 1 : Temp.End - Temp.Start + 1;
                        if (L.TaskMaxHits && Out.hitCount >= L.TaskMaxHits) return true;
                    }
                    continue;
                }
                Temp.Level++;
                L.Stack.push_back(Temp);
            }
            return false;
        }
        case MM_SINGLE: {
            SARange& T = L.Cur;
            if (T.Start == L.Fmi->inverseSa0) return Mm_Single_Done(L);
            const unsigned long Index = T.Start - (T.Start > L.Fmi->inverseSa0);
            const unsigned Now = L.Fmi->bwtCode[Index / 16] << ((Index % 16) * 2) >> (BITS_IN_WORD - 2);
            if (Now == T.Forbidden_Base) return Mm_Single_Done(L);
            const unsigned Expected = Mm_Base(L, T.Level);
            const unsigned Base = Read_Base(Expected);
            if (Now != Expected && T.Mismatches == L.Count) {  // at threshold: defer the parent
                if (!T.Skip) T.End = T.Start;
                T.Forbidden_Base = Expected;
                Out.mismatches.push_back(T);
                return Mm_Single_Done(L);
            }
            T.Forbidden_Base = NO_BASE;
            if (Now == Expected) T.Start = L.Fmi->cumulativeFreq[Base] + fm_occ::Occ_One(L.Fmi, T.Start, Base) + 1;
            else T.Start = L.Fmi->cumulativeFreq[Now] + fm_occ::Occ_One(L.Fmi, T.Start, Now) + 1;
            if (!T.Skip && Sampled(T.Start)) {
                Mark_Sampled(L.Fmi, T, L.Right, L.Offset, Len, T.Level);
            }
            if (Expected != Now) {
                T.Mismatch_Char = T.Mismatch_Char | (Now << T.Mismatches * 2);
                T.Mismatch_Pos[T.Mismatches] = Mm_Read_Pos(L, T.Level);
                T.Mismatches++;
            }
            if (Use_Ref && T.Skip) {  // just reached a sampled row
                T.Level++;
                L.Locate_Other = false;
                L.Sub = MM_LOCATE;
                return false;
            }
            if (T.Mismatches <= L.Count) {
                if (T.Level == Len) {
                    if (T.Mismatches == L.Count) {
                        if (!T.Skip) T.End = T.Start;
                        Out.hits.push_back(T);
                        Out.hitCount += T.Skip ? 1 : T.End - T.Start + 1;
                    }
                    return Mm_Single_Done(L);
                }
                T.Level++;
            }
            return false;
        }
        case MM_LOCATE:
            if (!Locate(L.Fmi, L.Cur, L.Right, L.Offset, Len, L.Cur.Level - 1, L.Locate_Other)) return Mm_Single_Done(L);
            L.Known_Pending = true;
            L.Sub = MM_LOCATED;
            return false;
        case MM_LOCATED:
            if (Use_Edit) {
                Edit_Verify(L);
                return Mm_Single_Done(L);
            }
            Known_Located(L, L.Cur, L.Cur.Level - 1);
            Extend_Located(L.Cur, L.Right, L.Offset, Len, L.Count, Out, L.Packed);
            return Mm_Single_Done(L);
        default:
            return true;
    }
}

inline void Mm_Start_Search(Mm_Lane& L, bool Right, std::string_view Tag, int Offset, const SARange& R, ActiveBWT* Fmi) {
    L.Same_Target = 0;
    L.Same_Hit = 0;
    L.Task = TASK_SEARCH;
    L.Right = Right;
    L.Tag = Tag;
    L.Offset = Offset;
    L.Fmi = Fmi;
    L.Cur = R;
    L.Cur.Anchor = Right ? Offset : Offset + static_cast<int>(Tag.size());  // the search's string starts (ends) with Tag
    L.Found = false;
    Mm_Search_Enter(L);
}

// Returns false if there is nothing to extend (no range).
inline bool Mm_Start_Extend(Mm_Lane& L, bool Right, std::string_view Tag, int Offset, const SARange& R, int Count,
                            ActiveBWT* Fmi, ForwardResults* Out, unsigned MaxHits) {
    if (!R.Start) return false;
    L.Task = TASK_EXTEND;
    L.Right = Right;
    L.Tag = Tag;
    L.Offset = Offset;
    L.Count = Count;
    L.Fmi = Fmi;
    L.Out = Out;
    L.TaskMaxHits = MaxHits;
    L.Stack.assign(1, R);
    L.Sub = MM_POP;
    return true;
}

// A windowed extension (1|1): as Mm_Start_Extend, with windows W instead of Count.
inline bool Mm_Start_Window(Mm_Lane& L, bool Right, std::string_view Tag, int Offset, const SARange& R,
                            const Mm_Windows& W, ForwardResults* Out, unsigned MaxHits) {
    if (!Mm_Start_Extend(L, Right, Tag, Offset, R, 0, Right ? revfmi : fwfmi, Out, MaxHits)) return false;
    L.Task = TASK_WINDOW;
    L.W = W;
    return true;
}

// A windowed node T that has matched its last base, or a child to extend further.
// Returns true when MaxHits stops the task.
inline bool Mm_Window_Push(Mm_Lane& L, SARange& T) {
    if (T.Level == static_cast<int>(L.Tag.size())) {
        L.Out->hits.push_back(T);
        L.Out->hitCount += T.Skip ? 1 : T.End - T.Start + 1;
        return L.TaskMaxHits && L.Out->hitCount >= L.TaskMaxHits;
    }
    T.Level++;
    L.Stack.push_back(T);
    return false;
}

inline void Mm_Record(SARange& T, unsigned Base, int Pos) {
    T.Mismatch_Char |= Base << T.Mismatches * 2;
    T.Mismatch_Pos[T.Mismatches] = Pos;
    T.Mismatches++;
}

// One step of a windowed extension: an extension's loop and singleton walk, where a
// mismatch is allowed only at a position whose window has room (Window_Can_Change), a
// node is dropped once a window can no longer reach its count (Window_Keep), and nothing
// is deferred. Returns true when the task has finished.
inline bool Mm_Window_Step(Mm_Lane& L) {
    const int Len = static_cast<int>(L.Tag.size());
    switch (L.Sub) {
        case MM_POP: {
            if (L.Stack.empty()) return true;
            SARange Range = L.Stack.back();
            L.Stack.pop_back();
            if (Use_Edit) return Edit_Node(L, Range, true);
            if (In_N_Search(Range, L.Fmi)) return false;  // inside N runs: nothing to report (N_Search_Prune)
            if (Range.End == Range.Start || Range.Skip) {
                L.Cur = Range;
                if (Mm_Single_Enter(L)) return true;
                if (L.Sub != MM_SINGLE) return false;
                return Mm_Window_Step(L);  // its row was prefetched for this step
            }
            const int x = Mm_Read_Pos(L, Range.Level);
            const unsigned Expected = Mm_Base(L, Range.Level);
            if (!Window_Can_Change(Range, L.W, x)) {  // exact step only
                SARange T = Range;
                Get_SARange(Expected, T, L.Fmi);
                if (!T.Start || !Window_Keep(T, L.W, x, L.Right)) return false;
                return Mm_Window_Push(L, T);
            }
            Branch_Detect(Range, L.Fmi, L.Offset);
            for (int Branch = 0; Branch < 4; Branch++) {
                if (!Branch_Characters[Branch]) continue;
                SARange T = Range;
                T.Start = Branch_Ranges[Branch].Start;
                T.End = Branch_Ranges[Branch].End;
                T.Other_Start = Branch_Ranges[Branch].Other_Start;
                if (static_cast<unsigned>(Branch) != Expected) Mm_Record(T, Branch, x);
                if (!Window_Keep(T, L.W, x, L.Right)) continue;
                if (Mm_Window_Push(L, T)) return true;
            }
            return false;
        }
        case MM_SINGLE: {
            SARange& T = L.Cur;
            if (T.Start == L.Fmi->inverseSa0) return Mm_Single_Done(L);
            const unsigned long Index = T.Start - (T.Start > L.Fmi->inverseSa0);
            const unsigned Now = L.Fmi->bwtCode[Index / 16] << ((Index % 16) * 2) >> (BITS_IN_WORD - 2);
            const unsigned Expected = Mm_Base(L, T.Level);
            const unsigned Base = Read_Base(Expected);
            const int x = Mm_Read_Pos(L, T.Level);
            if (Now != Expected && !Window_Can_Change(T, L.W, x)) return Mm_Single_Done(L);
            if (Now == Expected) T.Start = L.Fmi->cumulativeFreq[Base] + fm_occ::Occ_One(L.Fmi, T.Start, Base) + 1;
            else T.Start = L.Fmi->cumulativeFreq[Now] + fm_occ::Occ_One(L.Fmi, T.Start, Now) + 1;
            if (!T.Skip && Sampled(T.Start)) {
                Mark_Sampled(L.Fmi, T, L.Right, L.Offset, Len, T.Level);
            }
            if (Now != Expected) Mm_Record(T, Now, x);
            if (!Window_Keep(T, L.W, x, L.Right)) return Mm_Single_Done(L);
            if (Use_Ref && T.Skip) {  // just reached a sampled row
                T.Level++;
                L.Locate_Other = false;
                L.Sub = MM_LOCATE;
                return false;
            }
            if (T.Level == Len) {
                if (!T.Skip) T.End = T.Start;
                L.Out->hits.push_back(T);
                L.Out->hitCount++;
                return Mm_Single_Done(L);
            }
            T.Level++;
            return false;
        }
        case MM_LOCATE:
            if (!Locate(L.Fmi, L.Cur, L.Right, L.Offset, Len, L.Cur.Level - 1, L.Locate_Other)) return Mm_Single_Done(L);
            L.Known_Pending = true;
            L.Sub = MM_LOCATED;
            return false;
        case MM_LOCATED: {
            if (Use_Edit) {
                Edit_Verify(L);
                return Mm_Single_Done(L);
            }
            Known_Located(L, L.Cur, L.Cur.Level - 1);
            SARange Hit = L.Cur;
            const int Done = Hit.Level - 1;
            if (L.Right) Record_Mismatches(Hit, true, L.Offset + Done, L.Offset + Len, L.Packed);
            else Record_Mismatches(Hit, false, L.Offset, L.Offset + Len - Done, L.Packed);
            if (Windows_Hold(Hit, L.W, L.Offset, L.Offset + Len)) {
                L.Out->hits.push_back(Hit);
                L.Out->hitCount++;
            }
            return Mm_Single_Done(L);
        }
        default:
            return true;
    }
}

// An index switch: the range of Seg of the read, with Seed's mismatches applied, in
// the other index (Right: revfmi, else fwfmi), for a seed found in one index and to be
// extended in the other. The string occurs (it is the seed's), so every range on the way
// is non-empty: Start alone is stepped from the lookup table (S' = C[c] + Occ(c, S) + 1,
// exact in that case) and End = Start + width - 1, the width being the same in both
// indexes. There is no located shortcut on the way: until the last base the range is
// wider than the seed's (shorter strings occur more often), so Start is not yet the
// seed's row, and without End it is not known when it becomes so.
inline void Mm_Start_Switch(Mm_Lane& L, const SARange& Seed, unsigned Seg, bool Right) {
    std::memcpy(L.Patched, L.All.data(), L.All.size());
    for (int i = 0; i < Seed.Mismatches; i++)  // one, or two for -n 4's 2|2 seeds
        L.Patched[Seed.Mismatch_Pos[i]] = static_cast<char>(Seed.Mismatch_Char >> 2 * i & 3);
    int Offset;
    const std::string_view S = Read_Segment_Of(L.All, Seg, Offset);
    L.Task = TASK_SWITCH;
    L.Right = Right;
    L.Fmi = Right ? revfmi : fwfmi;
    L.Tag = std::string_view(L.Patched + Offset, S.size());
    L.Patched_At = Offset;
    if (Use_Edit && (Seed.Edit_Type || Seed.Gap)) {  // the seed's genome string: the segment with its changes
        const int N = std::min<int>(Seed.Mismatches, MAX_MISMATCHES_BOUND);
        int m = 0;
        for (int i = Offset; i < Offset + static_cast<int>(S.size()); i++) {
            for (int k = 0; k < N; k++)  // deletions before i: walking right in record order
                if (Seed.Mismatch_Pos[k] == i && (Seed.Edit_Type >> 2 * k & 3) == EDIT_DEL_R)
                    L.Patched[MAXTAG / 2 + m++] = static_cast<char>(Seed.Mismatch_Char >> 2 * k & 3);
            for (int k = N - 1; k >= 0; k--)  // walking left, the last recorded is the furthest left
                if (Seed.Mismatch_Pos[k] == i && (Seed.Edit_Type >> 2 * k & 3) == EDIT_DEL_L)
                    L.Patched[MAXTAG / 2 + m++] = static_cast<char>(Seed.Mismatch_Char >> 2 * k & 3);
            char c = L.All[i];
            bool Keep = true;
            for (int k = 0; k < N; k++)
                if (Seed.Mismatch_Pos[k] == i) {
                    const unsigned Kind = Seed.Edit_Type >> 2 * k & 3;
                    if (Kind == EDIT_SUB) c = static_cast<char>(Seed.Mismatch_Char >> 2 * k & 3);
                    else if (Kind == EDIT_INS) Keep = false;
                }
            if (Keep) L.Patched[MAXTAG / 2 + m++] = c;
        }
        L.Tag = std::string_view(L.Patched + MAXTAG / 2, m);
        L.Patched_At = MAXTAG / 2;  // --edit: the seed's genome string
    }
    L.Offset = Offset;
    L.Width = Seed.Skip ? 1 : Seed.End - Seed.Start + 1;
    L.Seed_Start = Seed.Start;
    L.Seed_Other = Seed.Other_Start;
    L.Cur = Segment_Start(L.Tag, Right);
    L.Cur.Anchor = Right ? Offset : Offset + static_cast<int>(S.size());
    L.Cur.Mismatches = Seed.Mismatches;
    L.Cur.Mismatch_Char = Seed.Mismatch_Char;
    std::memcpy(L.Cur.Mismatch_Pos, Seed.Mismatch_Pos, sizeof L.Cur.Mismatch_Pos);
    L.Cur.Edit_Type = Seed.Edit_Type;
    L.Cur.Gap = Seed.Gap;
    L.Cur.Last_Op = 0;
    L.Switching = true;
    L.Found = false;
    L.Sub = MM_SWITCH;
}

// The range Mm_Start_Switch's walk ends at, at once: the seed's string in the other index
// starts at the seed's Other_Start, with the seed's width, and its own Other_Start is the
// seed's Start (bidirectional ranges, checked by -DBATMIS2_VERIFY against the walk).
// Anchor: where the seed's string starts in the read (Right: the new range grows right)
// or ends.
inline SARange Switched_Range(const SARange& Seed, int Anchor) {
    SARange R{};
    R.Anchor = Anchor;
    R.Start = Seed.Other_Start;
    R.End = R.Start + (Seed.Skip ? 1 : Seed.End - Seed.Start + 1) - 1;
    R.Other_Start = Seed.Start;
    R.Mismatches = Seed.Mismatches;
    R.Mismatch_Char = Seed.Mismatch_Char;
    std::memcpy(R.Mismatch_Pos, Seed.Mismatch_Pos, sizeof R.Mismatch_Pos);
    R.Edit_Type = Seed.Edit_Type;  // --edit: the seed's changes' kinds and gaps (the same string)
    R.Gap = Seed.Gap;
    R.Last_Op = 0;
    return R;
}

// One step of an index switch. Returns true when it has finished (Found, range in Cur).
inline bool Mm_Switch_Step(Mm_Lane& L) {
    SARange& T = L.Cur;
    const int Len = static_cast<int>(L.Tag.size());
    if (!T.Start) return true;
    if (T.Level > Len) {
        T.End = T.Start + L.Width - 1;
        T.Other_Start = L.Seed_Start;  // the same string, in the seed's index
#ifdef BATMIS2_VERIFY
        Verify_Other(L.Fmi, T.Start, T.End, T.Other_Start);
        if (T.Start != L.Seed_Other) {
            if (Other_Failed++ < 5) std::fprintf(stderr, "Verify_Other: switch walk ends at %lu, seed's Other_Start %lu\n", T.Start, L.Seed_Other);
        }
        Other_Checked++;
#endif
        L.Found = true;
        return true;
    }
    const unsigned c = Mm_Base(L, T.Level);
    T.Start = L.Fmi->cumulativeFreq[c] + fm_occ::Occ_One(L.Fmi, T.Start, c) + 1;
    T.Level++;
    return false;
}

// A segment of the lane's read and its offset in the read.
inline std::string_view Mm_Segment(const Mm_Lane& L, unsigned Seg, int& Offset) {
    return Read_Segment_Of(L.All, Seg, Offset);
}

// Hits the read has so far: its exact count plus its mismatch hits (RL_HITS), unless
// Skip is RL_HITS (an extension into RL_HITS counts that list itself); with two strands,
// the other strand's too.
inline unsigned long Mm_Used(const Mm_Lane& L, int Skip = -1) {
    unsigned long Used = L.ReadHits + (L.Res && Skip != static_cast<int>(RL_HITS) ? L.Res[RL_HITS].hitCount : 0);
    if (L.Two_Strands) Used += L.Other.ReadHits + (L.Other.Res ? L.Other.Res[RL_HITS].hitCount : 0);
    return Used;
}

// OP_CROSS: extends seed R (its mismatches kept) over the step's segment. Returns false
// if there is nothing to extend.
inline bool Mm_Cross_Extend(Mm_Lane& L, const Mm_Step& P, SARange R, unsigned MaxHits) {
    int Offset;
    const std::string_view Seg = Mm_Segment(L, P.Seg, Offset);
    R.Level = 1;
    R.Forbidden_Base = NO_BASE;
    const unsigned Budget = P.Limited && MaxHits ? MaxHits - Mm_Used(L, P.Out) : 0;
    if (P.Win)
        return Mm_Start_Window(L, P.Right, Seg, Offset, R, Window_Set(P.Win, static_cast<int>(L.All.size()), L.LH_Fail, L.RH_Fail),
                               &L.Res[P.Out], Budget);
    return Mm_Start_Extend(L, P.Right, Seg, Offset, R, P.Count, P.Right ? revfmi : fwfmi, &L.Res[P.Out], Budget);
}

// A failed exact search of LH or RH: the first Depth bases of the segment (in the search
// direction) do not occur, which bounds the 1|1 windows (Window_Set).
inline void Mm_Search_Failed(Mm_Lane& L, const Mm_Step& P, int Depth) {
    if (P.Seg == SEG_LH) L.LH_Fail = Depth;
    else if (P.Seg == SEG_RH) L.RH_Fail = static_cast<int>(L.All.size()) - Depth;
}

// OP_SEARCH_KEEP: L.Cur has matched the kept segment, its first Stop bases. Keeps it in
// the step's slot and starts the search of the rest of Seg.
inline void Mm_Keep_Rest(Mm_Lane& L, const Mm_Step& P, std::string_view Seg, int Offset, int Stop) {
    L.Stored[P.Stored - 1] = L.Cur;
    L.Stored_Valid[P.Stored - 1] = true;
    if (P.Seg == SEG_LH || P.Seg == SEG_RH)  // the half's outer quarter, for Same_Count
        L.Same_Count[L.Strand][(P.Seg == SEG_LH ? LQ_OUT : RQ_OUT) + 1] = Range_Count(L.Cur);
    L.Keeping = false;
    SARange R = L.Cur;
    const bool Located = Use_Ref && R.Skip;
    if (!Located) R.Level = Stop + 1;
    Mm_Start_Search(L, P.Right, Seg, Offset, R, P.Right ? revfmi : fwfmi);
    if (Located) {  // compare the rest with the genome
        L.Done = Stop;
        L.Sub = MM_LOCATED;
    }
}

// Runs the lane's program until it starts a task or ends (Done_Read). Called when a
// read starts and whenever its task finishes.
// --strata: the fewest changes among the read's hits so far, both strands (counts are whole,
// Use_Edit_Full); a large value when there are none.
int Edit_Best_Found(const Mm_Lane& L) {
    int Best = 1 << 20;
    auto Scan = [&](const ForwardResults* Res) {
        if (!Res) return;
        if (!Res[RL_EXACT].hits.empty()) Best = 0;
        for (const SARange& H : Res[RL_HITS].hits) Best = std::min(Best, static_cast<int>(H.Mismatches));
    };
    Scan(L.Res);
    if (L.Two_Strands) Scan(L.Other.Res);
    return Best;
}

// A new round has started (P.Round > L.Released_Round, Track_Rounds): --edit -m's held hits
// count, and --strata may stop the read. Returns false when the read is done. Out of line:
// Mm_Run's loop, which every step of every mode runs, keeps one test.
__attribute__((noinline)) bool Mm_Round_Started(Mm_Lane& L, const Mm_Step& P) {
    if (Edit_Settle) {  // the hits no unfound alignment can beat count: keys up to the least an
                        // alignment with P.Round changes has (its changes, or its cost)
        const int To_Key = std::min(Use_Score && Use_Cost_Stop ? Score_Least(P.Round) : static_cast<int>(P.Round), 255);
        for (int c = L.Released + 1; c <= To_Key; c++) {
            if (L.Res) L.Res[RL_HITS].hitCount += L.Later[L.Strand][c];
            if (L.Two_Strands && L.Other.Res) L.Other.Res[RL_HITS].hitCount += L.Later[1 - L.Strand][c];
            L.Later[0][c] = L.Later[1][c] = 0;
        }
        L.Released = std::max(L.Released, To_Key);
    }
    // --strata x: every alignment with fewer changes than this round has been found, so
    // once the round is past the best hit's changes plus x, nothing left is reported.
    if (Edit_Strata >= 0 && P.Round > Edit_Best_Found(L) + Edit_Strata) {
        L.Done_Read = true;
        return false;
    }
    L.Released_Round = P.Round;
    return true;
}

void Mm_Run(Mm_Lane& L, unsigned MaxHits) {
    for (;;) {
        const Mm_Step& P = L.Program[L.PC];
        Mm_Set_Strand(L, P.Strand);
        if (__builtin_expect(Track_Rounds && P.Round > L.Released_Round, 0) && !Mm_Round_Started(L, P)) return;
        int Offset;
        switch (P.Op) {
            case OP_SEARCH: {
                if (L.InTask) {  // the search has finished; Level is the failure depth if it failed
                    L.InTask = false;
                    if (!L.Found) Mm_Search_Failed(L, P, L.Cur.Level);
                    Mm_Half_Done(L, P);
                    Mm_Quarter_Done(L, P);
                    Walk_Done(L);
                    L.PC++;
                    continue;
                }
                Walk_Reset(L, P);
                L.Same_Hit = 0;
                const unsigned long Same = Same_Target_Of(L, P);
#ifdef BATMAN_BATCH_STATS
                L.Same_By_Quarter = Same && P.Half && Same != L.Same_Count[L.Strand][P.Half - 1];
                L.Same_By_Exact = Same && !P.Half;
#endif
                if (P.Win && !Use_Edit && !Windows_Possible(Window_Set(P.Win, static_cast<int>(L.All.size()), L.LH_Fail, L.RH_Fail))) {
#ifdef BATMAN_BATCH_STATS
                    Batch_Stats.Skipped[L.PC]++;
#endif
                    L.Found = false;  // the case has no hits: skip the search and its extension
                    L.PC++;
                    continue;
                }
                // A seed served, or from the lookup table, as rare as the half: no hit (Same_Count).
                auto Same_Served = [&]() {
                    Mm_Quarter_Done(L, P);
                    if (!Same || !L.Found || Range_Count(L.Cur) != Same) return;
                    L.Found = false;
                    L.Same_Hit = Same;
#ifdef BATMAN_BATCH_STATS
                    Batch_Stats.Quarter_Served += L.Same_By_Quarter;
                    Batch_Stats.Exact_Seed += L.Same_By_Exact;
                    Batch_Stats.Same_Served++;
#endif
                };
                if (P.Stored && L.Stored_Valid[P.Stored - 1]) {
                    L.Cur = L.Stored[P.Stored - 1];
                    L.Found = true;
                    Same_Served();
                    L.PC++;
                    continue;
                }
                if (P.Walk_Use) {  // served from a shared walk, if it settled this search
                    const unsigned Slot = P.Walk_Use - 1;
                    const unsigned char St = L.Walk_St[L.Strand][Slot];
                    if (St == WALK_FOUND || St == WALK_FAILED) {
                        L.Found = St == WALK_FOUND;
                        if (L.Found) L.Cur = L.Walk_Saved[L.Strand][Slot];
                        else L.Cur.Start = 0;
                        Same_Served();
                        L.PC++;
                        continue;
                    }
                }
                const std::string_view Seg = Mm_Segment(L, P.Seg, Offset);
                SARange R = Segment_Start(Seg, P.Right);
                R.Anchor = P.Right ? Offset : Offset + static_cast<int>(Seg.size());  // also for a range taken whole
                if (R.Level > static_cast<int>(Seg.size()) || !R.Start) {  // no longer than the key, or no match
                    L.Cur = R;
                    L.Found = R.Start != 0;
                    if (!L.Found) Mm_Search_Failed(L, P, R.Level - 1);
                    Mm_Half_Done(L, P);
                    Same_Served();
                    L.PC++;
                    continue;
                }
                if (Same && Range_Count(R) == Same) {  // already as rare at the lookup's depth
                    L.Cur = R;
                    L.Found = true;
                    Same_Served();
                    L.PC++;
                    continue;
                }
                Mm_Start_Search(L, P.Right, Seg, Offset, R, P.Right ? revfmi : fwfmi);
                L.Same_Target = Same;
                Walk_Arm(L, P, R.Level);
                L.InTask = true;
                return;
            }
            case OP_SEARCH_KEEP: {
                const std::string_view Seg = Mm_Segment(L, P.Seg, Offset);
                int Part_Offset;
                const std::string_view Part = Mm_Segment(L, P.Seg2, Part_Offset);
                const int Stop = static_cast<int>(Part.size());
                ActiveBWT* Fmi = P.Right ? revfmi : fwfmi;
                if (L.InTask) {
                    L.InTask = false;
                    if (L.Keeping && L.Found) {  // the kept segment matched: keep it, search the rest
                        Mm_Keep_Rest(L, P, Seg, Offset, Stop);
                        L.InTask = true;
                        return;
                    }
                    if (!L.Found) Mm_Search_Failed(L, P, L.Cur.Level);
                    Mm_Half_Done(L, P);
                    Walk_Done(L);
                    L.PC++;
                    continue;
                }
                L.Stored_Valid[P.Stored - 1] = false;
                Walk_Reset(L, P);
                SARange R = Segment_Start(Seg, P.Right);
                R.Anchor = P.Right ? Offset : Offset + static_cast<int>(Seg.size());  // also kept as is (Mm_Keep_Rest)
                if (R.Level > static_cast<int>(Seg.size()) || !R.Start) {  // as OP_SEARCH
                    L.Cur = R;
                    L.Found = R.Start != 0;
                    if (!L.Found) Mm_Search_Failed(L, P, R.Level - 1);
                    Mm_Half_Done(L, P);
                    L.PC++;
                    continue;
                }
                L.InTask = true;
                Walk_Arm(L, P, R.Level);
                if (R.Level - 1 > Stop) {  // the lookup table covers the kept segment: a plain search
                    L.Keeping = false;
                    Mm_Start_Search(L, P.Right, Seg, Offset, R, Fmi);
                } else if (R.Level - 1 == Stop) {
                    L.Cur = R;
                    Mm_Keep_Rest(L, P, Seg, Offset, Stop);
                } else {
                    L.Keeping = true;
                    Mm_Start_Search(L, P.Right, Part, Part_Offset, R, Fmi);
                }
                return;
            }
            case OP_EXTEND: {
                if (L.InTask) {
                    L.InTask = false;
                    L.PC++;
                    continue;
                }
                if (!L.Found || !L.Cur.Start || (P.Limited && MaxHits && Mm_Used(L) >= MaxHits) ||
                    (L.Exact_Count[L.Strand] && Mm_Exact_Only(L, P))) {
                    L.PC++;  // nothing to extend, or no hits left to find (a budget of 0 is no limit)
                    continue;
                }
                SARange R = L.Cur;
                R.Level = 1;
                R.Mismatches = 0;
                R.Mismatch_Char = 0;
                R.Edit_Type = 0;
                R.Gap = 0;
                R.Last_Op = 0;
                const std::string_view Seg = Mm_Segment(L, P.Seg, Offset);
                const unsigned Budget = P.Limited && MaxHits ? MaxHits - Mm_Used(L, P.Out) : 0;
                const bool Started =
                    P.Win ? Mm_Start_Window(L, P.Right, Seg, Offset, R, Window_Set(P.Win, static_cast<int>(L.All.size()), L.LH_Fail, L.RH_Fail),
                                            &L.Res[P.Out], Budget)
                          : Mm_Start_Extend(L, P.Right, Seg, Offset, R, P.Count, P.Right ? revfmi : fwfmi, &L.Res[P.Out], Budget);
                if (Started) {
                    L.InTask = true;
                    return;
                }
                L.PC++;
                continue;
            }
            case OP_COUNT_EXACT:
                L.ReadHits = 0;
                for (const SARange& hit : L.Res[P.From].hits) {
                    unsigned long hitCount = hit.Skip ? 1UL : (hit.End >= hit.Start ? (hit.End - hit.Start + 1UL) : 0UL);
                    if (MaxHits > 0 && hitCount > MaxHits) hitCount = MaxHits;
                    L.ReadHits += hitCount;
                }
                L.Exact_Count[L.Strand] = 0;
                for (const SARange& hit : L.Res[P.From].hits) L.Exact_Count[L.Strand] += Range_Count(hit);
                L.PC++;
                continue;
            case OP_RESUME: {
                L.InTask = false;
                const std::vector<SARange>& Deferred = L.Res[P.From].mismatches;
                const std::string_view Seg = Mm_Segment(L, P.Seg, Offset);
                while (L.Resume < Deferred.size()) {
                    if (MaxHits && Mm_Used(L) >= MaxHits) break;
                    const SARange Parent = Deferred[L.Resume++];
                    const unsigned Budget = P.Limited && MaxHits ? MaxHits - Mm_Used(L, P.Out) : 0;
                    if (Mm_Start_Extend(L, P.Right, Seg, Offset, Parent, P.Count, P.Right ? revfmi : fwfmi,
                                        &L.Res[P.Out], Budget)) {
                        L.InTask = true;
                        return;
                    }
                }
                L.Resume = 0;
                L.PC++;
                continue;
            }
            case OP_CROSS: {
                const std::vector<SARange>& Seeds = L.Res[P.From].hits;
                if (L.InTask) {
                    L.InTask = false;
                    if (L.Task == TASK_SWITCH) {  // the seed's switch has finished
                        L.Switching = false;
                        if (L.Found && Mm_Cross_Extend(L, P, L.Cur, MaxHits)) {
                            L.InTask = true;
                            return;
                        }
                    }
                }
                while (L.Resume < Seeds.size()) {
                    if (MaxHits && Mm_Used(L) >= MaxHits) {
                        L.Done_Read = true;
                        return;
                    }
                    const SARange& Seed = Seeds[L.Resume++];
                    if (P.Switch && !(Use_Ref && Seed.Skip)) {
                        if (!Switch_Walk) {  // the switched range at once, then the crossing
                            int Off;
                            const std::string_view S2 = Read_Segment_Of(L.All, P.Seg2, Off);
                            const int Anchor = P.Right ? Off : Off + static_cast<int>(S2.size());
                            if (Mm_Cross_Extend(L, P, Switched_Range(Seed, Anchor), MaxHits)) {
                                L.InTask = true;
                                return;
                            }
                            continue;
                        }
                        Mm_Start_Switch(L, Seed, P.Seg2, P.Right);
                        L.InTask = true;
                        return;
                    }
                    if (Mm_Cross_Extend(L, P, Seed, MaxHits)) {
                        L.InTask = true;
                        return;
                    }
                }
                L.Resume = 0;
                L.PC++;
                continue;
            }
            case OP_END_STAGE:
                End_Stage(L.Res, L.Tagged, P.Count, P.Out);
                L.PC++;
                continue;
            case OP_STOP_IF_MAXHITS:
                if (MaxHits && Mm_Used(L) >= MaxHits) {
                    L.Done_Read = true;
                    return;
                }
                L.PC++;
                continue;
            case OP_END:
                L.Done_Read = true;
                return;
        }
    }
}

PREFETCH_ONLY void Mm_Prefetch(const Mm_Lane& L) {
    const SARange* T = &L.Cur;
    switch (L.Sub) {
        case MM_POP:
            if (L.Stack.empty()) return;
            T = &L.Stack.back();
            if (Use_Ref && T->Skip) {
                __builtin_prefetch(Pac.data() + (T->Pos + L.Offset) / 4);
                return;
            }
            [[fallthrough]];
        case MM_WIDE:
            Prefetch_Row(L.Fmi, T->Start);
            if (!T->Skip && T->End != T->Start) Prefetch_Row(L.Fmi, T->End + 1);
            return;
        case MM_SINGLE:
            Prefetch_Row(L.Fmi, T->Start);
            return;
        case MM_LOCATE:
            if (L.Locate_Other) __builtin_prefetch((L.Right ? fwfmi : revfmi)->saValue + Sample_Index(T->Other_Start));
            else __builtin_prefetch(L.Fmi->saValue + Sample_Index(T->Start));
            return;
        case MM_LOCATED:
            __builtin_prefetch(Pac.data() + (T->Pos + L.Offset) / 4);
            __builtin_prefetch(Pac.data() + (T->Pos + L.Offset + L.Tag.size()) / 4);
            return;
        case MM_SWITCH:
            Prefetch_Row(L.Fmi, T->Start);
            return;
    }
}

// One step of the lane's task. Returns true when the task has finished.
inline bool Mm_Step_Task(Mm_Lane& L) {
    switch (L.Task) {
        case TASK_SEARCH: return Mm_Search_Step(L);
        case TASK_EXTEND: return Mm_Extend_Step(L);
        case TASK_WINDOW: return Mm_Window_Step(L);
        default: return Mm_Switch_Step(L);
    }
}

// Runs Program on Count reads of Len bases (codes, back to back), B at a time.
// -n 0 (Program_Of(0)): Ranges[i] / Found[i] as Search_Right from Start_Range.
// -n 1 to 5 (Program_Of(k)): Res[MM_LISTS * i ...] get read i's result lists
// (Result_List), ReadHits[i] its exact hit count.
// With Two_Strands (a Zig_Zag program), Reads holds 2 * Count reads, read Count + i the
// reverse complement of read i, and one lane searches both (Mm_Strand); Res and ReadHits
// are indexed by read as before. Only reads [First, Last) are searched (Batch_Chooser).
// With Out (mapping, Run_Batched), read i keeps only what output reads, Out[2 * i + k] for
// RL_EXACT and RL_HITS, as Out_Hit, and Res is not written (it may be empty).
void Batch_Search(const char* Reads, unsigned Count, int Len, unsigned B, unsigned MaxHits, const Mm_Step* Program,
                  std::vector<ForwardResults>* Res, std::vector<unsigned long>* ReadHits, std::vector<SARange>* Ranges,
                  std::vector<unsigned char>* Found, bool Two_Strands = false, unsigned First = 0,
                  unsigned Last = ~0U, std::vector<Out_List>* Out = nullptr) {
    static thread_local Mm_Lane Lanes[MAX_BATCH];
    unsigned Active = 0, Next = First;
    Last = std::min(Last, Count);
    auto Finish_Strand = [&](Mm_Lane& L) {
        if (L.Res) {  // a read stopped inside a stage (OP_CROSS at MaxHits): tag its last hits
            for (const Mm_Step* P = Program + L.PC; P->Op != OP_END; P++)
                if (P->Op == OP_END_STAGE && P->Strand == L.Strand) {
                    Tag_Hits(L.Res, L.Tagged, P->Count);
                    break;
                }
            // The read's lists from the lane's (copied: the read keeps only what it needs).
            if (Out) {
                Out_List* Slot = &(*Out)[2 * static_cast<std::size_t>(L.Index)];
                for (unsigned k = 0; k < 2; k++) {
                    std::vector<Out_Hit>& To = Slot[k].hits;
                    To.clear();
                    To.reserve(L.Res[k].hits.size());
                    for (const SARange& h : L.Res[k].hits) To.push_back(To_Out_Hit(h));
                }
            } else {
                ForwardResults* Slot = &(*Res)[RL_LISTS * static_cast<std::size_t>(L.Index)];
                for (unsigned k = 0; k < RL_LISTS; k++) Slot[k] = L.Res[k];
            }
        }
        if (ReadHits) (*ReadHits)[L.Index] = L.ReadHits;
        if (Ranges) {
            (*Ranges)[L.Index] = L.Cur;
            (*Found)[L.Index] = L.Found;
        }
    };
    auto Finish = [&](Mm_Lane& L) {
        Finish_Strand(L);
        if (!L.Two_Strands) return;
        Mm_Set_Strand(L, 1 - L.Strand);
        Finish_Strand(L);
    };
    // Starts a strand: read I's lists, packed read and search state (the active fields).
    auto Start_Strand = [&](Mm_Lane& L, unsigned I, unsigned Strand) {
        L.All = std::string_view(Reads + static_cast<std::size_t>(I) * Len, Len);
        L.Index = I;
        L.Res = Res || Out ? &L.Local[Strand * RL_LISTS] : nullptr;
        L.Tagged = 0;
        if (L.Res)
            for (unsigned k = 0; k < MM_LISTS; k++) {  // a read's worth (Return_Pooled's cap)
                Trim_Ranges(L.Res[k].hits);
                Trim_Ranges(L.Res[k].mismatches);
                L.Res[k].hitCount = 0;
            }
        L.ReadHits = 0;
        L.LH_Fail = Len;
        L.RH_Fail = 0;
        L.Stored_Valid[0] = L.Stored_Valid[1] = false;
        if (Use_Ref) Pack_Read(L.All, L.Packed);
    };
    auto Fill = [&](Mm_Lane& L) {
        while (Next < Last) {
            const unsigned I = Next++;
            if (!L.Known) L.Known = std::make_unique<Known_Table>();
            L.Known->N[0] = L.Known->N[1] = 0;
            L.Known_Here = 0;
            L.Known_Pending = false;
            L.Two_Strands = false;
            L.Strand = 0;
            if (Two_Strands) {  // the reverse complement first, then swapped out
                Start_Strand(L, Count + I, 1);
                L.Two_Strands = true;
                L.Strand = 1;
                Mm_Set_Strand(L, 0);
            }
            Start_Strand(L, I, 0);
            L.Program = Program;
            L.PC = 0;
            L.InTask = L.Done_Read = false;
            L.Resume = 0;
            L.Switching = false;
            L.Found = false;
            L.Ck_N = L.Ck_I = 0;
            L.Ck_Next = 0;
            std::memset(L.Walk_St, 0, sizeof L.Walk_St);
            std::memset(L.Same_Count, 0, sizeof L.Same_Count);
            L.Exact_Count[0] = L.Exact_Count[1] = 0;
            L.Released = 0;  // read by Mm_Run whenever Edit_Settle or --strata
            L.Released_Round = 0;
            if (Edit_Settle) std::memset(L.Later, 0, sizeof L.Later);  // 2 KB a read: only when used
            if (Use_Edit) {  // --edit's per-read state
                L.Edit_Seen[0].clear();
                L.Edit_Seen[1].clear();
                if (++L.Fail_Gen == 0) {  // wrapped: stale entries would look current
                    for (auto& F : L.Edit_Fails) F.Gen = 0;
                    L.Fail_Gen = 1;
                }
                L.Fail_N = 0;
                L.Edit_PC = -1;
            }
            Mm_Run(L, MaxHits);
            if (!L.Done_Read) return true;
            Finish(L);
        }
        return false;
    };
    for (unsigned i = 0; i < B && Fill(Lanes[Active]); i++) Active++;
    while (Active) {
#ifdef BATMAN_BATCH_STATS
        Batch_Stats.Rounds++;
        Batch_Stats.Lane_Rounds += Active;
        Batch_Stats.Lanes = B;
        Batch_Stats.Drain_Rounds += Active < B;
#endif
        for (unsigned i = 0; i < Active; i++) Mm_Prefetch(Lanes[i]);
        for (unsigned i = 0; i < Active;) {
            Mm_Lane& L = Lanes[i];
#ifdef BATMAN_BATCH_STATS
            Batch_Stats.Steps[L.PC][L.Task][L.Sub]++;
#endif
            if (Mm_Step_Task(L)) Mm_Run(L, MaxHits);
            if (!L.Done_Read) {
                i++;
                continue;
            }
            Finish(L);
            if (Fill(L)) {
                i++;
                continue;
            }
            std::swap(L, Lanes[--Active]);  // no reads left: close the gap (keeps the stacks' memory)
            if (L.Switching) L.Tag = std::string_view(L.Patched + L.Patched_At, L.Tag.size());  // the moved lane's own copy
            {   // pointers into the moved lane's lists: onto its new place
                ForwardResults* Old = Lanes[Active].Local;
                auto Rebase = [&](ForwardResults*& P) { if (P >= Old && P < Old + 2 * RL_LISTS) P = L.Local + (P - Old); };
                Rebase(L.Res); Rebase(L.Other.Res); Rebase(L.Out);
            }
        }
    }
}

void Batch_Exact(const char* Reads, unsigned Count, int Len, unsigned B, std::vector<SARange>& Ranges,
                 std::vector<unsigned char>& Found) {
    Batch_Search(Reads, Count, Len, B, 0, Program_Of(0), nullptr, nullptr, &Ranges, &Found);
}

void Batch_One_Mismatch(const char* Reads, unsigned Count, int Len, unsigned B, unsigned MaxHits,
                        std::vector<ForwardResults>& Res, std::vector<unsigned long>& ReadHits) {
    Batch_Search(Reads, Count, Len, B, MaxHits, Program_Of(1), &Res, &ReadHits, nullptr, nullptr);
}

void Batch_Two_Mismatch(const char* Reads, unsigned Count, int Len, unsigned B, unsigned MaxHits,
                        std::vector<ForwardResults>& Res, std::vector<unsigned long>& ReadHits) {
    Batch_Search(Reads, Count, Len, B, MaxHits, Program_Of(2), &Res, &ReadHits, nullptr, nullptr);
}

void Batch_Three_Mismatch(const char* Reads, unsigned Count, int Len, unsigned B, unsigned MaxHits,
                          std::vector<ForwardResults>& Res, std::vector<unsigned long>& ReadHits) {
    Batch_Search(Reads, Count, Len, B, MaxHits, Program_Of(3), &Res, &ReadHits, nullptr, nullptr);
}

void Batch_Four_Mismatch(const char* Reads, unsigned Count, int Len, unsigned B, unsigned MaxHits,
                         std::vector<ForwardResults>& Res, std::vector<unsigned long>& ReadHits) {
    Batch_Search(Reads, Count, Len, B, MaxHits, Program_Of(4), &Res, &ReadHits, nullptr, nullptr);
}

void Batch_Five_Mismatch(const char* Reads, unsigned Count, int Len, unsigned B, unsigned MaxHits,
                         std::vector<ForwardResults>& Res, std::vector<unsigned long>& ReadHits) {
    Batch_Search(Reads, Count, Len, B, MaxHits, Program_Of(5), &Res, &ReadHits, nullptr, nullptr);
}

// The two-strand (zig-zag) form of a one-strand program, for Batch_Search with
// Two_Strands. P is cut into groups at each OP_STOP_IF_MAXHITS, and after OP_COUNT_EXACT
// so that the exact hits are a group of their own. Each group runs on the read, then on
// its reverse complement, with a MaxHits stop after each. Each strand's stages keep their
// order, and a group holds one mismatch count (the first: exact hits, never budget-
// limited), so the hits found are still the best: a strand stops only once the hits
// reach MaxHits with nothing better left in either strand, and the reverse complement's
// half of a group could only tie (ties: the read's strand first).
std::vector<Mm_Step> Zig_Zag(const Mm_Step* P) {
    std::vector<Mm_Step> Out, Group;
    auto Flush = [&] {
        if (Group.empty()) return;
        for (unsigned char Strand : {0, 1}) {
            for (Mm_Step Step : Group) {
                Step.Strand = Strand;
                Out.push_back(Step);
            }
            Out.push_back({OP_STOP_IF_MAXHITS, false, 0, 0, 0, 0, false, false});
            Out.back().Round = Group.back().Round;
        }
        Group.clear();
    };
    for (; P->Op != OP_END; P++) {
        if (P->Op == OP_STOP_IF_MAXHITS) {
            Flush();
            continue;
        }
        Group.push_back(*P);
        if (P->Op == OP_COUNT_EXACT) Flush();
    }
    Flush();
    Out.push_back({OP_END, false, 0, 0, 0, 0, false, false});
    if (Out.size() > MM_PROGRAM_MAX) {
        std::fprintf(stderr, "zig-zag program too long (%zu steps)\n", Out.size());
        std::exit(1);
    }
    return Out;
}

// -n 1 to 7 on both strands of each read (Zig_Zag): Reads holds 2 * Count reads, read
// Count + i the reverse complement of read i; Res and ReadHits are indexed the same way.
// The zig-zag program of -n K (1 to MAX_MISMATCH_SEARCH).
const Mm_Step* Zig_Zag_Program(int K) {
    static const std::vector<std::vector<Mm_Step>> Programs = [] {
        std::vector<std::vector<Mm_Step>> P;
        for (int k = 1; k <= MAX_MISMATCH_SEARCH; k++) P.push_back(Zig_Zag(Program_Of(k)));
        return P;
    }();
    return Programs[K - 1].data();
}

void Batch_Both_Strands(const char* Reads, unsigned Count, int Len, unsigned B, unsigned MaxHits, int MaxMismatches,
                        std::vector<ForwardResults>& Res, std::vector<unsigned long>& ReadHits) {
    Batch_Search(Reads, Count, Len, B, MaxHits, Zig_Zag_Program(MaxMismatches), &Res, &ReadHits, nullptr, nullptr, true);
}

// --batch auto: the lane count chosen on the fly, and a profile of the candidates printed
// at the end (Auto_Profile). The best count depends on the machine (how many cache misses
// a core keeps in flight), the index and the reads, while the output does not depend on
// it. With working prefetches the time is flat from about 8 lanes up
// (benchmark/prefetch_fix.md), so a fixed count is the default (DEFAULT_BATCH, or
// $BATMIS_BATCH) and this is for checking that default on a new machine or workload.
// The first chunks try the candidates, one chunk each,
// in rounds of alternating order (cancelling a drift such as caches warming up); each
// chunk's first reads only warm up, so that its time is the candidate's steady state
// (switching the lane count every few hundred reads favours many lanes). The candidate
// with the lowest median search time per read is kept for the rest of the run, or,
// within 3% of it, the one with the fewest lanes. With threads (-t), each thread has its
// own chooser, timed while the others run: they share the cores' and the memory's
// capacity for misses in flight, and a thread may run on a P- or an E-core.
struct Batch_Chooser {
    static constexpr unsigned Candidates[] = {4, 8, 16};
    static constexpr unsigned N = sizeof Candidates / sizeof Candidates[0];
    static constexpr unsigned Warm_Up = 256, Rounds = 3;
    unsigned Chosen = 0;  // 0: still trying
    unsigned Trials = 0;
    std::vector<double> Seconds[N];  // per read, one per trial block

    // Searches a block's reads [First, Last) (one thread's chunk) with
    // Search_Range(First, Last, Lanes).
    template <class Search>
    void Run(unsigned First, unsigned Last, Search&& Search_Range) {
        if (Chosen) {
            Search_Range(First, Last, Chosen);
            return;
        }
        const unsigned Round = Trials / N, C = Round % 2 ? N - 1 - Trials % N : Trials % N;
        if (Last - First < 2 * Warm_Up) {  // a short (last) chunk: too noisy to count
            Search_Range(First, Last, Candidates[C]);
            return;
        }
        Search_Range(First, First + Warm_Up, Candidates[C]);
        const auto Start = std::chrono::steady_clock::now();
        Search_Range(First + Warm_Up, Last, Candidates[C]);
        Seconds[C].push_back(std::chrono::duration<double>(std::chrono::steady_clock::now() - Start).count() /
                             (Last - First - Warm_Up));
        if (++Trials == N * Rounds) Choose();
    }

    // Each candidate's median seconds per read over its trial chunks so far; false if
    // one has none yet.
    bool Medians(double Median[N]) const {
        for (unsigned c = 0; c < N; c++) {
            std::vector<double> S = Seconds[c];
            if (S.empty()) return false;
            std::nth_element(S.begin(), S.begin() + S.size() / 2, S.end());
            Median[c] = S[S.size() / 2];
        }
        return true;
    }

    void Choose() {
        double Median[N], Best = 0;
        Medians(Median);
        for (unsigned c = 0; c < N; c++)
            if (!c || Median[c] < Best) Best = Median[c];
        for (unsigned c = 0; c < N && !Chosen; c++)
            if (Median[c] <= Best * 1.03) Chosen = Candidates[c];
        Report = "batch=auto:" + std::to_string(Chosen) + " (ns/read";
        for (unsigned c = 0; c < N; c++)
            Report += " " + std::to_string(Candidates[c]) + ":" + std::to_string(static_cast<long>(Median[c] * 1e9));
        Report += ")";
    }

    // For --timing; "batch=auto:-" if the input ended before the trial did.
    std::string Report = "batch=auto:-";
};

constexpr unsigned DEFAULT_BATCH = 16;  // --batch, when neither it nor $BATMIS_BATCH is given

// --batch auto's profile, one line for stderr: each candidate's search time per read (with
// threads, the median over the threads that timed it), what was chosen, and how far the
// default lane count is from the fastest candidate. A few runs of it on a machine show
// whether the default suits it; if not, set --batch or $BATMIS_BATCH.
std::string Auto_Profile(const std::vector<Batch_Chooser>& Choosers) {
    constexpr unsigned N = Batch_Chooser::N;
    std::vector<double> Times[N];
    unsigned Chose[N] = {}, Finished = 0;
    for (const Batch_Chooser& C : Choosers) {
        double Median[N];
        if (C.Medians(Median))
            for (unsigned c = 0; c < N; c++) Times[c].push_back(Median[c]);
        for (unsigned c = 0; c < N; c++) Chose[c] += C.Chosen == Batch_Chooser::Candidates[c];
        Finished += C.Chosen != 0;
    }
    const unsigned Threads = static_cast<unsigned>(Choosers.size());
    const unsigned long Needed = static_cast<unsigned long>(N) * Batch_Chooser::Rounds;
    std::string Out = "batch auto: ";
    if (Times[0].empty())
        return Out + "too few reads to time the candidates (the trial takes " + std::to_string(Needed) +
               " chunks per thread)";
    double Typical[N];
    unsigned Fastest = 0, Default = N;
    Out += "ns/read";
    for (unsigned c = 0; c < N; c++) {
        std::nth_element(Times[c].begin(), Times[c].begin() + Times[c].size() / 2, Times[c].end());
        Typical[c] = Times[c][Times[c].size() / 2];
        if (Typical[c] < Typical[Fastest]) Fastest = c;
        if (Batch_Chooser::Candidates[c] == DEFAULT_BATCH) Default = c;
        Out += " " + std::to_string(Batch_Chooser::Candidates[c]) + ":" + std::to_string(static_cast<long>(Typical[c] * 1e9));
    }
    if (Threads == 1) {
        Out += Finished ? "; chosen " + std::to_string(Choosers[0].Chosen) : std::string("; trial unfinished");
    } else {
        Out += "; chosen";
        for (unsigned c = 0; c < N; c++) Out += " " + std::to_string(Batch_Chooser::Candidates[c]) + ":" + std::to_string(Chose[c]);
        Out += " threads";
        if (Finished < Threads) Out += " (" + std::to_string(Threads - Finished) + " did not finish the trial)";
    }
    if (Default < N) {
        char Text[96];
        std::snprintf(Text, sizeof Text, "; default %u is %+.1f%% against the fastest (%u)", DEFAULT_BATCH,
                      (Typical[Default] / Typical[Fastest] - 1) * 100, Batch_Chooser::Candidates[Fastest]);
        Out += Text;
    }
    return Out;
}

// "\t<dir>\t<start>\t<end>" for an SA range, or "\tP\t<pos>\t<pos>" for a located hit.
std::string Hit_Text(const Out_Hit& hit, const char* dir) {
    if (Use_Ref && hit.Skip) {
        const std::string pos = std::to_string(hit.Pos());
        return "\tP\t" + pos + "\t" + pos;
    }
    return std::string("\t") + dir + "\t" + std::to_string(hit.Start) + "\t" + std::to_string(hit.Last());
}

// The reads file, plain or gzip-compressed (zlib reads either; "-" is stdin), line by
// line. With Inflate_Ahead, a thread of its own reads and inflates the file into a ring
// of buffers while Get_Line splits the lines of the one before; otherwise Get_Line reads
// each buffer itself.
class Read_File {
public:
    explicit Read_File(const std::string& Path)
        : File(Path == "-" ? gzdopen(fileno(stdin), "rb") : gzopen(Path.c_str(), "rb")) {
        if (File) gzbuffer(File, 1 << 20);
        for (Chunk& C : Ring) C.Data.resize(1 << 20);
    }
    ~Read_File() {
        {
            std::lock_guard<std::mutex> Lock(Mutex);
            Stop = true;
        }
        Changed.notify_all();
        if (Inflater.joinable()) Inflater.join();
        if (File) gzclose(File);
    }
    Read_File(const Read_File&) = delete;
    Read_File& operator=(const Read_File&) = delete;

    bool Is_Open() const { return File != nullptr; }
    // A read error or corrupt compressed data ended the input early.
    bool Failed() const { return Error; }

    // Starts the inflate thread; call before the first Get_Line.
    void Inflate_Ahead() {
        if (File && !Inflater.joinable()) Inflater = std::thread([this] { Inflate(); });
    }

    // The next line, without its '\n' (as std::getline); false at the end.
    bool Get_Line(std::string& Line) {
        if (Has_Pending) {
            Line.swap(Pending);
            Has_Pending = false;
            return true;
        }
        Line.clear();
        for (;;) {
            if (Pos == End && !Fill()) return !Line.empty();
            const char* Start = Data + Pos;
            const char* Newline = static_cast<const char*>(std::memchr(Start, '\n', End - Pos));
            if (Newline) {
                Line.append(Start, Newline);
                Pos += Newline - Start + 1;
                return true;
            }
            Line.append(Start, End - Pos);
            Pos = End;
        }
    }
    // Line is returned again by the next Get_Line.
    void Unget_Line(std::string& Line) {
        Pending.swap(Line);
        Has_Pending = true;
    }

private:
    struct Chunk {
        std::vector<char> Data;
        std::size_t Size = 0;  // 0: the end of the input
        bool Error = false;
    };
    static constexpr unsigned RING = 4;

    // Reads the next buffer into C; false at the end or on an error (C.Error).
    bool Read(Chunk& C) {
        const int N = gzread(File, C.Data.data(), static_cast<unsigned>(C.Data.size()));
        int Status = Z_OK;
        if (N <= 0) gzerror(File, &Status);  // Z_BUF_ERROR: the compressed data ended early
        C.Error = N < 0 || Status != Z_OK;
        C.Size = N > 0 ? static_cast<std::size_t>(N) : 0;
        return C.Size > 0;
    }

    // The inflate thread: chunk I goes to Ring[I % RING] once chunk I - RING is released.
    void Inflate() {
        for (unsigned long I = 0;; I++) {
            {
                std::unique_lock<std::mutex> Lock(Mutex);
                Changed.wait(Lock, [&] { return Stop || I < Released + RING; });
                if (Stop) return;
            }
            const bool More = Read(Ring[I % RING]);
            std::lock_guard<std::mutex> Lock(Mutex);
            Produced++;
            Changed.notify_all();
            if (!More) return;
        }
    }

    // The next buffer of the file into Data[0, End); false at the end.
    bool Fill() {
        Pos = End = 0;
        if (!File || Ended) return false;
        Chunk* C = &Ring[0];
        if (Inflater.joinable()) {
            std::unique_lock<std::mutex> Lock(Mutex);
            if (Holding) Released++;  // the chunk used up
            Holding = true;
            Changed.notify_all();
            Changed.wait(Lock, [&] { return Produced > Released; });
            C = &Ring[Released % RING];
        } else {
            Read(*C);
        }
        Data = C->Data.data();
        End = C->Size;
        if (!End) {
            Ended = true;
            Error = C->Error;
        }
        return End > 0;
    }

    gzFile File;
    Chunk Ring[RING];
    const char* Data = nullptr;
    std::size_t Pos = 0, End = 0;
    std::string Pending;
    bool Has_Pending = false, Error = false, Ended = false;
    // The inflate thread's hand-over: chunks inflated, and released by Fill.
    std::thread Inflater;
    std::mutex Mutex;
    std::condition_variable Changed;
    unsigned long Produced = 0, Released = 0;
    bool Holding = false, Stop = false;
};

// The next FASTA or FASTQ record; with qual, also its quality line (empty for FASTA).
bool ReadNextRecord(Read_File& in, std::string& id, std::string& seq, std::string* qual = nullptr) {
    std::string line;
    while (in.Get_Line(line)) {
        if (line.empty()) {
            continue;
        }

        if (line[0] == '@') {
            id = line.substr(1);
            if (!in.Get_Line(seq)) {
                return false;
            }
            if (!in.Get_Line(line)) {
                return false;
            }
            if (!in.Get_Line(qual ? *qual : line)) {
                return false;
            }
            return true;
        }

        if (line[0] == '>') {
            id = line.substr(1);
            seq.clear();
            if (qual) qual->clear();
            while (in.Get_Line(line)) {
                if (!line.empty() && (line[0] == '>' || line[0] == '@')) {
                    in.Unget_Line(line);
                    break;
                }
                seq += line;
            }
            return !seq.empty();
        }
    }
    return false;
}

void BuildIndexPaths(const std::string& genomePrefix, std::string& revBwt, std::string& revOcc,
                     std::string& fwBwt, std::string& fwOcc, std::string* revSa = nullptr, std::string* fwSa = nullptr) {
    std::size_t slash = genomePrefix.find_last_of('/');
    std::string dir;
    std::string base;

    if (slash == std::string::npos) {
        dir = "";
        base = genomePrefix;
    } else {
        dir = genomePrefix.substr(0, slash + 1);
        base = genomePrefix.substr(slash + 1);
    }

    revBwt = dir + "rev" + base + ".bwt";
    revOcc = dir + "rev" + base + ".fmv";
    fwBwt = genomePrefix + ".bwt";
    fwOcc = genomePrefix + ".fmv";
    if (revSa) *revSa = dir + "rev" + base + ".sa";
    if (fwSa) *fwSa = genomePrefix + ".sa";
}

bool FileExists(const std::string& name) {
    return std::ifstream(name.c_str()).good();
}

// Reads <genome>.pac, padded so that Genome_Mismatches can load 9 bytes anywhere.
// Index files are mapped (mmap), read-only and prefaulted, instead of read into fresh
// allocations: the page cache's pages are then shared rather than copied, which takes most of
// the index loading time away (benchmark/mmap_loading.md). --no-mmap reads them as before.
// The SA samples (.sa) and the reference (.pac) are mapped; the BWT and its occurrence
// counts are still read by BWTLoad.
bool Use_Mmap = true;

// Maps file `name` read-only and prefaulted, followed by at least Pad readable zero bytes (an
// anonymous region of the whole size with the file mapped over its start). Size: the file's.
const uint8_t* Map_File(const std::string& name, std::size_t& Size, std::size_t Pad) {
    const int fd = open(name.c_str(), O_RDONLY);
    if (fd < 0) return nullptr;
    struct stat st;
    if (fstat(fd, &st) != 0) {
        close(fd);
        return nullptr;
    }
    Size = static_cast<std::size_t>(st.st_size);
    const std::size_t page = static_cast<std::size_t>(sysconf(_SC_PAGESIZE));
    const std::size_t total = std::max<std::size_t>((Size + Pad + page - 1) / page * page, page);
    void* base = mmap(nullptr, total, PROT_READ, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    const bool ok = base != MAP_FAILED &&
                    (!Size || mmap(base, Size, PROT_READ, MAP_PRIVATE | MAP_FIXED | MAP_POPULATE, fd, 0) != MAP_FAILED);
    close(fd);
    return ok ? static_cast<const uint8_t*>(base) : nullptr;
}

bool LoadPac(const std::string& name) {
    if (Use_Mmap) {
        std::size_t size;
        Pac.p = Map_File(name, size, 16);
        return Pac.p != nullptr;
    }
    std::ifstream in(name.c_str(), std::ios::binary | std::ios::ate);
    if (!in) return false;
    const std::streamsize size = in.tellg();
    in.seekg(0);
    Pac_Buffer.assign(static_cast<std::size_t>(size) + 16, 0);
    Pac.p = Pac_Buffer.data();
    return static_cast<bool>(in.read(reinterpret_cast<char*>(Pac_Buffer.data()), size));
}

// Gives index fmi (loaded without its SA samples) the samples of .sa file `name`, mapped
// rather than read. The file holds inverseSa0, the 4 cumulative counts and the interval,
// then the samples from saValue[0]; the library expects saValue[0] to be -1, so the page
// holding it is remapped writable (a private copy of that one page). Checks the header
// against the index, as BWTLoad does.
bool Map_Sa(MMPool* pool, ActiveBWT* fmi, const std::string& name) {
    std::size_t size;
    const uint8_t* m = Map_File(name, size, 0);
    if (!m || size < 28) return false;
    const unsigned* h = reinterpret_cast<const unsigned*>(m);
    if (h[0] != fmi->inverseSa0) return false;
    for (int i = 1; i <= 4; i++)
        if (h[i] != fmi->cumulativeFreq[i]) return false;
    const unsigned interval = h[5];
    if (!interval) return false;
    const std::size_t words = (static_cast<std::size_t>(fmi->textLength) + interval) / interval;
    if (24 + 4 * words > size) return false;
    const std::size_t page = static_cast<std::size_t>(sysconf(_SC_PAGESIZE));
    const int fd = open(name.c_str(), O_RDONLY);
    if (fd < 0) return false;
    void* first = mmap(const_cast<uint8_t*>(m), page, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_FIXED, fd, 0);
    close(fd);
    if (first == MAP_FAILED) return false;
    fmi->saInterval = interval;
    fmi->saValueSizeInWord = static_cast<unsigned>(words);
    fmi->saValue = reinterpret_cast<unsigned*>(const_cast<uint8_t*>(m) + 24);
    fmi->saValue[0] = static_cast<unsigned>(-1);  // as BWTLoad
    BWTGenerateSaValueOnBoundary(pool, fmi);      // as BWTLoad
    return true;
}

// Loads an index, with its SA samples from saFile unless that is null: mapped (Use_Mmap) or
// read by BWTLoad. Null if either fails.
ActiveBWT* Load_Index(const std::string& bwtFile, const std::string& occFile, const char* saFile) {
    ActiveBWT* f = BWTLoad(mmPool, bwtFile.c_str(), occFile.c_str(), saFile && !Use_Mmap ? saFile : nullptr, nullptr,
                           nullptr, nullptr);
    if (f && saFile && Use_Mmap && !Map_Sa(mmPool, f, saFile)) {
        std::fprintf(stderr, "Cannot map %s\n", saFile);
        return nullptr;
    }
    return f;
}

// The output lines of one -n 1 to 3 read (main and the batched runner), from its lists
// (Result_List): the exact hits (each capped at maxHits), then the mismatch hits in
// stage order until maxHits, each with its stage's index and mismatch count (Stages).
// Returns the read's reported hit count; with none, the caller writes "F 0 0 0".
unsigned long Format_Hits(const std::string& id, const Out_List* Res, const Hit_Stage* Stages,
                          unsigned long readHits, unsigned maxHits, std::string& lines) {
    for (const Out_Hit& hit : Res[RL_EXACT].hits) {
        unsigned long hitCount = hit.Last() >= hit.Start ? hit.Last() - hit.Start + 1UL : 0UL;
        if (maxHits > 0 && hitCount > maxHits) {
            hitCount = maxHits;
        }
        lines += id + Hit_Text(hit, "F") + "\t" + std::to_string(hitCount) + "\n";
    }
    for (const Out_Hit& hit : Res[RL_HITS].hits) {
        if (maxHits > 0 && readHits >= maxHits) break;
        unsigned long hitCount = hit.Last() - hit.Start + 1UL;
        if (maxHits > 0 && readHits + hitCount > maxHits) {
            hitCount = maxHits - readHits;
        }
        readHits += hitCount;
        const Hit_Stage& Stage = Stages[hit.Stage];
        lines += id + Hit_Text(hit, Stage.Dir) + "\t" + std::to_string(hitCount) + "\t" + std::to_string(Stage.Mismatches) + "\n";
    }
    return readHits;
}

// SAM/BAM output (--sam / --bam): the genome's sequences and N runs, the writer, and
// whether the reverse complement of each read is searched too.
struct Sam_Output {
    Genome_Map Map;
    Sam_Writer Writer;
    bool Reverse = true;
    bool Write = true;  // false with --quiet
    std::vector<uint64_t> Positions;
};

// ---- SA rows to SA values for SAM/BAM output (Sa_Decode) ----
//
// BWTSaValue walks a row back with LF (BWTPsiMinusValue) until it reaches a sampled row
// (every saInterval-th row), about 7 dependent cache misses, far more where LF strides
// regularly (a homopolymer run, e.g. an N run stored as C: a block of rows shifts by a
// multiple of saInterval and the same rows miss the samples step after step).
// Sa_Decode does many rows at once, each round stepping every unit of work, all of
// whose rows are Skipped steps from their requests:
//   - a span: rows Lo..Hi, of which the ones whose (row - Lo) % saInterval is a class
//     in Mask are resolved. Its sampled rows form one class, read off from saValue
//     together. If all its rows have one BWT character (Occ_All at both ends),
//     LF shifts it whole: the same rows, classes and outputs, at O(1) a step however
//     long it stalls. Otherwise it splits into its runs of one character: runs of at
//     least SA_SPAN_MIN rows stay spans, the others' unresolved rows become groups.
//   - a group: unresolved rows in row order. Its sampled rows (and the $ row) are read
//     off; the rest map by LF to at most 4 child groups (the rows with each BWT
//     character; LF keeps their order). Occ comes from one Occ_All at the first
//     row, then by counting the BWT characters between neighbouring rows, or a fresh
//     Occ_All across a gap over SA_GAP_LOOKUP rows.
//   - a walk: a single row (SA_SINGLE_WALK), stepped like BWTSaValue; the walks of a
//     round go side by side with prefetching, so their cache misses overlap.
// SA_DECODE 0 walks every row; SA_SPAN_MIN 0 makes no spans.
#ifndef SA_DECODE
#define SA_DECODE 1
#endif
#ifndef SA_GAP_LOOKUP
#define SA_GAP_LOOKUP 64
#endif
#ifndef SA_SINGLE_WALK
#define SA_SINGLE_WALK 1
#endif
#ifndef SA_SPAN_MIN
#define SA_SPAN_MIN 16
#endif

// Rows Start..End of Fmi, whose SA values go to Values[Out ...].
struct Sa_Request {
    const ActiveBWT* Fmi;
    unsigned long Start, End;
    std::size_t Out;
};

#ifdef BATMAN_BATCH_STATS
struct Decode_Stats_Counts {  // per thread, as Batch_Stats
    unsigned long Rows = 0, Direct = 0, Walk_Steps = 0, Range_Steps = 0, Span_Steps = 0;
    double Seconds = 0;  // SAM output up to writing: candidates, chains, Sa_Decode, the records built
    void Add(const Decode_Stats_Counts& O) {
        Rows += O.Rows;
        Direct += O.Direct;
        Walk_Steps += O.Walk_Steps;
        Range_Steps += O.Range_Steps;
        Span_Steps += O.Span_Steps;
    }
};
thread_local Decode_Stats_Counts Decode_Stats;
#endif

void Sa_Decode(const std::vector<Sa_Request>& Requests, std::vector<unsigned>& Values) {
    struct Walk {
        const ActiveBWT* Fmi;
        unsigned long Row;
        unsigned Skipped;
        std::size_t Out;
    };
    struct Item {
        unsigned long Row;
        std::size_t Out;
    };
    struct Group {  // Items[Begin .. Begin + Count)
        const ActiveBWT* Fmi;
        unsigned Skipped;
        std::size_t Begin, Count;
    };
    struct Span {  // rows Lo..Hi, row r's output Out + (r - Lo)
        const ActiveBWT* Fmi;
        unsigned Skipped;
        unsigned long Lo, Hi;
        std::size_t Out;
        uint64_t Mask;  // resolved classes of (r - Lo) % saInterval
    };
    static thread_local std::vector<Walk> Walks, Next_Walks;
    static thread_local std::vector<Item> Items, Next_Items, Kids[4];
    static thread_local std::vector<Group> Groups, Next_Groups;
    static thread_local std::vector<Span> Spans, Next_Spans;
    Walks.clear();
    Items.clear();
    Groups.clear();
    Spans.clear();
#ifdef BATMAN_BATCH_STATS
    static FILE* Dump = std::getenv("BATMAN_DECODE_DUMP") ? std::fopen(std::getenv("BATMAN_DECODE_DUMP"), "w") : nullptr;
#endif
    for (const Sa_Request& R : Requests) {
        const unsigned long Count = R.End - R.Start + 1;
#ifdef BATMAN_BATCH_STATS
        Decode_Stats.Rows += Count;
        if (Dump) std::fprintf(Dump, "%d %lu %lu\n", R.Fmi == fwfmi, R.Start, R.End);
#endif
        if (SA_DECODE == 0 || (SA_SINGLE_WALK && Count == 1)) {
            for (unsigned long Row = R.Start; Row <= R.End; Row++) Walks.push_back({R.Fmi, Row, 0, R.Out + (Row - R.Start)});
        } else if (SA_SPAN_MIN && Count >= SA_SPAN_MIN && R.Fmi->saInterval <= 64) {
            Spans.push_back({R.Fmi, 0, R.Start, R.End, R.Out, 0});
        } else {
            Groups.push_back({R.Fmi, 0, Items.size(), Count});
            for (unsigned long Row = R.Start; Row <= R.End; Row++) Items.push_back({Row, R.Out + (Row - R.Start)});
        }
    }
    auto Char_At = [](const ActiveBWT* F, unsigned long Row) -> unsigned {
        const unsigned long Index = Row - (Row > F->inverseSa0);
        return F->bwtCode[Index / 16] << ((Index % 16) * 2) >> (BITS_IN_WORD - 2);
    };
    // Kids[c] as the next round's groups.
    auto Emit_Kids = [&](const ActiveBWT* F, unsigned Skipped) {
        for (const std::vector<Item>& K : Kids) {
            if (K.empty()) continue;
            Next_Groups.push_back({F, Skipped, Next_Items.size(), K.size()});
            Next_Items.insert(Next_Items.end(), K.begin(), K.end());
        }
    };
    // One step of a group: read off its sampled rows, then its children by BWT character.
    auto Group_Step = [&](const Group& G) {
        const ActiveBWT* F = G.Fmi;
        const unsigned Interval = F->saInterval;
        Item* It = Items.data() + G.Begin;
        std::size_t Left = 0;
        for (std::size_t i = 0; i < G.Count; i++) {
            const Item X = It[i];
            if (X.Row % Interval == 0) {
                Values[X.Out] = F->saValue[X.Row / Interval] + G.Skipped;
#ifdef BATMAN_BATCH_STATS
                Decode_Stats.Direct++;
#endif
            } else if (X.Row == F->inverseSa0) {  // the $ row: LF goes to row 0 (saValue[0] is -1)
                Values[X.Out] = F->saValue[0] + G.Skipped + 1;
            } else {
                It[Left++] = X;
            }
        }
        if (!Left) return;
        if (SA_SINGLE_WALK && Left == 1) {
#ifdef BATMAN_BATCH_STATS
            Decode_Stats.Walk_Steps++;
#endif
            Next_Walks.push_back({F, BWTPsiMinusValue(F, static_cast<unsigned>(It[0].Row)), G.Skipped + 1, It[0].Out});
            return;
        }
        for (std::vector<Item>& K : Kids) K.clear();
        unsigned ALIGN_16 Occ[ALPHABET_SIZE];
        unsigned long Prev = 0;
        for (std::size_t i = 0; i < Left; i++) {
            const unsigned long Row = It[i].Row;
            if (i == 0 || Row - Prev > SA_GAP_LOOKUP) {
                fm_occ::Occ_All(F, Row, Occ);
#ifdef BATMAN_BATCH_STATS
                Decode_Stats.Range_Steps++;
#endif
            } else {
                for (unsigned long r = Prev + 1; r < Row; r++)
                    if (r != F->inverseSa0) Occ[Char_At(F, r)]++;
            }
            const unsigned c = Char_At(F, Row);
            Kids[c].push_back({F->cumulativeFreq[c] + Occ[c] + 1, It[i].Out});
            Occ[c]++;
            Prev = Row;
        }
        Emit_Kids(F, G.Skipped + 1);
    };
    // One step of a span: read off its sampled class, then shift it whole or split it.
    auto Span_Step = [&](const Span& P) {
        const ActiveBWT* F = P.Fmi;
        const unsigned Interval = F->saInterval;
        const uint64_t Full = Interval == 64 ? ~uint64_t{0} : (uint64_t{1} << Interval) - 1;
        auto Unresolved = [&](uint64_t Mask, unsigned long r) { return !(Mask >> ((r - P.Lo) % Interval) & 1); };
        for (std::vector<Item>& K : Kids) K.clear();
        if (F->inverseSa0 >= P.Lo && F->inverseSa0 <= P.Hi) {  // the $ row has no character: as a group, same step
            for (unsigned long r = P.Lo; r <= P.Hi; r++)
                if (Unresolved(P.Mask, r)) Kids[0].push_back({r, P.Out + (r - P.Lo)});
            Emit_Kids(F, P.Skipped);
            return;
        }
        uint64_t Mask = P.Mask;
        const unsigned k = (Interval - P.Lo % Interval) % Interval;  // the class of the sampled rows
        if (!(Mask >> k & 1)) {
            for (unsigned long r = P.Lo + k; r <= P.Hi; r += Interval) {
                Values[P.Out + (r - P.Lo)] = F->saValue[r / Interval] + P.Skipped;
#ifdef BATMAN_BATCH_STATS
                Decode_Stats.Direct++;
#endif
            }
            Mask |= uint64_t{1} << k;
        }
        if (Mask == Full) return;
#ifdef BATMAN_BATCH_STATS
        Decode_Stats.Span_Steps++;
#endif
        const unsigned long Width = P.Hi - P.Lo + 1;
        unsigned ALIGN_16 Occ[ALPHABET_SIZE], Occ_Hi[ALPHABET_SIZE];
        fm_occ::Occ_All(F, P.Lo, Occ);
        if (P.Hi < F->textLength) {
            fm_occ::Occ_All(F, P.Hi + 1, Occ_Hi);
            for (unsigned c = 0; c < 4; c++)
                if (Occ_Hi[c] - Occ[c] == Width) {
                    const unsigned long Lo = F->cumulativeFreq[c] + Occ[c] + 1;
                    Next_Spans.push_back({F, P.Skipped + 1, Lo, Lo + Width - 1, P.Out, Mask});
                    return;
                }
        }
        for (unsigned long s = P.Lo; s <= P.Hi;) {
            const unsigned c = Char_At(F, s);
            unsigned long e = s;
            while (e < P.Hi && Char_At(F, e + 1) == c) e++;
            const unsigned long Lo = F->cumulativeFreq[c] + Occ[c] + 1;
            if (e - s + 1 >= SA_SPAN_MIN) {
                const unsigned d = (s - P.Lo) % Interval;  // class j of the run is class j + d of the span
                const uint64_t Run_Mask = d ? ((Mask >> d) | (Mask << (Interval - d))) & Full : Mask;
                Next_Spans.push_back({F, P.Skipped + 1, Lo, Lo + (e - s), P.Out + (s - P.Lo), Run_Mask});
            } else {
                for (unsigned long r = s; r <= e; r++)
                    if (Unresolved(Mask, r)) Kids[c].push_back({Lo + (r - s), P.Out + (r - P.Lo)});
            }
            Occ[c] += e - s + 1;
            s = e + 1;
        }
        Emit_Kids(F, P.Skipped + 1);
    };
    while (!Walks.empty() || !Groups.empty() || !Spans.empty()) {
        for (const Walk& W : Walks) {
            if (W.Row % W.Fmi->saInterval == 0) __builtin_prefetch(W.Fmi->saValue + W.Row / W.Fmi->saInterval);
            else Prefetch_Row(W.Fmi, W.Row + 1);
        }
        for (const Group& G : Groups) Prefetch_Row(G.Fmi, Items[G.Begin].Row);
        for (const Span& P : Spans) {
            Prefetch_Row(P.Fmi, P.Lo);
            Prefetch_Row(P.Fmi, P.Hi + 1);
        }
        Next_Walks.clear();
        Next_Groups.clear();
        Next_Items.clear();
        Next_Spans.clear();
        for (const Walk& W : Walks) {
            if (W.Row % W.Fmi->saInterval == 0) {
                Values[W.Out] = W.Fmi->saValue[W.Row / W.Fmi->saInterval] + W.Skipped;
                continue;
            }
#ifdef BATMAN_BATCH_STATS
            Decode_Stats.Walk_Steps++;
#endif
            Next_Walks.push_back({W.Fmi, BWTPsiMinusValue(W.Fmi, static_cast<unsigned>(W.Row)), W.Skipped + 1, W.Out});
        }
        for (const Group& G : Groups) Group_Step(G);
        for (const Span& P : Spans) Span_Step(P);
        std::swap(Walks, Next_Walks);
        std::swap(Groups, Next_Groups);
        std::swap(Items, Next_Items);
        std::swap(Spans, Next_Spans);
    }
}

// A read's hits for SAM/BAM output, in output order: by mismatches, the read's strand
// first on a tie (stable).
struct Sam_Candidate {
    int Mismatches, Strand;
    const Out_Hit* Hit;
    bool Forward_Index;
};

void Sam_Candidates(const Out_List* const Res[2], const Hit_Stage* const Stages[2], std::vector<Sam_Candidate>& Out) {
    Out.clear();
    for (int Strand = 0; Strand < 2; Strand++) {
        if (!Res[Strand]) continue;
        for (const Out_Hit& h : Res[Strand][RL_EXACT].hits) Out.push_back({0, Strand, &h, false});
        for (const Out_Hit& h : Res[Strand][RL_HITS].hits) {
            const Hit_Stage& Stage = Stages[Strand][h.Stage];
            Out.push_back({Stage.Mismatches, Strand, &h, Stage.Dir[0] == 'B'});
        }
    }
    std::stable_sort(Out.begin(), Out.end(),
                     [](const Sam_Candidate& a, const Sam_Candidate& b) { return a.Mismatches < b.Mismatches; });
}

// Whether a hit's position is known without decoding: located, or recorded at a sampled
// row (Track_Pos).
inline bool Hit_Has_Pos(const Out_Hit& hit) { return hit.Skip && (Use_Ref || Track_Pos) && hit.Pos() != NO_POS; }

// The SA rows of reference N runs (--edit and Hamming, SAM/BAM output). The index stores an N as one base c (C); a read
// near a homopolymer of it (poly-G or poly-C, a common two-colour artifact) matches every
// base of the N runs, in a range of millions of rows per gap and index direction, none of
// which can be reported (Genome_Map::Place refuses an alignment over an N): decoding and
// aligning them took hours per read. N_Rows[i] is the SA interval of c^T (T = read length
// - -n, the shortest string a range stands for) in revfmi (i = 0) and fwfmi (1): each row
// of a range inside it starts a c^T window. When no c^T window of the genome is free of N
// (N_Rows_Drop), every such row lies over an N, so the range is dropped before decoding. A
// reportable alignment never needs one: the row that found it starts an N-free c^T window.
// The search prunes the same way (N_Search_Prune): M is the shortest run with no N-free c^M
// window. An extension's range stands for its newest bases first (backward search), so a node
// whose range lies inside the SA interval of c^M has just matched c^M, and every occurrence
// of its string, so every alignment through it, covers an N: nothing it leads to can be
// reported. A read with a poly-G tail otherwise walks the N runs edit by edit, round after
// round (HG002 against chr21: 30x the search of the other reads; Hamming 3x). Hamming: T is
// the read length, and a hit over N, never written, no longer counts toward -m either.
// EDIT_N_ROWS=0 keeps them, in both modes (for measuring).
void Setup_N_Rows(const Genome_Map& M, int T) {
    N_Rows_Drop = N_Search_Prune = false;
    if ((std::getenv("EDIT_N_ROWS") && std::atoi(std::getenv("EDIT_N_ROWS")) == 0) || T < 1 || !M.N_Run_Count() || !Use_Ref)
        return;
    const unsigned long Len = Text_Length;
    const unsigned c = Ref_Base(M.N_Run_Start(0));
    auto Is_C = [&](unsigned long g) { return Ref_Base(g) == c; };
    // Every N stored as c (checked a word at a time); else nothing is dropped.
    uint64_t Cw = 0;
    for (int i = 0; i < 32; i++) Cw = Cw << 2 | c;
    for (std::size_t i = 0; i < M.N_Run_Count(); i++)
        for (unsigned long g = M.N_Run_Start(i), e = M.N_Run_End(i); g < e;) {
            if (g + 64 <= Len && e - g >= 32) {
                if (Genome_Word(g) != Cw) return;
                g += 32;
            } else {
                if (!Is_C(g)) return;
                g++;
            }
        }
    // The maximal runs of c around N runs, each as its length and its N-free stretches. The c^m
    // windows that touch an N: in each such run all its windows, less those inside a stretch.
    std::vector<unsigned long> Run_Len, Free_Len;
    std::vector<std::size_t> Free_Of;  // Free_Len index where run r's stretches start
    for (std::size_t i = 0; i < M.N_Run_Count();) {
        unsigned long A = M.N_Run_Start(i), B = M.N_Run_End(i);
        while (A > 0 && Is_C(A - 1)) A--;
        while (B < Len && Is_C(B)) B++;
        Run_Len.push_back(B - A);
        Free_Of.push_back(Free_Len.size());
        unsigned long At = A;
        for (; i < M.N_Run_Count() && M.N_Run_Start(i) < B; i++) {
            Free_Len.push_back(M.N_Run_Start(i) - At);
            At = M.N_Run_End(i);
        }
        Free_Len.push_back(B - At);
    }
    auto Touching = [&](unsigned long m) {
        const auto Windows = [m](unsigned long n) { return n >= m ? n - m + 1 : 0; };
        unsigned long T_All = 0, T_Free = 0;
        for (unsigned long n : Run_Len) T_All += Windows(n);
        for (unsigned long n : Free_Len) T_Free += Windows(n);
        return T_All - T_Free;
    };
    // Every c^m window of the text, from its SA interval (the same size in both indexes), for
    // m = 1, 2, ...: M is the first m with none free of N; then c^T for output.
    ActiveBWT* const Fmi[2] = {revfmi, fwfmi};
    unsigned long s[2] = {0, 0}, e[2] = {0, 0}, o[2] = {0, 0};  // o: the other index's start (unused)
    for (int k = 0; k < 2; k++)
        if (Fmi[k]) {
            const Range R = InitialBaseRange(Fmi[k], static_cast<int>(c));
            s[k] = R.Start, e[k] = R.End, o[k] = R.Other;
        }
    const int Last = std::max(T, 4096);
    for (int m = 1; m <= Last; m++) {
        if (m > 1)
            for (int k = 0; k < 2; k++)
                if (Fmi[k] && s[k]) Get_SARange(c, s[k], e[k], o[k], Fmi[k]);
        if (!s[0] || (fwfmi && !s[1])) return;  // no c^m window at all: nothing left to prune
        const unsigned long Total = e[0] - s[0] + 1;
        if (fwfmi && e[1] - s[1] + 1 != Total) return;
        if (!N_Search_Prune && Total == Touching(static_cast<unsigned long>(m))) {
            N_Search_Prune = true;
            N_Search_Length = m;
            for (int k = 0; k < 2; k++) N_Search[k] = {s[k], e[k]};
        }
        if (m == T && N_Search_Prune) {  // no N-free c^M window, so none of c^T either
            N_Rows_Drop = true;
            for (int k = 0; k < 2; k++) N_Rows[k] = {s[k], e[k]};
        }
        if (N_Search_Prune && m >= T) return;
    }
}


// Whether candidate C's rows all lie in N runs (N_Rows_Drop).
inline bool In_N_Rows(const Sam_Candidate& C) {
    if (!N_Rows_Drop || Hit_Has_Pos(*C.Hit)) return false;
    const N_Rows_Interval& I = N_Rows[C.Forward_Index ? 1 : 0];
    return C.Hit->Start >= I.Start && C.Hit->Last() <= I.End;
}

// The rows Encode_Sam_Read will decode for a read, as decode requests: its candidates'
// rows in output order, up to MaxHits locations (0: all) counting the ones with a known
// Pos. Returns the number of values requested (from Values_At on). Origins gets each
// request's candidate.
std::size_t Sam_Requests(const std::vector<Sam_Candidate>& Candidates, unsigned MaxHits, std::size_t Values_At,
                         std::vector<Sa_Request>& Requests, std::vector<const Sam_Candidate*>& Origins) {
    std::size_t Locations = 0, Values = 0;
    for (const Sam_Candidate& C : Candidates) {
        if (MaxHits && Locations >= MaxHits) break;
        const Out_Hit& h = *C.Hit;
        if (Hit_Has_Pos(h)) {
            Locations++;
            continue;
        }
        unsigned long Last = h.Last();
        if (MaxHits) Last = std::min<unsigned long>(Last, h.Start + (MaxHits - Locations) - 1);
        Requests.push_back({C.Forward_Index ? fwfmi : revfmi, h.Start, Last, Values_At + Values});
        Origins.push_back(&C);
        Locations += Last - h.Start + 1;
        Values += Last - h.Start + 1;
    }
    return Values;
}

// Builds one read's SAM/BAM records (into E) from its strands' lists (Res[1]: the reverse
// complement's, or null): the hits in order of mismatches (forward strand first on a
// tie), each location placed on its sequence (Genome_Map::Place; locations leaving a
// sequence or covering an N are dropped, but count toward MaxHits as if written), at
// most MaxHits locations (0: all). The first record is primary. No record: one
// unmapped record. Returns the mapped records. The SA values of the rows Sam_Requests
// listed, which are all the rows that count, are Decoded[0 .. Count).
// --edit: Encode_Sam_Read for edit distance. Each candidate location (a located hit's Pos,
// or a decoded row's start, with the path's gaps) is aligned again (Edit_Align, the window
// widened by -n and the gaps); those with at most -n changes are kept, and of those whose
// starts are within -n of each other on a strand (one locus) only the fewest changes, then
// the leftmost. Then, in order of changes (the read's strand first on a tie), at most MaxHits.
// --edit output: whether read W (packed as Pack_Read, L bases) matches the genome exactly
// from G, 32 bases a word (Genome_Word). G + L + 64 must lie within the genome.
inline bool Exact_At(const uint64_t* W, int L, long G) {
    for (int i = 0; i < L; i += 32) {
        const int n = std::min(32, L - i);
        const uint64_t Mask = n == 32 ? ~0ULL : ~0ULL << (64 - 2 * n);
        if ((Genome_Word(static_cast<unsigned long>(G + i)) ^ W[i / 32]) & Mask) return false;
    }
    return true;
}

// Packs base codes as Genome_Word does (first base in the top bits); false if any is not ACGT.
inline bool Pack_Read(const std::string& R, uint64_t* W) {
    for (std::size_t i = 0; i < R.size(); i += 32) {
        uint64_t w = 0;
        for (std::size_t j = i; j < std::min(R.size(), i + 32); j++) {
            const unsigned char c = static_cast<unsigned char>(R[j]);
            if (c > 3) return false;
            w |= static_cast<uint64_t>(c) << (62 - 2 * (j - i));
        }
        W[i / 32] = w;
    }
    return true;
}

// --edit output: Edit_Align's alignment by furthest reach (Landau-Vishkin) on 32-base words
// (First_Mismatch), for read W (Pack_Read) of L bases: the read is walked from its end, every
// end diagonal free, and each level e (changes) keeps per diagonal t (read base r against
// genome G - Slack + t + r, t within the DP's band) the lowest read position reached, taking
// matches as far as they go. A substitution keeps t, an insertion (a read base alone) comes
// from t - 1, a deletion (a genome base alone) from t + 1; ties prefer them in that order.
// It ends at the first level where read position 0 is reached on a diagonal the DP may start
// on ([0, 2 Slack]), the lowest such. Returns the changes (K + 1: none within K), or -2 when it
// cannot run here (too near the genome's ends, or the band too wide): then the DP.
int Edit_Align_LV(const uint64_t* W, int L, long G, int Slack, int K, long& Start, std::vector<uint32_t>* Cigar,
                  std::string* MD) {
    const long Lo = G - Slack;
    const int Dmin = -K, Dmax = 2 * Slack + K, NB = Dmax - Dmin + 1;
    constexpr int MAX_BAND = 128;
    if (K > MAX_MISMATCH_SEARCH || NB > MAX_BAND || Lo + Dmin < 0 || Lo + Dmax + L + 64 > static_cast<long>(Text_Length)) return -2;
    static thread_local int R[MAX_MISMATCH_SEARCH + 1][MAX_BAND];
    static thread_local unsigned char From[MAX_MISMATCH_SEARCH + 1][MAX_BAND];
    constexpr int None = INT_MAX;
    auto Slide = [&](int t, int p) { return p > 0 ? First_Mismatch(static_cast<unsigned long>(Lo + t), 0, p, false, W) + 1 : 0; };
    for (int e = 0; e <= K; e++) {
        int Done = -1;
        const int* Q = e ? R[e - 1] : nullptr;
        for (int k = 0; k < NB; k++) {
            int p = None;
            unsigned char f = 0;
            if (!e) {
                p = L;
            } else {
                if (Q[k] != None && Q[k] > 0) p = Q[k] - 1, f = 1;                                    // substitution
                if (k > 0 && Q[k - 1] != None && Q[k - 1] > 0 && Q[k - 1] - 1 < p) p = Q[k - 1] - 1, f = 2;  // insertion
                if (k + 1 < NB && Q[k + 1] != None && Q[k + 1] > 0 && Q[k + 1] < p) p = Q[k + 1], f = 3;     // deletion
            }
            if (p != None) p = Slide(Dmin + k, p);
            R[e][k] = p;
            From[e][k] = f;
            const int t = Dmin + k;
            if (p == 0 && Done < 0 && t >= 0 && t <= 2 * Slack) Done = k;
        }
        if (Done < 0) continue;
        // Traceback in read order: at each level, the matches down to where its move landed,
        // then the move, then the level below on the move's diagonal.
        static thread_local std::vector<char> Ops;
        Ops.clear();
        int k = Done;
        Start = Lo + Dmin + k;
        if (!Cigar && !MD) return e;
        for (int l = e; l > 0; l--) {
            const unsigned char f = From[l][k];
            const int Prev = f == 2 ? k - 1 : f == 3 ? k + 1 : k;
            const int At = f == 3 ? R[l - 1][Prev] : R[l - 1][Prev] - 1;  // the move's read position
            Ops.insert(Ops.end(), static_cast<std::size_t>(At - R[l][k]), 'M');
            Ops.push_back(f == 1 ? 'X' : f == 2 ? 'I' : 'D');
            k = Prev;
        }
        Ops.insert(Ops.end(), static_cast<std::size_t>(L - R[0][k]), 'M');
        if (Cigar || MD) Ops_Cigar_MD(Ops, Start, Cigar, MD);
        return e;
    }
    return K + 1;
}


bool Use_Edit_WFA = !std::getenv("EDIT_WFA") || std::atoi(std::getenv("EDIT_WFA")) != 0;
bool Use_WFA_Prune = !std::getenv("EDIT_WFA_PRUNE") || std::atoi(std::getenv("EDIT_WFA_PRUNE")) != 0;

// --score output: the cheapest alignment (a mismatch Score_A, a gap of length g Score_O + g
// Score_EI for an insertion, Score_ED for a deletion) of read W (Pack_Read, L bases) in Edit_Align_LV's window and band, by furthest
// reach with affine gaps (the wavefront algorithm, WFA): for each cost s and diagonal t, the
// lowest read position reached walking from the read's end, in three states (M: after a match
// or substitution, I: inside an insertion, D: inside a deletion), matches taken 32 bases a word.
//   I[s][t] = min(M[s-O-E][t-1], I[s-E][t-1]) - 1     (a read base alone)
//   D[s][t] = min(M[s-O-E][t+1], D[s-E][t+1])         (a genome base alone)
//   M[s][t] = slide(min(M[s-A][t] - 1, I[s][t], D[s][t]))
// The read end is free on every diagonal; it stops at the first cost reaching read position 0
// on a diagonal the window may start on, the lowest such. Ties prefer a substitution, then an
// insertion, then a deletion, and opening over extending. Returns the cost (Edits gets the
// changes), -1 when nothing costs at most Cap, or -2 when it cannot run here (as
// Edit_Align_LV).
int Edit_Align_WFA(const uint64_t* W, int L, long G, int Slack, int K, int Cap, long& Start, int& Edits,
                   std::vector<uint32_t>* Cigar, std::string* MD) {
    const long Lo = G - Slack;
    const int Dmin = -K, Dmax = 2 * Slack + K, NB = Dmax - Dmin + 1;
    constexpr int MAX_BAND = 128;
    if (Score_A < 1 || Score_EI < 1 || Score_ED < 1 || NB > MAX_BAND || Lo + Dmin < 0 || Lo + Dmax + L + 64 > static_cast<long>(Text_Length) || Cap > 255) return -2;
    constexpr int None = INT_MAX;
    // Per cost: each state's position per diagonal, and for M its position before the slide
    // and where it came from (1 substitution, 2 insertion, 3 deletion; 0 the read's end);
    // for I and D whether they opened (1) or extended (2).
    static thread_local int Mp[256][MAX_BAND], Mpre[256][MAX_BAND], Ip[256][MAX_BAND], Dp[256][MAX_BAND];
    static thread_local unsigned char Mf[256][MAX_BAND], If[256][MAX_BAND], Df[256][MAX_BAND];
    static thread_local bool Live[256], Live_M[256], Live_I[256], Live_D[256];
    auto Slide = [&](int t, int p) { return p > 0 ? First_Mismatch(static_cast<unsigned long>(Lo + t), 0, p, false, W) + 1 : 0; };
    const int OEI = Score_O + Score_EI, OED = Score_O + Score_ED, EI = Score_EI, ED = Score_ED;
    // A match-state point no further on its diagonal than one a cheaper cost already reached is
    // dropped: that one completes at no more cost (its alignment either crosses the same row on
    // this diagonal, or leaves it in between, which costs a gap there too).
    static thread_local int Best_M[MAX_BAND];
    for (int k = 0; k < NB; k++) Best_M[k] = None;
    for (int s = 0; s <= Cap; s++) {
        bool Any = false;
        int Done = -1;
        // A cost no source reaches (with 6,5,3: 1-5, 7, 9, 10) has no wavefront.
        const bool From_M = (s >= Score_A && Live_M[s - Score_A]) || s == 0;
        const bool From_Open = (s >= OEI && Live_M[s - OEI]) || (s >= OED && Live_M[s - OED]);
        const bool From_I = s >= EI && Live_I[s - EI], From_D = s >= ED && Live_D[s - ED];
        if (!From_M && !From_Open && !From_I && !From_D) {
            Live[s] = Live_M[s] = Live_I[s] = Live_D[s] = false;
            continue;
        }
        bool Any_M = false, Any_I = false, Any_D = false;
        for (int k = 0; k < NB; k++) {
            int i = None, d = None, m = None;
            unsigned char fi = 0, fd = 0, fm = 0;
            if (k > 0) {  // I from diagonal k - 1
                if (s >= OEI && Live[s - OEI] && Mp[s - OEI][k - 1] != None && Mp[s - OEI][k - 1] > 0) i = Mp[s - OEI][k - 1] - 1, fi = 1;
                if (s >= EI && Live[s - EI] && Ip[s - EI][k - 1] != None && Ip[s - EI][k - 1] > 0 && Ip[s - EI][k - 1] - 1 < i)
                    i = Ip[s - EI][k - 1] - 1, fi = 2;
            }
            if (k + 1 < NB) {  // D from diagonal k + 1
                if (s >= OED && Live[s - OED] && Mp[s - OED][k + 1] != None && Mp[s - OED][k + 1] > 0) d = Mp[s - OED][k + 1], fd = 1;
                if (s >= ED && Live[s - ED] && Dp[s - ED][k + 1] != None && Dp[s - ED][k + 1] > 0 && Dp[s - ED][k + 1] < d)
                    d = Dp[s - ED][k + 1], fd = 2;
            }
            if (s == 0) m = L, fm = 0;
            if (s >= Score_A && Score_A > 0 && Live[s - Score_A] && Mp[s - Score_A][k] != None && Mp[s - Score_A][k] > 0 &&
                Mp[s - Score_A][k] - 1 < m)
                m = Mp[s - Score_A][k] - 1, fm = 1;
            if (i < m) m = i, fm = 2;
            if (d < m) m = d, fm = 3;
            if (Use_WFA_Prune && m != None && m >= Best_M[k]) m = None;
            Ip[s][k] = i, If[s][k] = fi;
            Dp[s][k] = d, Df[s][k] = fd;
            Mpre[s][k] = m, Mf[s][k] = fm;
            Mp[s][k] = m != None ? Slide(Dmin + k, m) : None;
            if (Mp[s][k] < Best_M[k]) Best_M[k] = Mp[s][k];
            Any_M |= m != None, Any_I |= i != None, Any_D |= d != None;
            if (m != None || i != None || d != None) Any = true;
            const int t = Dmin + k;
            if (Mp[s][k] == 0 && Done < 0 && t >= 0 && t <= 2 * Slack) Done = k;
        }
        Live[s] = Any;
        Live_M[s] = Any_M, Live_I[s] = Any_I, Live_D[s] = Any_D;
        if (Done < 0) continue;
        // Traceback in read order: from read position 0 back to the read's end.
        static thread_local std::vector<char> Ops;
        Ops.clear();
        int k = Done, c = s, State = 0;  // 0 M, 1 I, 2 D
        Edits = 0;
        Start = Lo + Dmin + k;
        for (;;) {
            if (State == 0) {
                Ops.insert(Ops.end(), static_cast<std::size_t>(Mpre[c][k] - Mp[c][k]), 'M');
                const unsigned char f = Mf[c][k];
                if (f == 0) break;  // the read's end
                if (f == 1) {
                    Ops.push_back('X');
                    Edits++;
                    c -= Score_A;
                } else
                    State = f == 2 ? 1 : 2;
            } else if (State == 1) {
                Ops.push_back('I');
                Edits++;
                const unsigned char f = If[c][k];
                c -= f == 1 ? OEI : EI;
                k--;
                State = f == 1 ? 0 : 1;
            } else {
                Ops.push_back('D');
                Edits++;
                const unsigned char f = Df[c][k];
                c -= f == 1 ? OED : ED;
                k++;
                State = f == 1 ? 0 : 2;
            }
        }
        if (Cigar || MD) Ops_Cigar_MD(Ops, Start, Cigar, MD);
        return s;
    }
    return -1;
}

// --score: EDIT_WFA=0 scores the fewest-change alignment instead of the cheapest (for measuring).
// EDIT_WFA_PRUNE=0 keeps dominated match-state points (Edit_Align_WFA), for measuring.

// --max-gaps: Edit_Align_WFA with at most Gaps gaps and costs given (Sub a substitution, Open
// + g Ext_I an insertion of g bases, Open + g Ext_D a deletion; all 1 and Open 0 for the fewest
// changes). Each state also has a layer, the gaps opened so far: a gap opens from M of layer
// g - 1 into I or D of layer g and closes into M of layer g. A match-state point is dropped when
// a cheaper cost reached as far on its diagonal with no more gaps. Returns the cost (Edits the
// changes, Gaps_Used the gaps), -1 when nothing costs at most Cap, -2 when it cannot run here.
int Edit_Align_WFA_G(const uint64_t* W, int L, long G, int Slack, int K, int Cap, int Sub, int Open, int Ext_I, int Ext_D,
                     int Gaps, long& Start, int& Edits, std::vector<uint32_t>* Cigar, std::string* MD) {
    const long Lo = G - Slack;
    const int Dmin = -K, Dmax = 2 * Slack + K, NB = Dmax - Dmin + 1;
    constexpr int MAX_BAND = 128, MAX_LAYERS = 4;
    const int NL = Gaps + 1;
    if (Sub < 1 || Ext_I < 1 || Ext_D < 1 || NL > MAX_LAYERS || NB > MAX_BAND || Lo + Dmin < 0 ||
        Lo + Dmax + L + 64 > static_cast<long>(Text_Length) || Cap > 255)
        return -2;
    constexpr int None = INT_MAX;
    static thread_local int Mp[256][MAX_LAYERS][MAX_BAND], Mpre[256][MAX_LAYERS][MAX_BAND], Ip[256][MAX_LAYERS][MAX_BAND],
        Dp[256][MAX_LAYERS][MAX_BAND];
    static thread_local unsigned char Mf[256][MAX_LAYERS][MAX_BAND], If[256][MAX_LAYERS][MAX_BAND], Df[256][MAX_LAYERS][MAX_BAND];
    static thread_local bool Live_M[256], Live_I[256], Live_D[256];
    static thread_local int Best_M[MAX_LAYERS][MAX_BAND];
    for (int g = 0; g < NL; g++)
        for (int k = 0; k < NB; k++) Best_M[g][k] = None;
    auto Slide = [&](int t, int p) { return p > 0 ? First_Mismatch(static_cast<unsigned long>(Lo + t), 0, p, false, W) + 1 : 0; };
    const int OEI = Open + Ext_I, OED = Open + Ext_D;
    auto Get = [&](int (*A)[MAX_LAYERS][MAX_BAND], const bool* Live, int s, int g, int k) {
        return s >= 0 && Live[s] && g >= 0 && k >= 0 && k < NB ? A[s][g][k] : None;
    };
    for (int s = 0; s <= Cap; s++) {
        const bool From_M = s == 0 || (s >= Sub && Live_M[s - Sub]);
        const bool From_Open = (s >= OEI && Live_M[s - OEI]) || (s >= OED && Live_M[s - OED]);
        const bool From_I = s >= Ext_I && Live_I[s - Ext_I], From_D = s >= Ext_D && Live_D[s - Ext_D];
        Live_M[s] = Live_I[s] = Live_D[s] = false;
        if (!From_M && !From_Open && !From_I && !From_D) continue;
        bool Any_M = false, Any_I = false, Any_D = false;
        int Done = -1, Done_G = 0;
        for (int g = 0; g < NL; g++)
            for (int k = 0; k < NB; k++) {
                int i = None, d = None, m = None;
                unsigned char fi = 0, fd = 0, fm = 0;
                if (g > 0) {
                    int v = Get(Mp, Live_M, s - OEI, g - 1, k - 1);
                    if (v != None && v > 0) i = v - 1, fi = 1;
                    v = Get(Ip, Live_I, s - Ext_I, g, k - 1);
                    if (v != None && v > 0 && v - 1 < i) i = v - 1, fi = 2;
                    v = Get(Mp, Live_M, s - OED, g - 1, k + 1);
                    if (v != None && v > 0) d = v, fd = 1;
                    v = Get(Dp, Live_D, s - Ext_D, g, k + 1);
                    if (v != None && v > 0 && v < d) d = v, fd = 2;
                }
                if (s == 0 && g == 0) m = L, fm = 0;
                const int v = Get(Mp, Live_M, s - Sub, g, k);
                if (v != None && v > 0 && v - 1 < m) m = v - 1, fm = 1;
                if (i < m) m = i, fm = 2;
                if (d < m) m = d, fm = 3;
                if (m != None)
                    for (int h = 0; h <= g; h++)
                        if (m >= Best_M[h][k]) {
                            m = None;
                            break;
                        }
                Ip[s][g][k] = i, If[s][g][k] = fi;
                Dp[s][g][k] = d, Df[s][g][k] = fd;
                Mpre[s][g][k] = m, Mf[s][g][k] = fm;
                Mp[s][g][k] = m != None ? Slide(Dmin + k, m) : None;
                if (Mp[s][g][k] < Best_M[g][k]) Best_M[g][k] = Mp[s][g][k];
                Any_M |= m != None, Any_I |= i != None, Any_D |= d != None;
                const int t = Dmin + k;
                if (Mp[s][g][k] == 0 && t >= 0 && t <= 2 * Slack && (Done < 0 || k < Done)) Done = k, Done_G = g;
            }
        Live_M[s] = Any_M, Live_I[s] = Any_I, Live_D[s] = Any_D;
        if (Done < 0) continue;
        static thread_local std::vector<char> Ops;
        Ops.clear();
        int k = Done, g = Done_G, c = s, State = 0;
        Edits = 0;
        Start = Lo + Dmin + k;
        for (;;) {
            if (State == 0) {
                Ops.insert(Ops.end(), static_cast<std::size_t>(Mpre[c][g][k] - Mp[c][g][k]), 'M');
                const unsigned char f = Mf[c][g][k];
                if (f == 0) break;
                if (f == 1) {
                    Ops.push_back('X');
                    Edits++;
                    c -= Sub;
                } else
                    State = f == 2 ? 1 : 2;
            } else if (State == 1) {
                Ops.push_back('I');
                Edits++;
                const unsigned char f = If[c][g][k];
                c -= f == 1 ? OEI : Ext_I;
                k--;
                if (f == 1) State = 0, g--;
            } else {
                Ops.push_back('D');
                Edits++;
                const unsigned char f = Df[c][g][k];
                c -= f == 1 ? OED : Ext_D;
                k++;
                if (f == 1) State = 0, g--;
            }
        }
        if (Cigar || MD) Ops_Cigar_MD(Ops, Start, Cigar, MD);
        return s;
    }
    return -1;
}

// The gaps of a BAM CIGAR.
int Cigar_Gaps(const std::vector<uint32_t>& Cigar) {
    int N = 0;
    for (uint32_t c : Cigar) N += bam_cigar_op(c) == BAM_CINS || bam_cigar_op(c) == BAM_CDEL;
    return N;
}

// --edit: the fewest-change alignment in a window (Edit_Align_LV, or with --max-gaps the fewest
// within that many gaps), as Edit_Align_LV returns: the changes, K + 1, or -2.
int Fewest_Changes(const uint64_t* W, int L, long G, int Slack, long& Start, std::vector<uint32_t>* Cigar, std::string* MD) {
    if (!Edit_Max_Gaps) return Edit_Align_LV(W, L, G, Slack, Edit_Limit, Start, Cigar, MD);
    // Edit_Align_LV's alignment when it keeps to the gaps (none has fewer changes); else the
    // layered search for the fewest within them.
    static thread_local std::vector<uint32_t> Own_Cigar;
    std::vector<uint32_t>* C_Out = Cigar ? Cigar : &Own_Cigar;
    C_Out->clear();
    const int LV = Edit_Align_LV(W, L, G, Slack, Edit_Limit, Start, C_Out, MD);
    if (LV == -2 || LV > Edit_Limit) return LV;
    if (Cigar_Gaps(*C_Out) <= Edit_Max_Gaps) return LV;
    C_Out->clear();
    if (MD) MD->clear();
    int Edits = 0;
    const int C = Edit_Align_WFA_G(W, L, G, Slack, Edit_Limit, Edit_Limit, 1, 0, 1, 1, Edit_Max_Gaps, Start, Edits, C_Out, MD);
    return C == -2 ? -2 : C < 0 ? Edit_Limit + 1 : C;
}

// --score: a window's alignment cheaper than Cap + 1, by the scheme's costs (Edit_Align_WFA, or
// with --max-gaps Edit_Align_WFA_G); -1 when there is none.
int Cheapest(const uint64_t* W, int L, long G, int Slack, int Cap, long& Start, int& Edits, std::vector<uint32_t>* Cigar,
             std::string* MD) {
    if (!Edit_Max_Gaps) return Edit_Align_WFA(W, L, G, Slack, Edit_Limit, Cap, Start, Edits, Cigar, MD);
    return Edit_Align_WFA_G(W, L, G, Slack, Edit_Limit, Cap, Score_A, Score_O, Score_EI, Score_ED, Edit_Max_Gaps, Start, Edits,
                            Cigar, MD);
}


// --score with -m: the cheapest cost in a hit's window (as Encode_Sam_Edit finds it): the
// fewest-change alignment's, or a cheaper one by Edit_Align_WFA; 255 when none is within -n.
int Edit_Window_Cost(const uint64_t* W, const char* Read, int L, long G, int Slack) {
    long Start;
    static thread_local std::vector<uint32_t> Cigar;
    Cigar.clear();
    int C = Fewest_Changes(W, L, G, Slack, Start, &Cigar, nullptr);
    if (C == -2) {
        Cigar.clear();
        C = Edit_Align(Read, L, G, Slack, Edit_Limit, Start, &Cigar, nullptr);
        if (Edit_Max_Gaps && Cigar_Gaps(Cigar) > Edit_Max_Gaps) C = Edit_Limit + 1;
    }
    if (C > Edit_Limit) return 255;
    int Cost = Score_Cost(Cigar, C), Edits;
    if (Use_Edit_WFA && Cost > Score_Least(C)) {
        const int Cheaper = Cheapest(W, L, G, Slack, Cost - 1, Start, Edits, nullptr, nullptr);
        if (Cheaper >= 0) Cost = Cheaper;
    }
    return std::min(Cost, 255);
}

// --edit: EDIT_LV_OUT=0 aligns candidates by the DP instead of Edit_Align_LV (for measuring).
bool Use_Edit_LV_Out = !std::getenv("EDIT_LV_OUT") || std::atoi(std::getenv("EDIT_LV_OUT")) != 0;

// --edit-best: every candidate's window is aligned for its best alignment; without it, a
// gap-free candidate whose diagonal holds no more mismatches than its own changes is
// reported on that diagonal as it is (Encode_Sam_Edit).
bool Use_Edit_Best = false;


// --edit: EDIT_EXACT_OUT=0 aligns every candidate by DP (for measuring).
bool Use_Edit_Exact_Out = !std::getenv("EDIT_EXACT_OUT") || std::atoi(std::getenv("EDIT_EXACT_OUT")) != 0;

unsigned long Encode_Sam_Edit(const Sam_Output& S, Sam_Encoder& E, const std::string& Id, const std::string& Seq_Text,
                              const std::string& Qual, std::string_view Codes, const std::vector<Sam_Candidate>& Candidates,
                              unsigned MaxHits, const unsigned* Decoded, std::size_t Count) {
    struct Aln {
        int Strand, Changes, Cost = 0;  // Cost: --score's, of this alignment (Score_Cost)
        long Start;
        std::vector<uint32_t> Cigar;
        std::string MD;
    };
    static thread_local std::vector<Aln> All;
    All.clear();
    const int L = static_cast<int>(Codes.size());
    std::string Read[2];
    Read[0].assign(Codes.data(), Codes.size());
    Read[1].resize(L);
    for (int i = 0; i < L; i++) Read[1][L - 1 - i] = static_cast<char>(3 - Codes[i]);
    std::size_t Next = 0;
    // Windows aligned, by centre (slack), and windows answered gap-free (slack, changes): a later
    // candidate inside a window aligned could only find the same; inside a gap-free one, with
    // no fewer own changes, it could only report as many. Ordered by centre, so that only the
    // windows within the widest slack of a candidate are looked at: a read with very many
    // candidates (a repeat under -m 0) costs n log n, not n^2.
    static thread_local std::multimap<long, int> Seen[2];
    static thread_local std::multimap<long, std::pair<int, int>> Fast[2];
    int Widest[2] = {0, 0};
    Seen[0].clear();
    Seen[1].clear();
    Fast[0].clear();
    Fast[1].clear();
    uint64_t Packed[2][MAXTAG / 32 + 1];
    const bool Packable[2] = {Pack_Read(Read[0], Packed[0]), Pack_Read(Read[1], Packed[1])};
    static thread_local std::vector<char> Ops;
    auto Try = [&](int Strand, long G, int Gap, bool Exact, int Own) {
        const int Need = Edit_Limit + std::abs(Gap) + 1;
        const int Slack = Need + Edit_Limit;
        // Every alignment of this window (each aligner keeps read base i on a diagonal in
        // [-K, 2 Slack + K] from G - Slack) covers [G + Slack + K, G - Slack - K + L); with K more
        // margin either side: when that holds a reference N, no record can come of the window
        // (Map.Place refuses it), so it is not aligned. A poly-G (poly-C) read matches every
        // base of a reference N run (stored as C): millions of candidates, none reportable.
        const long Core_Lo = G + Slack + 2 * Edit_Limit, Core_Hi = G - Slack - 2 * Edit_Limit + L;
        if (Core_Lo >= 0 && Core_Lo < Core_Hi && S.Map.Covers_N(static_cast<uint64_t>(Core_Lo), static_cast<uint64_t>(Core_Hi)))
            return;
        for (auto it = Seen[Strand].lower_bound(G - Widest[Strand]); it != Seen[Strand].end() && it->first <= G + Widest[Strand]; ++it)
            if (G - Need >= it->first - it->second && G + Need <= it->first + it->second) return;
        for (auto it = Fast[Strand].lower_bound(G - Widest[Strand]); it != Fast[Strand].end() && it->first <= G + Widest[Strand]; ++it)
            if (Own >= it->second.second && G - Need >= it->first - it->second.first && G + Need <= it->first + it->second.first) return;
        Widest[Strand] = std::max(Widest[Strand], Slack);
        Aln A;
        A.Strand = Strand;
        // Without --edit-best, a gap-free candidate whose diagonal has no more mismatches than
        // its own changes is reported there as it is: an alignment within -n, no worse than
        // the one the search found (Own is that one's count, or a lower bound of it).
        if (!Exact && !Use_Edit_Best && Gap == 0 && Packable[Strand] && G >= 0 && G + L + 64 <= static_cast<long>(Text_Length)) {
            const int H = static_cast<int>(Genome_Mismatches(static_cast<unsigned long>(G), 0, L, Packed[Strand]));
            // --score: only while no gap could be cheaper (a gap costs at least O + E).
            if (H <= Own && H <= Edit_Limit && (!Use_Score || Score_A * H <= Score_O + std::min(Score_EI, Score_ED))) {
                Ops.assign(static_cast<std::size_t>(L), 'M');
                for (int W = 0; W * 32 < L; W++)
                    for (uint64_t Bits = Mismatch_Bits(Genome_Word(static_cast<unsigned long>(G) + W * 32), W, 0, std::min(L - W * 32, 32), Packed[Strand]); Bits;) {
                        const int K = (__builtin_clzll(Bits) - 1) / 2;
                        Ops[static_cast<std::size_t>(W * 32 + K)] = 'X';
                        Bits &= ~(1ULL << (62 - 2 * K));
                    }
                A.Changes = H;
                A.Start = G;
                Ops_Cigar_MD(Ops, G, &A.Cigar, &A.MD);
                All.push_back(std::move(A));
                Fast[Strand].emplace(G, std::make_pair(Slack, H));
                return;
            }
        }
        Seen[Strand].emplace(G, Slack);
        // A candidate the search found exact: its best alignment is the window's first exact
        // start, which is the DP's choice too (no changes means no gaps, and ties go to the
        // smallest end). None found (it should not happen): the DP.
        if (Exact && Use_Edit_Exact_Out && Packable[Strand] && G - Slack >= 0 && G + Slack + L + 64 <= static_cast<long>(Text_Length))
            for (long g = G - Slack; g <= G + Slack; g++)
                if (Exact_At(Packed[Strand], L, g)) {
                    A.Changes = 0;
                    A.Start = g;
                    A.Cigar.assign(1, bam_cigar_gen(L, BAM_CMATCH));
                    A.MD = std::to_string(L);
                    All.push_back(std::move(A));
                    return;
                }
        // --score: the window's cheapest alignment, by cost at alignment time. The locus is
        // reported only if it has an alignment within -n changes, as without --score: the
        // fewest-change one (Edit_Align_LV) decides, and its cost bounds the search. When that
        // cost is the least any alignment with as many changes can have, it is the cheapest;
        // otherwise Edit_Align_WFA looks for a cheaper one (which may use more than -n changes:
        // a long gap costing less; it is reported as it is).
        if (Use_Score && Use_Edit_WFA && Packable[Strand]) {
            const int C = Fewest_Changes(Packed[Strand], L, G, Slack, A.Start, &A.Cigar, &A.MD);
            if (C != -2) {
                if (C > Edit_Limit) return;
                A.Changes = C;
                const int Cost = Score_Cost(A.Cigar, C);
                if (Cost > Score_Least(C)) {
                    Aln B;
                    B.Strand = Strand;
                    int Edits = 0;
                    if (Cheapest(Packed[Strand], L, G, Slack, Cost - 1, B.Start, Edits, &B.Cigar, &B.MD) >= 0) {
                        B.Changes = Edits;
                        A = std::move(B);
                    }
                }
                All.push_back(std::move(A));
                return;
            }
        }
        if (Use_Edit_LV_Out && Packable[Strand]) {
            const int C = Fewest_Changes(Packed[Strand], L, G, Slack, A.Start, &A.Cigar, &A.MD);
            if (C != -2) {
                A.Changes = C;
                if (C <= Edit_Limit) All.push_back(std::move(A));
                return;
            }
        }
        A.Changes = Edit_Align(Read[Strand].data(), L, G, Slack, Edit_Limit, A.Start, &A.Cigar, &A.MD);
        if (A.Changes <= Edit_Limit && !(Edit_Max_Gaps && Cigar_Gaps(A.Cigar) > Edit_Max_Gaps)) All.push_back(std::move(A));
    };
    for (const Sam_Candidate& C : Candidates) {
        const Out_Hit& h = *C.Hit;
        if (Hit_Has_Pos(h)) {
            Try(C.Strand, static_cast<long>(h.Pos()), h.Gap, h.Mismatches == 0 && h.Gap == 0, h.Mismatches);
            continue;
        }
        const unsigned long Last = h.Last();
        for (unsigned long Row = h.Start; Row <= Last && Next < Count; Row++) {
            const long Sa = Decoded[Next++];
            Try(C.Strand, C.Forward_Index ? Sa : static_cast<long>(Text_Length) - (L + h.Gap) - Sa, h.Gap, h.Mismatches == 0 && h.Gap == 0,
                h.Mismatches);
        }
    }
    std::sort(All.begin(), All.end(), [](const Aln& a, const Aln& b) {
        return a.Strand != b.Strand ? a.Strand < b.Strand : a.Start != b.Start ? a.Start < b.Start : a.Changes < b.Changes;
    });
    if (Use_Score)
        for (Aln& A : All) A.Cost = Score_Cost(A.Cigar, A.Changes);
    // The order records rank in: fewest changes, or with --score lowest cost (then fewest changes).
    auto Better = [](const Aln* a, const Aln* b) {
        return Use_Score ? (a->Cost != b->Cost ? a->Cost < b->Cost : a->Changes < b->Changes) : a->Changes < b->Changes;
    };
    std::vector<const Aln*> Kept;  // one per locus
    for (std::size_t i = 0; i < All.size();) {
        std::size_t j = i;
        const Aln* Best = &All[i];
        while (j < All.size() && All[j].Strand == All[i].Strand && All[j].Start - All[i].Start <= Edit_Limit) {
            if (Better(&All[j], Best)) Best = &All[j];
            j++;
        }
        Kept.push_back(Best);
        i = j;
    }
    if (Edit_Strata >= 0 && !Kept.empty()) {  // --strata: the best stratum and x more
        int Top = Kept[0]->Changes;
        for (const Aln* A : Kept) Top = std::min(Top, A->Changes);
        Kept.erase(std::remove_if(Kept.begin(), Kept.end(), [&](const Aln* A) { return A->Changes > Top + Edit_Strata; }), Kept.end());
    }
    std::stable_sort(Kept.begin(), Kept.end(), [&](const Aln* a, const Aln* b) {
        if (Better(a, b) || Better(b, a)) return Better(a, b);
        return a->Strand < b->Strand;
    });
    struct Record {
        int Tid;
        int64_t Pos;
        const Aln* A;
    };
    std::vector<Record> Records;
    for (const Aln* A : Kept) {
        if (MaxHits && Records.size() >= MaxHits) break;
        long Ref = 0;
        for (uint32_t c : A->Cigar)
            if (bam_cigar_op(c) != BAM_CINS) Ref += bam_cigar_oplen(c);
        int Tid;
        int64_t Pos;
        if (S.Map.Place(static_cast<uint64_t>(A->Start), static_cast<int>(Ref), Tid, Pos)) Records.push_back({Tid, Pos, A});
    }
    if (!S.Write) return Records.size();
    const std::string Name = Id.substr(0, Id.find_first_of(" \t"));
    if (Records.empty()) {
        E.Unmapped(Name, Seq_Text, Qual);
        return 0;
    }
    std::string Seq[2], Qual_Of[2];
    Seq[0].resize(L);
    Seq[1].resize(L);
    for (int i = 0; i < L; i++) {
        Seq[0][i] = "ACGT"[static_cast<unsigned char>(Codes[i])];
        Seq[1][L - 1 - i] = "TGCA"[static_cast<unsigned char>(Codes[i])];
    }
    Qual_Of[0] = Qual.size() == static_cast<std::size_t>(L) ? Qual : std::string();
    Qual_Of[1] = std::string(Qual_Of[0].rbegin(), Qual_Of[0].rend());
    for (std::size_t k = 0; k < Records.size(); k++) {
        const Record& R = Records[k];
        const uint16_t Flag = (R.A->Strand ? BAM_FREVERSE : 0) | (k ? BAM_FSECONDARY : 0);
        const int32_t Score = Score_M * L - R.A->Cost;
        E.Mapped_Edit(Name, Flag, R.Tid, R.Pos, Seq[R.A->Strand], Qual_Of[R.A->Strand], R.A->Cigar, R.A->Changes, R.A->MD,
                      static_cast<int>(Records.size()), Use_Score ? &Score : nullptr);
    }
    return Records.size();
}

unsigned long Encode_Sam_Read(const Sam_Output& S, Sam_Encoder& E, const std::string& Id, const std::string& Seq_Text, const std::string& Qual,
                             std::string_view Codes, const std::vector<Sam_Candidate>& Candidates, unsigned MaxHits,
                             const unsigned* Decoded, std::size_t Count) {
    if (Use_Edit) return Encode_Sam_Edit(S, E, Id, Seq_Text, Qual, Codes, Candidates, MaxHits, Decoded, Count);
    struct Record {
        int Tid, Strand;
        int64_t Pos;
        const Out_Hit* Hit;
    };
    static thread_local std::vector<Record> Records;
    Records.clear();
    const int L = static_cast<int>(Codes.size());
    std::size_t Next = 0, Locations = 0;
    auto Add = [&](const Sam_Candidate& C, uint64_t G) {
        int Tid;
        int64_t Pos;
        if (S.Map.Place(G, L, Tid, Pos)) Records.push_back({Tid, C.Strand, Pos, C.Hit});
        return MaxHits && ++Locations >= MaxHits;
    };
    for (const Sam_Candidate& C : Candidates) {
        const Out_Hit& h = *C.Hit;
        if (Hit_Has_Pos(h)) {
            if (Add(C, h.Pos())) break;
            continue;
        }
        bool Full = false;
        const unsigned long Last = h.Last();
        for (unsigned long Row = h.Start; Row <= Last && !Full && Next < Count; Row++) {
            const unsigned Sa = Decoded[Next++];
            Full = Add(C, C.Forward_Index ? Sa : Text_Length - L - Sa);
        }
        if (Full) break;
    }
    if (!S.Write) return Records.size();
    const std::string Name = Id.substr(0, Id.find_first_of(" \t"));
    if (Records.empty()) {
        E.Unmapped(Name, Seq_Text, Qual);
        return 0;
    }
    std::string Seq[2], Qual_Of[2];
    Seq[0].resize(L);
    Seq[1].resize(L);
    for (int i = 0; i < L; i++) {
        Seq[0][i] = "ACGT"[static_cast<unsigned char>(Codes[i])];
        Seq[1][L - 1 - i] = "TGCA"[static_cast<unsigned char>(Codes[i])];
    }
    Qual_Of[0] = Qual.size() == static_cast<std::size_t>(L) ? Qual : std::string();
    Qual_Of[1] = std::string(Qual_Of[0].rbegin(), Qual_Of[0].rend());
    std::vector<std::pair<int, int>> Mismatches;
    for (std::size_t k = 0; k < Records.size(); k++) {
        const Record& R = Records[k];
        Mismatches.clear();
        for (int i = 0; i < R.Hit->Mismatches && i < MAX_MISMATCHES_BOUND; i++)
            Mismatches.push_back({R.Hit->Mismatch_Pos[i], static_cast<int>(R.Hit->Mismatch_Char >> (2 * i) & 3)});
        const uint16_t Flag = (R.Strand ? BAM_FREVERSE : 0) | (k ? BAM_FSECONDARY : 0);
        E.Mapped(Name, Flag, R.Tid, R.Pos, Seq[R.Strand], Qual_Of[R.Strand], Mismatches, static_cast<int>(Records.size()));
    }
    return Records.size();
}

// The threads of Run_Batched (-t): Run(Job) calls Job(t) on each of the Size() threads
// (the caller is thread 0) and returns when all have finished. At_Exit runs on each
// worker as it ends (the stats builds add its counts to the main thread's).
class Thread_Pool {
public:
    Thread_Pool(unsigned Count, std::function<void()> At_Exit) {
        for (unsigned t = 1; t < Count; t++)
            Threads.emplace_back([this, t, At_Exit] {
                Work(t);
                At_Exit();
            });
    }
    ~Thread_Pool() {
        {
            std::lock_guard<std::mutex> Lock(Mutex);
            Stop = true;
        }
        Wake.notify_all();
        for (std::thread& T : Threads) T.join();
    }
    unsigned Size() const { return static_cast<unsigned>(Threads.size()) + 1; }

    void Run(const std::function<void(unsigned)>& Job) {
        if (Threads.empty()) {
            Job(0);
            return;
        }
        {
            std::lock_guard<std::mutex> Lock(Mutex);
            Current = &Job;
            Pending = static_cast<unsigned>(Threads.size());
            Generation++;
        }
        Wake.notify_all();
        Job(0);
        std::unique_lock<std::mutex> Lock(Mutex);
        Done.wait(Lock, [&] { return Pending == 0; });
    }

private:
    void Work(unsigned t) {
        unsigned long Seen = 0;
        for (;;) {
            const std::function<void(unsigned)>* Job;
            {
                std::unique_lock<std::mutex> Lock(Mutex);
                Wake.wait(Lock, [&] { return Stop || Generation != Seen; });
                if (Stop) return;
                Seen = Generation;
                Job = Current;
            }
            (*Job)(t);
            std::lock_guard<std::mutex> Lock(Mutex);
            if (--Pending == 0) Done.notify_one();
        }
    }

    std::vector<std::thread> Threads;
    std::mutex Mutex;
    std::condition_variable Wake, Done;
    const std::function<void(unsigned)>* Current = nullptr;
    unsigned Pending = 0;
    unsigned long Generation = 0;
    bool Stop = false;
};

// A block of records as read, not yet checked or encoded (Run_Batched).
struct Input_Block {
    std::vector<std::string> Ids, Seqs, Quals;
    unsigned N = 0;
    bool More = true;     // false: the input ended in this block
    double Seconds = 0;   // reading it
};

// Reads the blocks in turn. With Ahead, a thread of its own reads the next block into
// a second buffer while the caller works on the one Next returned (double buffering);
// otherwise Next reads it. Next returns null once the input has ended; the block it
// returned before stays valid until it is called again.
class Block_Reader {
public:
    Block_Reader(Read_File& In, unsigned Size, bool Qual, bool Ahead) : In(In), Qual(Qual) {
        if (Ahead) In.Inflate_Ahead();
        for (Input_Block& B : Blocks) {
            B.Ids.resize(Size);
            B.Seqs.resize(Size);
            B.Quals.resize(Qual ? Size : 0);
        }
        if (Ahead) Thread = std::thread([this] { Read_Ahead(); });
    }
    ~Block_Reader() {
        {
            std::lock_guard<std::mutex> Lock(Mutex);
            Stop = true;
        }
        Changed.notify_all();
        if (Thread.joinable()) Thread.join();
    }

    const Input_Block* Next() {
        if (!Thread.joinable()) {
            if (Ended) return nullptr;
            Read(Blocks[0]);
            Ended = !Blocks[0].More;
            return &Blocks[0];
        }
        std::unique_lock<std::mutex> Lock(Mutex);
        Changed.wait(Lock, [&] { return Filled > Taken || Ended; });
        if (Filled == Taken) return nullptr;
        const Input_Block* B = &Blocks[Taken % 2];
        Taken++;  // the block before it is free
        Changed.notify_all();
        return B;
    }

private:
    void Read(Input_Block& B) {
        const auto Start = std::chrono::steady_clock::now();
        B.N = 0;
        while (B.N < B.Ids.size() && (B.More = ReadNextRecord(In, B.Ids[B.N], B.Seqs[B.N], Qual ? &B.Quals[B.N] : nullptr)))
            B.N++;
        B.Seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - Start).count();
    }

    void Read_Ahead() {
        for (unsigned long I = 0;; I++) {
            {  // block I's buffer is free once block I - 1 has been taken
                std::unique_lock<std::mutex> Lock(Mutex);
                Changed.wait(Lock, [&] { return Stop || I < 2 || Taken >= I; });
                if (Stop) return;
            }
            Read(Blocks[I % 2]);
            std::lock_guard<std::mutex> Lock(Mutex);
            Filled++;
            Ended = !Blocks[I % 2].More;
            Changed.notify_all();
            if (Ended) return;
        }
    }

    Read_File& In;
    const bool Qual;
    Input_Block Blocks[2];
    std::thread Thread;
    std::mutex Mutex;
    std::condition_variable Changed;
    unsigned long Filled = 0, Taken = 0;  // blocks read, and returned by Next
    bool Ended = false, Stop = false;
};

// Reads the records in blocks, searches each
// block with Batch_Exact (-n 0, or reads too short to split into halves) or the -n k
// program (Batch_One_Mismatch ... Batch_Five_Mismatch, Batch_Both_Strands) and writes
// its lines in input order. Encoding the
// reads counts as input here. Returns false on an unsupported read length.
// With sam, writes SAM/BAM records instead (Encode_Sam_Read, Sam_Writer::Write). The reverse complements of
// the block's reads, if searched, follow the reads: one lane searches both strands of a
// read in zig-zag order (Batch_Both_Strands); the exact search takes them as more reads.
// With Threads > 1, a block holds 2 * Threads chunks of reads, which the threads take in
// turn to search (each with its own lanes and Batch_Chooser); then each thread formats
// (or, for SAM/BAM, decodes) a contiguous part of the block, and the main thread writes
// the parts in order. Before the search, each thread checks and encodes its part of the
// block's reads, and a reader thread (Block_Reader) reads the next block meanwhile. The
// output does not depend on Threads. inputSeconds: waiting for the reader, and encoding;
// readSeconds: the reading itself (overlapped with the rest when Threads > 1, and part of
// inputSeconds otherwise).
std::string Batch_Report;  // the lanes used, for --timing (Run_Batched)

bool Run_Batched(Read_File& in, std::ostream& out, unsigned B, unsigned Threads, int maxMismatches,
                 unsigned maxHits, bool quiet, uint64_t& records, uint64_t& reportedHits, double& tableBuildSeconds,
                 double& inputSeconds, double& readSeconds, double& searchSeconds, double& outputSeconds,
                 Sam_Output* sam = nullptr) {
    using Clock = std::chrono::steady_clock;
#ifdef BATMAN_BATCH_BLOCK
    constexpr unsigned CHUNK = BATMAN_BATCH_BLOCK;
#else
    constexpr unsigned CHUNK = 4096;
#endif
    const unsigned BLOCK = Threads > 1 ? 2 * Threads * CHUNK : CHUNK;
    // SAM/BAM output: the rows decoded and encoded at once, at most (a round, below; one read
    // with more is a round of its own). About 400 bytes of output each: all hits of a block in
    // repeats at high -n otherwise held tens of GB. BATMIS_OUT_ROWS overrides it (for measuring).
    const std::size_t Out_Rows = std::getenv("BATMIS_OUT_ROWS") ? std::strtoull(std::getenv("BATMIS_OUT_ROWS"), nullptr, 10)
                                                                 : std::size_t(2) << 20;
    const unsigned strands = sam && sam->Reverse ? 2 : 1;  // searched copies of each read
#ifdef BATMAN_BATCH_STATS
    Batch_Stats_Counts* const mainBatch = &Batch_Stats;
    Decode_Stats_Counts* const mainDecode = &Decode_Stats;
    std::mutex statsMutex;
    auto atExit = [&] {
        std::lock_guard<std::mutex> Lock(statsMutex);
        mainBatch->Add(Batch_Stats);
        mainDecode->Add(Decode_Stats);
    };
#else
    auto atExit = [] {};
#endif
    Thread_Pool pool(Threads, atExit);
    std::vector<Batch_Chooser> choosers(Threads);  // B = 0: --batch auto
    Block_Reader reader(in, BLOCK, sam != nullptr, Threads > 1);
    std::vector<unsigned char> searched(BLOCK);  // valid read of the right length
    std::vector<unsigned> slot(BLOCK);            // its place among the searched reads
    std::vector<SARange> ranges(strands * BLOCK);
    std::vector<unsigned char> found(strands * BLOCK);
    std::vector<ForwardResults> noResults;  // Batch_Search writes outLists instead
    std::vector<Out_List> outLists(2 * strands * BLOCK);  // -n 1 to 7: each read's RL_EXACT and RL_HITS hits
    std::vector<Out_Hit> exactHits(sam ? strands * BLOCK : 0);  // -n 0: each read's range, as output reads it
    std::vector<unsigned long> readHits(strands * BLOCK);
    // SAM/BAM: each read's hits in output order (built for the output round it is in), and
    // the SA rows decoded for them (in its thread's share).
    std::vector<std::vector<Sam_Candidate>> candidates(sam ? BLOCK : 0);
    std::vector<std::size_t> decodeBegin(sam ? BLOCK : 0), decodeCount(sam ? BLOCK : 0), candidateCount(sam ? BLOCK : 0);
    struct Part {  // a thread's part of the block's output
        std::vector<Sam_Candidate> scratch;  // a read's candidates, counted before its round
        std::vector<Sa_Request> decodeRequests;
        std::vector<const Sam_Candidate*> origins;  // the current read's requests' candidates
        std::vector<unsigned> decoded;
        std::string lines;
        Sam_Encoder records;  // SAM/BAM: the part's records
        uint64_t hits = 0;
    };
    std::vector<Part> parts(Threads);
    std::vector<unsigned> partReads(Threads);  // searched reads in each part
    std::string reads;  // codes of the searched reads, back to back
    bool initialized = false;
    for (;;) {
        const auto waitStart = Clock::now();
        const Input_Block* block = reader.Next();
        if (!block) break;
        const unsigned n = block->N;
        const std::vector<std::string>& ids = block->Ids;
        const std::vector<std::string>& seqs = block->Seqs;  // the reads as given
        const std::vector<std::string>& quals = block->Quals;
        records += n;
        readSeconds += block->Seconds;
        double tableSeconds = 0;
        if (!initialized && n) {
            STRINGLENGTH = static_cast<int>(seqs[0].size());
            if (STRINGLENGTH <= 0 || STRINGLENGTH >= MAXTAG) {
                std::fprintf(stderr, "Unsupported read length: %d\n", STRINGLENGTH);
                return false;
            }
            const auto tableStart = Clock::now();
            Build_Tables(revfmi);
            if (sam) Setup_N_Rows(sam->Map, STRINGLENGTH - (Use_Edit ? Edit_Limit : 0));
            tableSeconds = std::chrono::duration<double>(Clock::now() - tableStart).count();
            tableBuildSeconds += tableSeconds;
            initialized = true;
        }
        // Thread t's part of the block: records [Part_Begin(t), Part_Begin(t + 1)).
        auto Part_Begin = [&](unsigned t) { return static_cast<unsigned>(uint64_t(n) * t / Threads); };
        // A read is searched if it has the first read's length and only ACGT (any case);
        // its codes go to reads at its place among the searched reads (slot), and with
        // strands == 2 its reverse complement's at count + slot.
        const std::size_t L = static_cast<std::size_t>(STRINGLENGTH);
        pool.Run([&](unsigned t) {
            unsigned c = 0;
            for (unsigned j = Part_Begin(t); j < Part_Begin(t + 1); j++) {
                const std::string& seq = seqs[j];
                bool valid = seq.size() == L;
                for (std::size_t i = 0; i < L && valid; i++) valid = Base_Codes[static_cast<unsigned char>(seq[i])] >= 0;
                searched[j] = valid;
                c += valid;
            }
            partReads[t] = c;
        });
        unsigned count = 0;
        for (unsigned t = 0; t < Threads; t++) {
            const unsigned c = partReads[t];
            partReads[t] = count;  // the part's first slot
            count += c;
        }
        reads.resize(strands * count * L);
        pool.Run([&](unsigned t) {
            unsigned r = partReads[t];
            for (unsigned j = Part_Begin(t); j < Part_Begin(t + 1); j++) {
                slot[j] = r;
                if (!searched[j]) continue;
                char* code = &reads[r * L];
                const char* seq = seqs[j].data();
                for (std::size_t i = 0; i < L; i++) code[i] = Base_Codes[static_cast<unsigned char>(seq[i])];
                if (strands == 2) {
                    char* rc = &reads[(count + r) * L];
                    for (std::size_t i = 0; i < L; i++) rc[i] = static_cast<char>(3 - code[L - 1 - i]);
                }
                r++;
            }
        });
        inputSeconds += std::chrono::duration<double>(Clock::now() - waitStart).count() - tableSeconds;
        if (!initialized) continue;  // no reads yet

        const bool oneMismatch = maxMismatches >= 1 && STRINGLENGTH / 2 > LOOKUPSIZE;
        const auto searchStart = Clock::now();
        // The block's search: the -n k program (both strands of a read in one lane, zig-zag)
        // or the exact search (each strand a read), in chunks (one with a single thread).
        const bool zigZag = oneMismatch && strands == 2;
        const unsigned units = zigZag ? count : strands * count;
        const unsigned chunk = Threads > 1 ? CHUNK : std::max(units, 1U);
        auto Search_Range = [&](unsigned First, unsigned Last, unsigned Lanes) {
            if (oneMismatch)
                Batch_Search(reads.data(), units, STRINGLENGTH, Lanes, maxHits,
                             zigZag ? Zig_Zag_Program(maxMismatches) : Program_Of(maxMismatches), &noResults, &readHits,
                             nullptr, nullptr, zigZag, First, Last, &outLists);
            else
                Batch_Search(reads.data(), units, STRINGLENGTH, Lanes, 0, Program_Of(0), nullptr, nullptr, &ranges, &found,
                             false, First, Last);
        };
        std::atomic<unsigned> nextChunk{0};
        pool.Run([&](unsigned t) {
            for (unsigned first; (first = nextChunk.fetch_add(chunk)) < units;) {
                const unsigned last = std::min(units, first + chunk);
                if (B) Search_Range(first, last, B);
                else choosers[t].Run(first, last, Search_Range);
            }
        });
        searchSeconds += std::chrono::duration<double>(Clock::now() - searchStart).count();

        const auto outputStart = Clock::now();
        if (sam) {
            // Each read's hits in output order (Sam_Candidates) and the number of rows to decode
            // for them (Sam_Requests), counted first. Then the block is written in rounds of
            // consecutive reads whose rows and candidates sum to at most Out_Rows (a read with
            // more is a round of its own): each round's reads are split among the threads, which
            // build their candidates again, decode their rows together (Sa_Decode) and encode
            // their records, and the main thread writes the shares in order. One round covers
            // the block unless its hits are many (all hits in repeats, high -n): the output
            // held at once is then bounded, not the whole block's.
            auto Build_Candidates = [&](unsigned j, std::vector<Sam_Candidate>& Out) {
                Out.clear();
                if (oneMismatch) {
                    const Out_List* res[2] = {nullptr, nullptr};
                    const Hit_Stage* stages[2] = {Stages_Of(maxMismatches), Stages_Of(maxMismatches)};
                    for (unsigned s = 0; s < strands; s++) res[s] = &outLists[2 * (s * count + slot[j])];
                    Sam_Candidates(res, stages, Out);
                } else {
                    for (unsigned s = 0; s < strands; s++) {
                        const std::size_t at = s * count + slot[j];
                        if (found[at] && ranges[at].Start) Out.push_back({0, static_cast<int>(s), &exactHits[at], false});
                    }
                }
                if (N_Rows_Drop)  // ranges wholly in N runs: none can be reported
                    Out.erase(std::remove_if(Out.begin(), Out.end(), In_N_Rows), Out.end());
            };
            pool.Run([&](unsigned t) {
                Part& p = parts[t];
                for (unsigned j = Part_Begin(t); j < Part_Begin(t + 1); j++) {
                    decodeCount[j] = candidateCount[j] = 0;
                    if (!searched[j]) continue;
                    if (!oneMismatch)
                        for (unsigned s = 0; s < strands; s++) {
                            const std::size_t at = s * count + slot[j];
                            if (found[at] && ranges[at].Start) exactHits[at] = To_Out_Hit(ranges[at]);
                        }
                    Build_Candidates(j, p.scratch);
                    p.decodeRequests.clear();
                    p.origins.clear();
                    decodeCount[j] = Sam_Requests(p.scratch, Use_Edit ? 0 : maxHits, 0, p.decodeRequests, p.origins);
                    candidateCount[j] = p.scratch.size();
                }
                Release_Ranges(p.scratch, 4096);
            });
            for (unsigned lo = 0; lo < n;) {
                unsigned hi = lo;
                for (std::size_t held = 0; hi < n && (hi == lo || held + decodeCount[hi] + candidateCount[hi] <= Out_Rows); hi++)
                    held += decodeCount[hi] + candidateCount[hi];
                // Thread t's share of the round: reads [Share(t), Share(t + 1)).
                auto Share = [&](unsigned t) { return lo + static_cast<unsigned>(uint64_t(hi - lo) * t / Threads); };
                pool.Run([&](unsigned t) {
                    Part& p = parts[t];
                    p.decodeRequests.clear();
                    std::size_t values = 0;
                    for (unsigned j = Share(t); j < Share(t + 1); j++) {
                        decodeBegin[j] = values;
                        if (!searched[j]) continue;
                        Build_Candidates(j, candidates[j]);
                        p.origins.clear();
                        Sam_Requests(candidates[j], Use_Edit ? 0 : maxHits, values, p.decodeRequests, p.origins);
                        values += decodeCount[j];
                    }
                    p.decoded.resize(values);
                    Sa_Decode(p.decodeRequests, p.decoded);
                    p.hits = 0;
                    if (sam->Write) sam->Writer.Start(p.records);
                    for (unsigned j = Share(t); j < Share(t + 1); j++) {
                        if (!searched[j]) {
                            if (sam->Write) p.records.Unmapped(ids[j].substr(0, ids[j].find_first_of(" \t")), seqs[j], quals[j]);
                            continue;
                        }
                        p.hits += Encode_Sam_Read(*sam, p.records, ids[j], seqs[j], quals[j],
                                                  std::string_view(reads.data() + static_cast<std::size_t>(slot[j]) * STRINGLENGTH, STRINGLENGTH),
                                                  candidates[j], maxHits, p.decoded.data() + decodeBegin[j], decodeCount[j]);
                        // Written: its lists keep no more than a few hits (they are reused block
                        // after block; kept whole, each held its largest read's).
                        Release_Ranges(candidates[j]);
                        if (oneMismatch)
                            for (unsigned s = 0; s < strands; s++)
                                for (unsigned k : {unsigned(RL_EXACT), unsigned(RL_HITS)})
                                    Release_Ranges(outLists[2 * (s * count + slot[j]) + k].hits, 32);
                    }
                });
                for (const Part& p : parts) {
                    reportedHits += p.hits;
                    if (sam->Write && !sam->Writer.Write(p.records)) {
                        std::fprintf(stderr, "Error writing the SAM/BAM output\n");
                        return false;
                    }
                }
                lo = hi;
            }
#ifdef BATMAN_BATCH_STATS
            Decode_Stats.Seconds += std::chrono::duration<double>(Clock::now() - outputStart).count();
#endif
            outputSeconds += std::chrono::duration<double>(Clock::now() - outputStart).count();
            continue;
        }

        pool.Run([&](unsigned t) {
            std::string& lines = parts[t].lines;
            uint64_t& partHits = parts[t].hits;
            lines.clear();
            partHits = 0;
            for (unsigned j = Part_Begin(t); j < Part_Begin(t + 1) && oneMismatch; j++) {
                unsigned long hits = 0;
                if (searched[j]) {
                    const Out_List* r = &outLists[2 * static_cast<std::size_t>(slot[j])];
                    const std::size_t at = lines.size();
                    hits = Format_Hits(ids[j], r, Stages_Of(maxMismatches), readHits[slot[j]], maxHits, lines);
                    if (quiet) lines.resize(at);
                }
                partHits += hits;
                if (!hits && !quiet) lines += ids[j] + "\tF\t0\t0\t0\n";
            }
            for (unsigned j = Part_Begin(t); j < Part_Begin(t + 1) && !oneMismatch; j++) {
                const SARange& range = ranges[slot[j]];
                if (!searched[j] || !found[slot[j]] || range.Start == 0) {
                    if (!quiet) lines += ids[j] + "\tF\t0\t0\t0\n";
                    continue;
                }
                unsigned long hitCount = range.Skip ? 1UL : (range.End >= range.Start ? (range.End - range.Start + 1UL) : 0UL);
                if (maxHits > 0 && hitCount > maxHits) hitCount = maxHits;
                partHits += hitCount;
                if (!quiet) lines += ids[j] + Hit_Text(To_Out_Hit(range), "F") + "\t" + std::to_string(hitCount) + "\n";
            }
        });
        for (const Part& p : parts) {
            reportedHits += p.hits;
            if (!quiet) out << p.lines;
        }
        outputSeconds += std::chrono::duration<double>(Clock::now() - outputStart).count();
    }
    if (B) {
        Batch_Report = "batch=" + std::to_string(B);
    } else if (Threads == 1) {
        Batch_Report = choosers[0].Report;
    } else {  // each thread's choice
        Batch_Report = "batch=auto:[";
        for (unsigned t = 0; t < Threads; t++)
            Batch_Report += (t ? "," : "") + (choosers[t].Chosen ? std::to_string(choosers[t].Chosen) : std::string("-"));
        Batch_Report += "]";
    }
    if (!B) std::fprintf(stderr, "%s\n", Auto_Profile(choosers).c_str());
    return true;
}

void Usage(const char* prog) {
    std::fprintf(stderr,
    "Usage: %s -q <reads.fa/fq[.gz]> -g <genome_prefix> [-n <0-7>] [-o <hits.txt>] [-m <maxhits>] [--no-ref] [--lookup <k>] [--batch <B|auto>] [-t <threads>] [--sam|--bam] [--forward-only] [--quiet|-Q] [--timing]\n"
        "  -q  the reads: FASTA or FASTQ, plain or gzip-compressed (- for stdin)\n"
        "  -n  maximum mismatches, 0-7 (default 0); 1 to 7 also need the forward index\n"
        "      <genome_prefix>.bwt/.fmv\n"
        "  -m  maximum hits per read (default 1, 0 = all)\n"
        "  --no-ref  do not load the SA samples (.sa) and packed genome (.pac); single-row\n"
        "            paths then walk the index to the end (less memory, slower)\n"
        "  --no-same-count  keep searching a half's seed cases after a seed is as rare as\n"
        "            the exact half, and RH's k|0 cases after RH is as rare as the\n"
        "            exact read (they then find no hits); for timing, same output\n"
        "            (see benchmark/same_count.md)\n"
        "  --known   locate single-row paths at the read's positions already located,\n"
        "            instead of walking them to a sampled row; same output. Faster only on\n"
        "            indexes whose SA samples are sparse (benchmark/known_positions.md)\n"
        "  --no-mmap  read the SA samples and packed genome into memory instead of mapping\n"
        "            them (mapping shares the page cache and loads faster)\n"
        "  --sam, --bam  write SAM / BAM (htslib; also chosen by an -o ending .sam / .bam;\n"
        "            stdout without -o): both strands, NM/MD/NH tags, hits on N runs or across\n"
        "            sequences dropped. Needs the SA samples (.sa) even with --no-ref, which\n"
        "            then records positions at sampled rows of single-row paths\n"
        "  --forward-only  SAM/BAM: search the reads as given, not their reverse complements\n"
        "  --switch-walk  index switches re-walk the seed in the other index (batmis1's\n"
        "            way) instead of reading it off the bidirectional range\n"
        "  --own-row  locate single rows from their own index's row only (batmis1's\n"
        "            way), not from either index's\n"
        "  --edit    edit (Levenshtein) distance: -n is the total of substitutions, insertions\n"
        "            and deletions; needs the reference and --sam/--bam (benchmark/edit_distance.md).\n"
        "            A hit whose diagonal holds no more mismatches than its own changes is\n"
        "            reported gap-free (pure mismatches), not realigned\n"
        "  --edit-best  --edit: report each locus's best alignment instead (fewest changes,\n"
        "            gaps leftmost), aligning every hit's window\n"
        "  --score [scheme]  --edit: rank alignments by an affine score, written as AS:i:\n"
        "            bwa-mem (default: match 1, mismatch 4, gap 6 + g), bowtie2 (0, 6, 5 + 3g),\n"
        "            bwa-aln (0, 3, 11 + 4g), minimap2 (2, 8, 12 + 2g), M,B,O,E (match M,\n"
        "            mismatch B, gap O + g*E) or A,O,E (no match score; the AS is then minus the\n"
        "            cost). Each locus gets its cheapest alignment; which loci, and -n, as before\n"
        "  --max-gaps G  --edit: alignments with at most G gaps (contiguous insertions or\n"
        "            deletions), 1-3 (default 0: any), as BWA-aln's -o; the search keeps to it too\n"
        "  --strata x  --edit: only hits with at most the read's fewest changes plus x\n"
        "            (the search stops past them; default: every hit within -n)\n"
        "  --lookup  depth k of the start-of-search tables, 3-14 (default 6): 8*4^k bytes\n"
        "            per index; deeper is faster once there are more than about 4^k/3 reads\n"
        "            (see benchmark/lookup_table.md)\n"
        "  --batch   search B reads at a time, 1-64, so that their memory accesses\n"
        "            overlap (default 16, or $BATMIS_BATCH). auto times B = 4, 8, 16\n"
        "            on the first reads, keeps the fastest and prints the times to\n"
        "            stderr: a check of the default on a new machine or workload\n"
        "            (see benchmark/prefetch_fix.md)\n"
        "  -t, --threads  search with N threads (default 1, 0 = all CPUs); the output\n"
        "            does not depend on N (see benchmark/threads.md)\n"
        "Output, one line per SA range or located hit:\n"
        "  exact:      query_id\tF\tSA_start\tSA_end\thit_count\n"
        "  1 or 2 mismatches: query_id\tF|B\tSA_start\tSA_end\thit_count\t1|2\n"
        "  F = range in the reverse index (rev<genome_prefix>), B = range in the forward index\n"
        "  P = located hit: query_id\tP\tpos\tpos\t1[\t1], pos = 0-based start in the genome\n"
        "  query_id\tF\t0\t0\t0 when a read has no hits\n",
        prog);
}

}  // namespace

// Worker threads need 3-4 MB of stack. A thread's default stack is the stack ulimit, but under
// `ulimit -s unlimited` (common on HPC nodes) glibc gives threads only 2 MB and every run with
// -t 2 or more crashed. Every thread gets 64 MB of (lazily committed) stack, whatever the limit.
static void Set_Thread_Stack() {
    pthread_attr_t Attr;
    if (pthread_attr_init(&Attr) != 0) return;
    if (pthread_attr_setstacksize(&Attr, size_t(64) << 20) == 0) pthread_setattr_default_np(&Attr);
    pthread_attr_destroy(&Attr);
}

int main(int argc, char** argv) {
    Set_Thread_Stack();
    std::string queryFile;
    std::string genomePrefix;
    std::string outputFile;
    unsigned maxHits = 1;
    int maxMismatches = 0;
    bool quiet = false;
    bool timing = false;
    bool useRef = true;
    int batchSize = DEFAULT_BATCH;  // --batch; 0: auto
    // "auto" or 1-MAX_BATCH, from --batch or $BATMIS_BATCH.
    auto Parse_Batch = [&](const char* Text, const char* From) {
        batchSize = std::strcmp(Text, "auto") == 0 ? 0 : std::atoi(Text);
        if (std::strcmp(Text, "auto") == 0 || (batchSize >= 1 && batchSize <= static_cast<int>(MAX_BATCH))) return true;
        std::fprintf(stderr, "%s must be auto or 1-%u\n", From, MAX_BATCH);
        return false;
    };
    if (const char* Env = std::getenv("BATMIS_BATCH"))
        if (!Parse_Batch(Env, "BATMIS_BATCH")) return 1;
    int threads = 1;    // -t; 0: all CPUs
    int samFormat = 0;  // 1 SAM, 2 BAM (--sam / --bam, or the -o extension)
    bool forwardOnly = false;

    for (int i = 1; i < argc; i++) {
        if (std::strcmp(argv[i], "-q") == 0 && i + 1 < argc) {
            queryFile = argv[++i];
        } else if (std::strcmp(argv[i], "-g") == 0 && i + 1 < argc) {
            genomePrefix = argv[++i];
        } else if (std::strcmp(argv[i], "-o") == 0 && i + 1 < argc) {
            outputFile = argv[++i];
        } else if (std::strcmp(argv[i], "--score") == 0) {
            // an optional scheme: the next argument if it is one, else bwa-mem
            const char* Scheme = "bwa-mem";
            if (i + 1 < argc && Score_Scheme(argv[i + 1])) Scheme = argv[++i];
            else if (i + 1 < argc && std::isdigit(static_cast<unsigned char>(argv[i + 1][0]))) Scheme = argv[++i];  // bad numbers
            if (!Score_Scheme(Scheme)) {
                std::fprintf(stderr, "--score takes bwa-mem (default), bowtie2, bwa-aln, minimap2, M,B,O,E or A,O,E\n");
                return 1;
            }
            Use_Edit = Use_Score = true;
        } else if (std::strcmp(argv[i], "--max-gaps") == 0 && i + 1 < argc) {
            Edit_Max_Gaps = std::atoi(argv[++i]);
            if (Edit_Max_Gaps < 0 || Edit_Max_Gaps > 3) {
                std::fprintf(stderr, "--max-gaps must be 0 (any) to 3\n");
                return 1;
            }
            Use_Edit = true;
            Search_Max_Gaps = std::getenv("EDIT_GAP_SEARCH") && std::atoi(std::getenv("EDIT_GAP_SEARCH")) != 0 ? Edit_Max_Gaps : 0;
        } else if (std::strcmp(argv[i], "--strata") == 0 && i + 1 < argc) {
            Edit_Strata = std::atoi(argv[++i]);
        } else if (std::strcmp(argv[i], "-m") == 0 && i + 1 < argc) {
            maxHits = static_cast<unsigned>(std::strtoul(argv[++i], nullptr, 10));
        } else if (std::strcmp(argv[i], "-n") == 0 && i + 1 < argc) {
            ++i;
            if (std::strlen(argv[i]) != 1 || argv[i][0] < '0' || argv[i][0] > '0' + MAX_MISMATCH_SEARCH) {
                Usage(argv[0]);
                return 1;
            }
            maxMismatches = argv[i][0] - '0';
        } else if (std::strcmp(argv[i], "--quiet") == 0 || std::strcmp(argv[i], "-Q") == 0) {
            quiet = true;
        } else if (std::strcmp(argv[i], "--timing") == 0) {
            timing = true;
        } else if (std::strcmp(argv[i], "--batch") == 0 && i + 1 < argc) {
            if (!Parse_Batch(argv[++i], "--batch")) return 1;
        } else if ((std::strcmp(argv[i], "-t") == 0 || std::strcmp(argv[i], "--threads") == 0) && i + 1 < argc) {
            threads = std::atoi(argv[++i]);
            if (threads < 0 || threads > 1024) {
                std::fprintf(stderr, "-t must be 0-1024\n");
                return 1;
            }
            if (threads == 0) threads = static_cast<int>(std::max(1U, std::thread::hardware_concurrency()));
        } else if (std::strcmp(argv[i], "--lookup") == 0 && i + 1 < argc) {
            LOOKUP_DEPTH = std::atoi(argv[++i]);
            if (LOOKUP_DEPTH < 3 || LOOKUP_DEPTH > 14) {
                std::fprintf(stderr, "--lookup must be 3-14\n");
                return 1;
            }
        } else if (std::strcmp(argv[i], "--no-ref") == 0) {
            useRef = false;
        } else if (std::strcmp(argv[i], "--known") == 0) {
            Use_Known = true;
        } else if (std::strcmp(argv[i], "--no-same-count") == 0) {
            Use_Same = false;
        } else if (std::strcmp(argv[i], "--edit") == 0) {
            Use_Edit = true;
        } else if (std::strcmp(argv[i], "--edit-best") == 0) {
            Use_Edit = true;
            Use_Edit_Best = true;
        } else if (std::strcmp(argv[i], "--no-mmap") == 0) {
            Use_Mmap = false;
        } else if (std::strcmp(argv[i], "--switch-walk") == 0) {
            Switch_Walk = true;
        } else if (std::strcmp(argv[i], "--own-row") == 0) {
            Both_Rows = false;
        } else if (std::strcmp(argv[i], "--sam") == 0) {
            samFormat = 1;
        } else if (std::strcmp(argv[i], "--bam") == 0) {
            samFormat = 2;
        } else if (std::strcmp(argv[i], "--forward-only") == 0) {
            forwardOnly = true;
        } else if (std::strcmp(argv[i], "-h") == 0 || std::strcmp(argv[i], "--help") == 0) {
            Usage(argv[0]);
            return 0;
        } else {
            Usage(argv[0]);
            return 1;
        }
    }

    if (queryFile.empty() || genomePrefix.empty()) {
        Usage(argv[0]);
        return 1;
    }
    auto endsWith = [&](const char* suffix) {
        const std::size_t n = std::strlen(suffix);
        return outputFile.size() >= n && outputFile.compare(outputFile.size() - n, n, suffix) == 0;
    };
    if (!samFormat && endsWith(".bam")) samFormat = 2;
    if (!samFormat && endsWith(".sam")) samFormat = 1;

    using Clock = std::chrono::steady_clock;
    const auto totalStart = Clock::now();
    double indexLoadSeconds = 0.0;
    double tableBuildSeconds = 0.0;
    double inputParseSeconds = 0.0;
    double inputReadSeconds = 0.0;
    double searchSeconds = 0.0;
    double outputSeconds = 0.0;

    std::string revBwt;
    std::string revOcc;
    std::string fwBwt;
    std::string fwOcc;
    std::string revSa;
    std::string fwSa;
    BuildIndexPaths(genomePrefix, revBwt, revOcc, fwBwt, fwOcc, &revSa, &fwSa);
    const std::string pacName = genomePrefix + ".pac";
    if (useRef) {
        for (const std::string* name : std::initializer_list<const std::string*>{&revSa, &fwSa, &pacName}) {
            if ((name != &fwSa || maxMismatches > 0) && !FileExists(*name)) {
                std::fprintf(stderr, "Warning: %s not found; walking single-row paths instead (as --no-ref)\n", name->c_str());
                useRef = false;
                break;
            }
        }
    }

    const bool loadSa = useRef || samFormat;  // SAM/BAM: positions need the SA samples
    if (samFormat) {
        for (const std::string* name : {&revSa, &fwSa}) {
            if ((name != &fwSa || maxMismatches > 0) && !FileExists(*name)) {
                std::fprintf(stderr, "SAM/BAM output needs %s\n", name->c_str());
                return 1;
            }
        }
    }

    const auto loadStart = Clock::now();
    {
        const int poolSize = 524288;
        MMMasterInitialize(3, 0, FALSE, nullptr);
        mmPool = MMPoolCreate(poolSize);
    }
    revfmi = Load_Index(revBwt, revOcc, loadSa ? revSa.c_str() : nullptr);
    if (!revfmi) {
        std::fprintf(stderr, "Failed to load reverse index: %s / %s\n", revBwt.c_str(), revOcc.c_str());
        return 1;
    }
    Need_Backward = maxMismatches > 0;
    if (!useRef) Both_Rows = false;  // the other row is used to locate only
    if (maxMismatches > 0 || Both_Rows) {
        fwfmi = Load_Index(fwBwt, fwOcc, loadSa ? fwSa.c_str() : nullptr);
        if (!fwfmi) {
            std::fprintf(stderr, "Failed to load forward index: %s / %s\n", fwBwt.c_str(), fwOcc.c_str());
            return 1;
        }
    }
    // The SA samples' interval (loaded with SAM output or the reference): one power of two
    // for both indexes, at most 64 (Sa_Decode's spans).
    const bool samplingOk = loadSa && Set_Sampling(revfmi, fwfmi);
    if (useRef) {
        if (!samplingOk) {
            std::fprintf(stderr, "Warning: SA samples not one power-of-two interval (at most 64) in both indexes; "
                                 "walking single-row paths instead\n");
            useRef = false;
        } else if (!LoadPac(pacName)) {
            std::fprintf(stderr, "Warning: cannot read %s; walking single-row paths instead\n", pacName.c_str());
            useRef = false;
        }
    }
    Use_Ref = useRef;
    Known_Limit = maxMismatches;
    if (Use_Edit) {
        if (!useRef || !samFormat) {
            std::fprintf(stderr, "--edit needs the reference (no --no-ref) and --sam or --bam output\n");
            return 1;
        }
        Edit_Limit = maxMismatches;
        Use_Known = false;
        // With a hit limit the search stops at its first hits: one counted from one side only
        // could be over -n and leave the read unmapped, so counts must be whole there.
        if ((maxHits > 0 || Edit_Strata >= 0) && !std::getenv("EDIT_FULL")) Use_Edit_Full = true;
        Edit_Settle = maxHits > 0 && (!std::getenv("EDIT_SETTLE") || std::atoi(std::getenv("EDIT_SETTLE")) != 0);
        Track_Rounds = Edit_Settle || Edit_Strata >= 0;
    }
    Track_Pos = samFormat && !useRef && samplingOk;
    Text_Length = revfmi->textLength;

    Sam_Output sam;
    if (samFormat) {
        std::string error, commandLine = argv[0];
        for (int i = 1; i < argc; i++) commandLine += std::string(" ") + argv[i];
        if (!sam.Map.Load(genomePrefix, error) ||
            (!quiet && (sam.Writer.Program = "batmis2", !sam.Writer.Open(outputFile.empty() ? "-" : outputFile, samFormat == 2, sam.Map, commandLine, error, threads)))) {
            std::fprintf(stderr, "%s\n", error.c_str());
            return 1;
        }
        if (sam.Map.Text_Length() != Text_Length) {
            std::fprintf(stderr, "%s.ann.location does not match the index (%llu bases, index %lu)\n", genomePrefix.c_str(),
                         static_cast<unsigned long long>(sam.Map.Text_Length()), Text_Length);
            return 1;
        }
        sam.Reverse = !forwardOnly;
        sam.Write = !quiet;
    }
    indexLoadSeconds = std::chrono::duration<double>(Clock::now() - loadStart).count();

    Read_File in(queryFile);
    if (!in.Is_Open()) {
        std::fprintf(stderr, "Cannot open query file: %s\n", queryFile.c_str());
        return 1;
    }

    std::ostream* out = &std::cout;
    std::ofstream outFile;
    if (!outputFile.empty() && !samFormat) {
        outFile.open(outputFile.c_str());
        if (!outFile) {
            std::fprintf(stderr, "Cannot open output file: %s\n", outputFile.c_str());
            return 1;
        }
        out = &outFile;
    }

    uint64_t records = 0;
    uint64_t reportedHits = 0;

    if (!Run_Batched(in, *out, batchSize, threads, maxMismatches, maxHits, quiet, records, reportedHits, tableBuildSeconds,
                     inputParseSeconds, inputReadSeconds, searchSeconds, outputSeconds, samFormat ? &sam : nullptr)) {
        return 1;
    }
    if (in.Failed()) {
        std::fprintf(stderr, "Error reading %s (corrupt or truncated compressed data?)\n", queryFile.c_str());
        return 1;
    }

    if (timing) {
        const double totalSeconds = std::chrono::duration<double>(Clock::now() - totalStart).count();
        std::cerr << std::fixed << std::setprecision(6)
                  << "batmis2 timing: index_load=" << indexLoadSeconds
                  << "s table_build=" << tableBuildSeconds
                  << "s input_parse=" << inputParseSeconds
                  << "s input_read=" << inputReadSeconds
                  << "s search=" << searchSeconds
                  << "s output_format=" << outputSeconds
                  << "s total=" << totalSeconds
                  << "s records=" << records
                  << " reported_hits=" << reportedHits << ' ' << Batch_Report << '\n';
#ifdef BATMAN_BATCH_STATS
        if (Batch_Stats.Rounds) {
            const char* subs[] = {"pop", "wide", "single", "locate", "located", "switch"};
            const char* tasks[] = {"srch.", "ext.", "win.", "sw."};
            std::cerr << "batch: rounds=" << Batch_Stats.Rounds
                      << " occupancy=" << double(Batch_Stats.Lane_Rounds) / Batch_Stats.Rounds << "/" << Batch_Stats.Lanes
                      << " drain_rounds=" << Batch_Stats.Drain_Rounds << " steps_per_record="
                      << double(Batch_Stats.Lane_Rounds) / records << '\n';
            std::cerr << "same_count: served=" << double(Batch_Stats.Same_Served) / records
                      << " stopped=" << double(Batch_Stats.Same_Stopped) / records << " depth="
                      << (Batch_Stats.Same_Stopped ? double(Batch_Stats.Same_Depth) / Batch_Stats.Same_Stopped : 0.0)
                      << " by_quarter: served=" << double(Batch_Stats.Quarter_Served) / records
                      << " stopped=" << double(Batch_Stats.Quarter_Stopped) / records
                      << " exact_rh=" << double(Batch_Stats.Exact_RH) / records
                      << " exact_seed=" << double(Batch_Stats.Exact_Seed) / records << " (per record)\n";
            std::cerr << "known: tries=" << double(Batch_Stats.Known_Tries) / records
                      << " found=" << double(Batch_Stats.Known_Found) / records
                      << " checks=" << double(Batch_Stats.Known_Checks) / records
                      << " adds=" << double(Batch_Stats.Known_Adds) / records << " (per record)\n";
            for (unsigned p = 0; p < MM_PROGRAM_MAX; p++) {
                std::cerr << "  program step " << p << ":";
                for (int e = 0; e < 4; e++)
                    for (int u = 0; u < 6; u++)
                        if (Batch_Stats.Steps[p][e][u])
                            std::cerr << ' ' << tasks[e] << subs[u] << '='
                                      << double(Batch_Stats.Steps[p][e][u]) / records;
                if (Batch_Stats.Skipped[p]) std::cerr << " skipped=" << double(Batch_Stats.Skipped[p]) / records;
                std::cerr << '\n';
            }
        }
        if (Decode_Stats.Rows)
            std::cerr << "decode: seconds=" << Decode_Stats.Seconds << " rows=" << Decode_Stats.Rows << " read_off=" << Decode_Stats.Direct
                      << " group_lookups=" << Decode_Stats.Range_Steps << " span_steps=" << Decode_Stats.Span_Steps
                      << " row_steps=" << Decode_Stats.Walk_Steps << " lookups_per_row="
                      << double(Decode_Stats.Range_Steps + 2 * Decode_Stats.Span_Steps + Decode_Stats.Walk_Steps) / Decode_Stats.Rows
                      << '\n';
#endif
    }


    return 0;
}
