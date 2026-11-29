// brute_edit: every genome end position where a read aligns with at most K edits (Levenshtein,
// read end to end, genome free at both ends), by scanning the whole genome. The referee of the
// edit-distance test.
//
//   brute_edit genome.fa reads.fq K [max_reads] > ends.tsv
//
// Myers' bit-parallel algorithm, in Hyyro's block form (64 read bases per word, any read length),
// run for the read and its reverse complement against every contig's forward strand. Output, one
// row per qualifying end (ends of one read in genome order):
//   read  strand(+/-)  contig  end (1-based, last genome base of the alignment)  edits  over_n
// over_n = 1 when the genome window [end - L - K + 1, end] holds a non-ACGT base (which matches
// nothing here; BatMis and Columba store some base there). A read with no end gets no row.
// Threads: OpenMP over reads (OMP_NUM_THREADS).
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using u64 = uint64_t;

struct Contig { std::string name; std::vector<uint8_t> s; std::vector<int32_t> n_prefix; };

static uint8_t Code(char c) {
    switch (c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1;
                 case 'G': case 'g': return 2; case 'T': case 't': return 3; default: return 4; }
}

static std::vector<Contig> Read_Genome(const char* path) {
    std::vector<Contig> g;
    std::ifstream f(path);
    if (!f) { std::fprintf(stderr, "cannot open %s\n", path); std::exit(1); }
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        if (line[0] == '>') { g.push_back({line.substr(1, line.find_first_of(" \t") - 1), {}, {}}); continue; }
        for (char c : line) if (c != '\r') g.back().s.push_back(Code(c));
    }
    for (auto& c : g) {
        c.n_prefix.assign(c.s.size() + 1, 0);
        for (size_t i = 0; i < c.s.size(); i++) c.n_prefix[i + 1] = c.n_prefix[i] + (c.s[i] > 3);
    }
    return g;
}

// Hyyro's block step (as in Edlib): one genome base against one 64-row block; returns the change of
// the block's last row (bit Hi) from the previous column to this one.
static inline int Step(u64& Pv, u64& Mv, u64 Eq, int hin, u64 Hi) {
    const u64 Xv = Eq | Mv;
    if (hin < 0) Eq |= 1;
    const u64 Xh = (((Eq & Pv) + Pv) ^ Pv) | Eq;
    u64 Ph = Mv | ~(Xh | Pv), Mh = Pv & Xh;
    const int hout = (Ph & Hi) ? 1 : (Mh & Hi) ? -1 : 0;
    Ph <<= 1, Mh <<= 1;
    if (hin < 0) Mh |= 1; else if (hin > 0) Ph |= 1;
    Pv = Mh | ~(Xv | Ph);
    Mv = Ph & Xv;
    return hout;
}

// Every end in contig c with edits <= K for read r (codes; 4 matches nothing).
static void Scan(const std::vector<uint8_t>& r, const Contig& c, int K, char strand, const std::string& q,
                 std::string& out) {
    const int m = static_cast<int>(r.size()), B = (m + 63) / 64;
    std::vector<u64> Peq(5 * B, 0), Pv(B, ~0ULL), Mv(B, 0), Hi(B, 1ULL << 63);
    std::vector<int> Height(B, 64), Score(B);  // Score[b]: the block's last row, this column
    for (int i = 0; i < m; i++) if (r[i] < 4) Peq[r[i] * B + i / 64] |= 1ULL << (i % 64);
    Hi[B - 1] = 1ULL << ((m - 1) % 64);
    Height[B - 1] = m - 64 * (B - 1);
    for (int b = 0, s = 0; b < B; b++) s += Height[b], Score[b] = s;  // column 0: D[i][0] = i
    // Ukkonen's cut-off (as in Edlib): only blocks 0..Lb can hold a cell <= K.
    int Lb = std::min(B, (K + 1 + 63) / 64) - 1;
    char buf[256];
    const int64_t n = static_cast<int64_t>(c.s.size());
    for (int64_t j = 0; j < n; j++) {
        const u64* E = &Peq[c.s[j] * B];
        int h = 0;  // semi-global: row 0 is all zeros, so no change enters the first block
        for (int b = 0; b <= Lb; b++) Score[b] += (h = Step(Pv[b], Mv[b], E[b], h, Hi[b]));
        if (Lb < B - 1 && Score[Lb] - h <= K && ((E[Lb + 1] & 1) || h < 0)) {
            const int b = ++Lb;  // the next block may now reach K: start it from its upper bound
            Pv[b] = ~0ULL, Mv[b] = 0;
            Score[b] = Score[b - 1] - h + Height[b];
            Score[b] += Step(Pv[b], Mv[b], E[b], h, Hi[b]);
        } else {
            while (Lb > 0 && Score[Lb] >= K + Height[Lb]) Lb--;
        }
        if (Lb == B - 1 && Score[B - 1] <= K) {
            const int score = Score[B - 1];
            const int64_t lo = std::max<int64_t>(0, j + 1 - m - K);
            const int over_n = c.n_prefix[j + 1] - c.n_prefix[lo] > 0;
            std::snprintf(buf, sizeof buf, "%s\t%c\t%s\t%lld\t%d\t%d\n", q.c_str(), strand, c.name.c_str(),
                          static_cast<long long>(j + 1), score, over_n);
            out += buf;
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 4) { std::fprintf(stderr, "usage: brute_edit genome.fa reads.fq K [max_reads]\n"); return 1; }
    const auto G = Read_Genome(argv[1]);
    const int K = std::atoi(argv[3]);
    const long Max = argc > 4 ? std::atol(argv[4]) : 0;
    std::vector<std::string> Names, Seqs;
    {
        std::ifstream f(argv[2]);
        std::string h, s, p, ql;
        while (std::getline(f, h) && std::getline(f, s) && std::getline(f, p) && std::getline(f, ql)) {
            Names.push_back(h.substr(1, h.find_first_of(" \t") - 1));
            Seqs.push_back(s);
            if (Max && static_cast<long>(Names.size()) >= Max) break;
        }
    }
    const long N = static_cast<long>(Names.size());
    std::vector<std::string> Out(N);
    #pragma omp parallel for schedule(dynamic, 4)
    for (long i = 0; i < N; i++) {
        std::vector<uint8_t> f(Seqs[i].size()), rc(Seqs[i].size());
        for (size_t k = 0; k < f.size(); k++) f[k] = Code(Seqs[i][k]);
        for (size_t k = 0; k < f.size(); k++) { const uint8_t b = f[f.size() - 1 - k]; rc[k] = b < 4 ? 3 - b : 4; }
        // Rows of one read in genome order per contig and strand: + then - per contig.
        for (const auto& c : G) { Scan(f, c, K, '+', Names[i], Out[i]); Scan(rc, c, K, '-', Names[i], Out[i]); }
    }
    for (const auto& o : Out) std::fwrite(o.data(), 1, o.size(), stdout);
    return 0;
}
