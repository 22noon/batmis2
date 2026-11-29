// rescore: every mapped SAM record of any tool, checked against the genome under one scoring scheme.
//
//   rescore genome.fa in.sam K scheme > records.tsv
//
// scheme: bwa-mem | bowtie2 | bwa-aln | minimap2 | M,B,O,E | B,O,E (the names and values of
// batmis1 --score, src/batmis1.cpp Score_Scheme). A score is
//   sum over aligned bases (match ? +M : -B) - sum over gaps (O + E * length),
// which is BWA-MEM's and Bowtie 2's AS (Bowtie 2: M = 0, quality-free) and batmis1's M L - cost.
// A non-ACGT base on either side is a mismatch.
//
// Columns (one row per record, header first):
//   qname flag contig pos end strand mapq clip tool_as tool_nm own_edits own_score min_edits opt_score
//   over_n
//   pos/end    1-based first and last genome base of the aligned part
//   clip       soft- plus hard-clipped read bases (0 for an end-to-end record)
//   tool_as/nm the record's AS:i / NM:i, NA when absent
//   own_edits  edits of the record's own CIGAR against the genome (mismatches + I + D bases)
//   own_score  the scheme's score of that alignment (of its aligned part when clipped)
//   min_edits  fewest edits of the whole read near the locus (read end to end, genome free ends)
//   opt_score  the best score of the whole read near the locus (affine, Gotoh)
//   over_n     1 when the aligned genome bases hold a non-ACGT base
//   "near" is the genome window [pos - leftclip - K - 8, end + rightclip + K + 8).
// min_edits and opt_score are NA for a hard-clipped record. A record with SEQ * takes the
// sequence of the read's previous record (reverse-complemented if its strand differs).
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

static int M = 1, B = 4, O = 6, E = 1;
static const int INF = 1 << 28;

static bool Scheme(const char* S) {
    if (!std::strcmp(S, "bwa-mem")) M = 1, B = 4, O = 6, E = 1;
    else if (!std::strcmp(S, "bowtie2")) M = 0, B = 6, O = 5, E = 3;
    else if (!std::strcmp(S, "bwa-aln")) M = 0, B = 3, O = 11, E = 4;
    else if (!std::strcmp(S, "minimap2")) M = 2, B = 8, O = 12, E = 2;
    else if (std::sscanf(S, "%d,%d,%d,%d", &M, &B, &O, &E) == 4) {}
    else if (std::sscanf(S, "%d,%d,%d", &B, &O, &E) == 3) M = 0;
    else return false;
    return M >= 0 && B >= 0 && O >= 0 && E >= 1 && B + M >= 1;
}

static inline bool Mis(char a, char b) {
    return a != b || !(a == 'A' || a == 'C' || a == 'G' || a == 'T');
}

// Least cost of the read (global) in g (free ends). Unit: every edit costs 1 (Levenshtein).
// Otherwise the scheme's cost with matches folded in: mismatch B + M, insertion of g bases
// O + g (E + M), deletion O + g E; the best score is then M L - cost.
static int Align(const std::string& r, const std::string& g, bool Unit) {
    const int a = Unit ? 1 : B + M, o = Unit ? 0 : O, ei = Unit ? 1 : E + M, ed = Unit ? 1 : E;
    const int n = static_cast<int>(r.size()), m = static_cast<int>(g.size());
    std::vector<int> H(m + 1, 0), I(m + 1, INF), nH(m + 1), nI(m + 1), D(m + 1);
    for (int i = 1; i <= n; i++) {
        nI[0] = std::min(H[0] + o + ei, I[0] + ei);
        nH[0] = nI[0];
        D[0] = INF;
        for (int j = 1; j <= m; j++) {
            nI[j] = std::min(H[j] + o + ei, I[j] + ei);                     // read base i in a gap
            D[j] = std::min(nH[j - 1] + o + ed, D[j - 1] + ed);              // genome base j skipped
            nH[j] = std::min({H[j - 1] + (Mis(r[i - 1], g[j - 1]) ? a : 0), nI[j], D[j]});
        }
        std::swap(H, nH), std::swap(I, nI);
    }
    return *std::min_element(H.begin(), H.end());
}

static std::string Revcomp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
    return r;
}

int main(int argc, char** argv) {
    if (argc < 5 || !Scheme(argv[4])) {
        std::fprintf(stderr, "usage: rescore genome.fa in.sam K scheme\n");
        return 1;
    }
    const long K = std::atol(argv[3]);
    std::unordered_map<std::string, std::string> Gen;
    {
        std::ifstream f(argv[1]);
        std::string l, name;
        std::string* cur = nullptr;
        while (std::getline(f, l)) {
            if (l.empty()) continue;
            if (l[0] == '>') { name = l.substr(1, l.find_first_of(" \t") - 1); cur = &Gen[name]; continue; }
            for (char c : l) if (c != '\r') cur->push_back(static_cast<char>(std::toupper(c)));
        }
    }
    std::istream* in = &std::cin;
    std::ifstream fin;
    if (std::strcmp(argv[2], "-")) { fin.open(argv[2]); in = &fin; }
    std::printf("qname\tflag\tcontig\tpos\tend\tstrand\tmapq\tclip\ttool_as\ttool_nm\town_edits\town_score\tmin_edits\topt_score\tover_n\n");
    std::string l, last_q, last_seq;
    int last_rev = 0;
    while (std::getline(*in, l)) {
        if (l.empty() || l[0] == '@') continue;
        std::vector<std::string> x;
        { std::istringstream ss(l); std::string w; while (std::getline(ss, w, '\t')) x.push_back(w); }
        if (x.size() < 11) continue;
        const int flag = std::atoi(x[1].c_str());
        if (flag & 4) continue;
        const int rev = (flag & 16) ? 1 : 0;
        std::string seq = x[9];
        if (seq == "*") {
            if (x[0] != last_q) continue;
            seq = rev == last_rev ? last_seq : Revcomp(last_seq);
        } else if (!(flag & 0x800)) {
            last_q = x[0], last_seq = seq, last_rev = rev;
        }
        for (char& c : seq) c = static_cast<char>(std::toupper(c));
        auto git = Gen.find(x[2]);
        if (git == Gen.end()) continue;
        const std::string& G = git->second;
        std::string as = "NA", nm = "NA";
        for (size_t i = 11; i < x.size(); i++) {
            if (!x[i].compare(0, 5, "AS:i:")) as = x[i].substr(5);
            if (!x[i].compare(0, 5, "NM:i:")) nm = x[i].substr(5);
        }
        // Walk the CIGAR.
        const long pos0 = std::atol(x[3].c_str()) - 1;
        long gp = pos0, rp = 0, lclip = 0, rclip = 0, edits = 0, score = 0;
        bool hard = false, seen_aln = false;
        const std::string& cg = x[5];
        for (size_t i = 0; i < cg.size();) {
            size_t j = i;
            while (j < cg.size() && std::isdigit(static_cast<unsigned char>(cg[j]))) j++;
            const long len = std::atol(cg.substr(i, j - i).c_str());
            const char op = cg[j];
            i = j + 1;
            switch (op) {
                case 'M': case '=': case 'X':
                    for (long k = 0; k < len; k++) {
                        const bool mis = gp + k >= static_cast<long>(G.size()) || Mis(seq[rp + k], G[gp + k]);
                        edits += mis, score += mis ? -B : M;
                    }
                    gp += len, rp += len, seen_aln = true;
                    break;
                case 'I': edits += len, score -= O + E * len, rp += len; break;
                case 'D': edits += len, score -= O + E * len, gp += len; break;
                case 'N': gp += len; break;
                case 'S': (seen_aln ? rclip : lclip) += len; rp += seen_aln ? 0 : len; break;
                case 'H': hard = true; (seen_aln ? rclip : lclip) += len; break;
                default: break;
            }
        }
        if (!hard && rp + rclip != static_cast<long>(seq.size())) continue;  // malformed
        std::string me = "NA", os = "NA";
        if (!hard) {
            const long L = static_cast<long>(seq.size());
            const long lo = std::max(0L, pos0 - lclip - K - 8);
            const long hi = std::min(static_cast<long>(G.size()), gp + rclip + K + 8);
            const std::string w = G.substr(lo, hi - lo);
            me = std::to_string(Align(seq, w, true));
            os = std::to_string(M * L - Align(seq, w, false));
        }
        int over_n = 0;
        for (long k = pos0; k < gp && k < static_cast<long>(G.size()); k++) {
            const char c = G[k];
            if (!(c == 'A' || c == 'C' || c == 'G' || c == 'T')) { over_n = 1; break; }
        }
        std::printf("%s\t%d\t%s\t%ld\t%ld\t%c\t%s\t%ld\t%s\t%s\t%ld\t%ld\t%s\t%s\t%d\n", x[0].c_str(), flag, x[2].c_str(),
                    pos0 + 1, gp, rev ? '-' : '+', x[4].c_str(), lclip + rclip, as.c_str(), nm.c_str(), edits, score,
                    me.c_str(), os.c_str(), over_n);
    }
    return 0;
}
