// Stream the two coordinate-sorted, single-end capture BAMs via HTSlib.
// The Python wrapper checks the header, read groups and sorted target positions.
#include <htslib/sam.h>
#include <cstdint>
#include <string>
#include <unordered_map>

extern "C" int count_bases(const char *path, int n, const int32_t *chrom,
                           const int32_t *bp, const uint8_t *first, const uint8_t *second,
                           int ngroups, const char **names, const int32_t *library,
                           uint32_t *raw, uint32_t *counts, uint64_t *stats) {
    std::unordered_map<std::string, int> libs;
    for (int k = 0; k < ngroups; k++) {
        if (library[k] < 0 || library[k] >= 3) return -1;
        libs.emplace(names[k], library[k]);
    }
    samFile *file = sam_open(path, "rb");
    if (!file) return -2;
    sam_hdr_t *header = sam_hdr_read(file);
    bam1_t *read = bam_init1();
    int cursor = 0, last_chr = 0, last_bp = 0;
    int status = 0, error = 0;
    if (!header || !read) error = -3;
    while (error == 0 && (status = sam_read1(file, header, read)) >= 0) {
        const auto &core = read->core;
        if ((core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) ||
            core.tid < 0 || core.tid >= 22) continue;
        ++stats[0];
        const int c = core.tid+1;
        const int pos = core.pos+1;  // the marker map is one based
        if (c < last_chr || (c == last_chr && pos < last_bp)) { error = -4; break; }
        if (core.flag & BAM_FPAIRED) { error = -5; break; }
        last_chr = c;
        last_bp = pos;
        while (cursor < n && (chrom[cursor] < c ||
               (chrom[cursor] == c && bp[cursor] < pos))) ++cursor;
        const bool keep = !(core.flag & (BAM_FQCFAIL | BAM_FDUP)) && core.qual >= 30 && core.qual != 255;
        stats[1] += keep;
        if (cursor == n || chrom[cursor] != c || bp[cursor] > bam_endpos(read)) continue;
        auto *tag = bam_aux_get(read, "RG");
        const char *name = tag ? bam_aux2Z(tag) : nullptr;
        if (!name || !libs.count(name)) { error = -6; break; }
        const int lib = libs.at(name);
        const auto *cigar = bam_get_cigar(read);
        const auto *seq = bam_get_seq(read);
        const auto *qual = bam_get_qual(read);
        int idx = cursor, x = pos, y = 0;
        for (unsigned k = 0; k < core.n_cigar; ++k) {
            const int op = bam_cigar_op(cigar[k]), len = bam_cigar_oplen(cigar[k]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                while (idx < n && chrom[idx] == c && bp[idx] < x+len) {
                    int i = idx++;
                    if (bp[i] < x) continue;  // deletion or reference skip
                    int q = y+bp[i]-x;
                    if (q < 0 || q >= core.l_qseq) { error = -7; break; }
                    ++raw[i];
                    if (!keep || q < 5 || q >= core.l_qseq-5 || qual[q] < 30 || qual[q] == 255) continue;
                    const uint8_t base = seq_nt16_str[bam_seqi(seq, q)];
                    if (base != 'A' && base != 'C' && base != 'G' && base != 'T') continue;
                    int which = (base == first[i]) ? 0 : ((base == second[i]) ? 1 : 2);
                    ++counts[9*i + 3*lib + which];
                }
            }
            if (bam_cigar_type(op) & 1) y += len;
            if (bam_cigar_type(op) & 2) x += len;
        }
    }
    bam_destroy1(read);
    sam_hdr_destroy(header);
    if (sam_close(file) < 0 || status < -1) return -8;
    return error;
}
