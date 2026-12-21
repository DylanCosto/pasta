/* Reproduce the ordered reductions in src/main.rs via HTSlib. */
#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>
#include "hts_workers.h"

struct check {
    uint64_t rows, accepted, digest;
};

static int inflate_blocks(const char *path, int workers, int dump) {
    BGZF *fp = bgzf_open(path, "r");
    if (!fp) return 2;
    uint64_t bytes = 0;
    int ok = !workers || bgzf_mt(fp, workers, 256) == 0;
    while (ok) {
        ok = bgzf_read_block(fp) == 0;
        if (!ok || !fp->block_length) break;
        size_t len = (size_t)fp->block_length;
        if (dump && fwrite(fp->uncompressed_block, 1, len, stdout) != len) ok = 0;
        bytes += len;
    }
    if (bgzf_close(fp) || !ok) return 3;
    if (!dump) printf("bytes %" PRIu64 "\n", bytes);
    return fflush(stdout) == 0 ? 0 : 4;
}

static inline void alignment(const bam1_t *row, struct check *out) {
    const uint64_t flag = row->core.flag;
    const uint8_t mapq = row->core.qual;
    out->rows++;
    out->accepted += !(flag & BAM_FUNMAP) && mapq >= 30;
    out->digest = out->digest * UINT64_C(0x100000001b3) + (flag << 8) + mapq;
}

/* The bytes after the subtype and count are contiguous for a B:C tag. */
static int byte_array(const bam1_t *row, struct check *out) {
    out->rows++;
    out->digest *= UINT64_C(0x100000001b3);
    const uint8_t *tag = bam_aux_get(row, "ML");
    if (!tag) return errno == ENOENT;
    const size_t remaining = (size_t)(row->data + row->l_data - tag);
    if (remaining < 6 || tag[0] != 'B' || tag[1] != 'C') return 0;
    const uint64_t len = bam_auxB_len(tag);
    if (len > remaining - 6) return 0;
    uint64_t sum = 0;
    for (size_t i = 0; i < len; i++) sum += tag[i + 6];
    out->accepted += len;
    out->digest += len * UINT64_C(0x100000001b3) + sum + 1;
    return 1;
}

static int alignments(htsFile *fp, int first, int array, struct check *out) {
    sam_hdr_t *header = sam_hdr_read(fp);
    bam1_t *row = bam_init1();
    int status = -2;
    if (header && row) {
        while ((status = sam_read1(fp, header, row)) >= 0) {
            if (array) {
                if (!byte_array(row, out)) {
                    status = -2;
                    break;
                }
            } else {
                alignment(row, out);
            }
            if (first) break;
        }
    }
    bam_destroy1(row);
    sam_hdr_destroy(header);
    return first ? status >= 0 : status == -1;
}

static inline uint64_t rotate(uint64_t x, unsigned by) {
    return (x << by) | (x >> (64 - by));
}

/* One open reader and index, preserving repeats and the caller's order. */
static int indexed(htsFile *fp, const char *path, const char *bai,
                   int n, char **regions, struct check *out) {
    sam_hdr_t *header = sam_hdr_read(fp);
    hts_idx_t *index = header ? sam_index_load2(fp, path, bai) : NULL;
    bam1_t *row = bam_init1();
    int ok = index && row;
    for (int i = 0; ok && i < n; i++) {
        hts_itr_t *it = sam_itr_querys(index, header, regions[i]);
        int status = -2;
        if (it) {
            while ((status = sam_itr_next(fp, it, row)) >= 0) {
                alignment(row, out);
                const uint64_t pos = ((uint64_t)(uint32_t)row->core.pos << 32)
                                   | (uint32_t)row->core.tid;
                out->digest += rotate(pos, 17);
            }
            sam_itr_destroy(it);
        }
        ok = status == -1;
    }
    bam_destroy1(row);
    if (index) hts_idx_destroy(index);
    sam_hdr_destroy(header);
    return ok;
}

static int sites(htsFile *fp, struct check *out) {
    bcf_hdr_t *header = bcf_hdr_read(fp);
    bcf1_t *row = bcf_init();
    int status = -2;
    if (header && row) {
        row->max_unpack = BCF_UN_STR;
        while ((status = bcf_read(fp, header, row)) == 0) {
            if (row->errcode || bcf_unpack(row, BCF_UN_STR) != 0) break;
            uint64_t hash = rotate(out->digest, 13)
                          ^ ((uint64_t)row->rid << 32) ^ (uint64_t)row->pos;
            for (int i = 0; i < row->n_allele; ++i) {
                const char *bases = row->d.allele[i];
                size_t len = strlen(bases);
                hash = rotate(hash, 11) ^ len;
                for (size_t j = 0; j < len; ++j)
                    hash = (hash * 257) ^ (uint8_t)bases[j];
            }
            out->digest = hash;
            out->rows++;
            out->accepted += row->n_allele;
        }
    }
    bcf_destroy(row);
    bcf_hdr_destroy(header);
    return status == -1;
}

int main(int argc, char **argv) {
    if (argc < 4) return 1;
    const char *op = argv[1];
    const int cram_array = !strcmp(op, "cram-array");
    const int array = !strcmp(op, "array") || cram_array;
    const int variants = !strcmp(op, "sites");
    const int first = !strcmp(op, "first") || !strcmp(op, "first-deferred");
    const int subset = !strcmp(op, "cram-scan");
    const int full = !strcmp(op, "cram-scan-full");
    const int regions = !strcmp(op, "regions") || !strcmp(op, "regions-scan")
                      || !strcmp(op, "regions-fold");
    const int n = worker_count(argv[3]);
    if (n < 0 || (regions ? argc < 6 : argc != 4 + full)) return 1;
    if (!strcmp(op, "inflate") || !strcmp(op, "dump"))
        return inflate_blocks(argv[2], n, !strcmp(op, "dump"));
    if (!array && !variants && !first && !subset && !full && !regions
            && strcmp(op, "reuse") && strcmp(op, "scan") && strcmp(op, "core"))
        return 1;
    htsFile *fp = hts_open(argv[2], "r");
    if (!fp) return 2;
    struct check out = {0};
    int ok = !n || hts_set_threads(fp, n) == 0;
    if (ok && subset)
        ok = hts_set_opt(fp, CRAM_OPT_REQUIRED_FIELDS, SAM_FLAG | SAM_MAPQ) == 0;
    if (ok && cram_array)
        ok = hts_set_opt(fp, CRAM_OPT_DECODE_MD, 0) == 0
            && hts_set_opt(fp, CRAM_OPT_REQUIRED_FIELDS, SAM_AUX) == 0;
    if (ok && full) ok = hts_set_fai_filename(fp, argv[4]) == 0;
    if (ok && regions) ok = indexed(fp, argv[2], argv[4], argc - 5, argv + 5, &out);
    else if (ok) ok = variants ? sites(fp, &out) : alignments(fp, first, array, &out);
    if (hts_close(fp) != 0 || !ok) return 3;
    printf("%" PRIu64 " %" PRIu64 " %016" PRIx64 "\n", out.rows, out.accepted, out.digest);
    return 0;
}
