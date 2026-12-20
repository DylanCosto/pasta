/* HTSlib versions of the downstream gt and ac reductions. */
#include <htslib/vcf.h>
#include <htslib/vcfutils.h>
#include <string.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include "hts_workers.h"

int main(int argc, char **argv) {
    if (argc < 2 || argc > 4) return 1;
    const int count = argc >= 3 && !strcmp(argv[2], "ac");
    if (argc >= 3 && !count && strcmp(argv[2], "gt")) return 1;
    const int workers = argc == 4 ? worker_count(argv[3]) : 0;
    if (workers < 0) return 1;
    htsFile *fp = bcf_open(argv[1], "r");
    if (!fp) return 2;
    int ok = !workers || hts_set_threads(fp, workers) == 0;
    bcf_hdr_t *hdr = ok ? bcf_hdr_read(fp) : NULL;
    bcf1_t *rec = bcf_init1();
    int ret = -2, capacity = 0;
    int32_t *gt = NULL;
    int *counts = NULL;
    uint64_t digest = 0, rows = 0, total = 0;
    while (hdr && rec && (ret = bcf_read(fp, hdr, rec)) == 0) {
        if (rec->errcode) break;
        uint32_t an = 0, ac = 0;
        if (count) {
            if (!rec->n_allele) break;
            if (rec->n_allele > capacity) {
                capacity = rec->n_allele;
                int *buf = realloc(counts, (size_t)capacity * sizeof(*counts));
                if (!buf) break;
                counts = buf;
            }
            if (bcf_calc_ac(hdr, rec, counts, BCF_UN_FMT) != 1) break;
            for (int i = 1; i < rec->n_allele; i++) ac += counts[i];
            an = counts[0] + ac;
        } else {
            const int n = bcf_get_genotypes(hdr, rec, &gt, &capacity);
            if (n < 0) break;
            for (int i = 0; i < n; i++) {
                an += gt[i] >= 2;
                ac += gt[i] >= 4;
            }
        }
        rows++;
        total += ac;
        digest = ((digest << 13) | (digest >> 51)) ^ ((uint64_t)an << 32) ^ ac;
    }
    free(counts);
    free(gt);
    bcf_destroy1(rec);
    bcf_hdr_destroy(hdr);
    if (bcf_close(fp) || ret != -1) return 5;
    printf("%" PRIu64 " %" PRIu64 " %016" PRIx64 "\n", rows, total, digest);
    return 0;
}
