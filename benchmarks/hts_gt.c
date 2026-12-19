/* The same genotype materialization workload as pasta-io-bench gt, using HTSlib. */
#include <htslib/vcf.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
    if (argc != 2) return 1;
    htsFile *fp = bcf_open(argv[1], "r");
    if (!fp) return 2;
    bcf_hdr_t *hdr = bcf_hdr_read(fp);
    bcf1_t *rec = bcf_init1();
    if (!hdr || !rec) return 3;
    int ret, capacity = 0;
    int32_t *gt = NULL;
    uint64_t digest = 0, rows = 0, total = 0;
    while ((ret = bcf_read(fp, hdr, rec)) == 0) {
        const int n = bcf_get_genotypes(hdr, rec, &gt, &capacity);
        if (n < 0) return 4;
        uint32_t an = 0, ac = 0;
        for (int i = 0; i < n; i++) {
            an += gt[i] >= 2;
            ac += gt[i] >= 4;
        }
        rows++;
        total += ac;
        digest = ((digest << 13) | (digest >> 51)) ^ ((uint64_t)an << 32) ^ ac;
    }
    free(gt);
    bcf_destroy1(rec);
    bcf_hdr_destroy(hdr);
    if (bcf_close(fp) || ret != -1) return 5;
    printf("%" PRIu64 " %" PRIu64 " %016" PRIx64 "\n", rows, total, digest);
    return 0;
}
