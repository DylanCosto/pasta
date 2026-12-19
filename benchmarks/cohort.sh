#!/usr/bin/env bash
# Run with a fresh output directory. IGSR_PREFIX reuses a previous download.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
out=${1:?supply a new output directory}
mkdir -p -- "$(dirname "$out")"
mkdir -- "$out"
path='data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz'
if [[ -z "${IGSR_PREFIX:-}" ]]; then
    IGSR_PREFIX="$out/chr22.head"
    curl -fsSL --retry 2 --max-filesize 96468992 -r 0-96468991 \
        "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/$path" -o "$IGSR_PREFIX"
fi
echo "063b0827b9c3504a4f1ac6e489314dc23d24228bb05e4dc20f9a0b90692fd130  $IGSR_PREFIX" | sha256sum -c -
python3 "$here/cohort.py" "$IGSR_PREFIX" "$out/kg.vcf.gz"
bcftools view --threads 3 --no-version -Ob -o "$out/kg.bcf" "$out/kg.vcf.gz"
bcftools index "$out/kg.bcf"
test "$(bcftools index -n "$out/kg.bcf")" = 200000
test "$(bcftools query -l "$out/kg.bcf" | wc -l)" -eq 3202
