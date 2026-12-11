#!/usr/bin/env bash
set -euo pipefail
caso="$1"
vep="trabalho/vep-1.0.0-x86_64-unknown-linux-gnu-v2/vep"
mkdir -p resultados
"$vep" --input_file "trabalho/$caso.vcf" --output_file "resultados/$caso.vep.vcf.tmp" \
  --format vcf --vcf --offline --json_cache trabalho/cache \
  --species homo_sapiens --assembly GRCh38 --fasta referencia/aula.fa.gz \
  --symbol --hgvs --numbers --allele_number --no_stats --force_overwrite
mv "resultados/$caso.vep.vcf.tmp" "resultados/$caso.vep.vcf"
