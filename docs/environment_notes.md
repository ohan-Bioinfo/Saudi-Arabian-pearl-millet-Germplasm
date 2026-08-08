# Environments

This suite runs out of two existing conda environments on this server — no new install needed
beyond `crispr_sv` (created for delly):

| Env | Tools used | Stages |
|-----|------------|--------|
| `base` | fastp, bwa-mem2, bwa, samtools, bcftools, bowtie2/-build, vcftools, seqkit, NCBI `datasets`, minimap2, tabix, bgzip, blast (via `blast` env fallback), python3 (matplotlib, openpyxl) | 0b, 2, 3, 3b, 4, 5, 6, 7, 9, 10 |
| `crispr_sv` | delly v2.0.0 | 3b (Tier-2 SV) |
| `blast` | makeblastdb, tblastn (auto-used by Stage 4 if not on PATH) | 4 |

Recreate `crispr_sv` if needed:

```bash
conda create -n crispr_sv -c bioconda -c conda-forge delly
```

Threads come from `config/config.yaml` (`THREADS: 66`); fastp worker threads auto-clamp to 16.
