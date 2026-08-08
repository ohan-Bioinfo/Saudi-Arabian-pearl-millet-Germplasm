#!/bin/bash
# 17a — Convert filtered SNPs to alignment and run IQ-TREE
# Produces: <CROP_PREFIX>_iqtree.treefile
source "$(dirname "$0")/config.sh"

PHYLO_DIR="$BASE_DIR/03_Population_Genetics/phylogeny"
mkdir -p "$PHYLO_DIR"

echo "========= STEP 1: Export filtered SNPs to VCF ========="
plink --bfile "$FILTERED_BED" \
      --allow-extra-chr \
      --recode vcf \
      --out "$PHYLO_DIR/${CROP_PREFIX}_for_tree"

echo "========= STEP 2: Convert VCF to PHYLIP alignment ========="
python3 -c "
import os

PHYLO_DIR = '$PHYLO_DIR'
vcf_file = os.path.join(PHYLO_DIR, '${CROP_PREFIX}_for_tree.vcf')
out_file = os.path.join(PHYLO_DIR, '${CROP_PREFIX}_alignment.phy')

IUPAC = {
    ('A','A'): 'A', ('T','T'): 'T', ('G','G'): 'G', ('C','C'): 'C',
    ('A','G'): 'R', ('G','A'): 'R', ('C','T'): 'Y', ('T','C'): 'Y',
    ('A','C'): 'M', ('C','A'): 'M', ('G','T'): 'K', ('T','G'): 'K',
    ('A','T'): 'W', ('T','A'): 'W', ('G','C'): 'S', ('C','G'): 'S',
}

samples = []
sequences = {}

with open(vcf_file) as f:
    for line in f:
        if line.startswith('##'):
            continue
        if line.startswith('#CHROM'):
            fields = line.strip().split('\t')
            samples = fields[9:]
            for s in samples:
                sequences[s] = []
            continue
        fields = line.strip().split('\t')
        ref = fields[3]
        alt = fields[4]
        alleles = [ref] + alt.split(',')
        for i, s in enumerate(samples):
            gt_field = fields[9 + i].split(':')[0]
            gt = gt_field.replace('|', '/').split('/')
            if '.' in gt:
                sequences[s].append('N')
            else:
                a1 = alleles[int(gt[0])]
                a2 = alleles[int(gt[1])] if len(gt) > 1 else a1
                base = IUPAC.get((a1, a2), 'N')
                sequences[s].append(base)

n_samples = len(samples)
seq_len = len(sequences[samples[0]]) if samples else 0

with open(out_file, 'w') as f:
    f.write(f' {n_samples} {seq_len}\n')
    for s in samples:
        name = s[:10].ljust(10)
        seq = ''.join(sequences[s])
        f.write(f'{name}{seq}\n')

print(f'PHYLIP alignment: {n_samples} accessions x {seq_len} SNPs')
print(f'Saved to: {out_file}')
"

echo "========= STEP 3: Run IQ-TREE ========="
cd "$PHYLO_DIR"

iqtree2 -s "${CROP_PREFIX}_alignment.phy" \
        -m MFP+ASC \
        -bb 1000 \
        -alrt 1000 \
        -nt AUTO \
        --prefix "${CROP_PREFIX}_iqtree" \
        -redo

echo ""
echo "========= IQ-TREE Complete ========="
echo "Tree file: $PHYLO_DIR/${CROP_PREFIX}_iqtree.treefile"
echo "Log file:  $PHYLO_DIR/${CROP_PREFIX}_iqtree.log"

if [ -f "$PHYLO_DIR/${CROP_PREFIX}_iqtree.log" ]; then
    grep 'Best-fit model' "$PHYLO_DIR/${CROP_PREFIX}_iqtree.log" | head -1
fi
