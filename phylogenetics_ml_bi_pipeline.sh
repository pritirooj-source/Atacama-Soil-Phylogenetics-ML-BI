#!/bin/bash
# Multi-Method Phylogenetic Pipeline: Maximum Likelihood (IQ-TREE 3) & Bayesian Inference (MrBayes 3.2)
# Dataset: Atacama Desert Soil 16S rRNA (40 Top Bacterial ASVs + 1 Archaeal Outgroup)

# 1. Multiple Sequence Alignment & Trimming
mafft --auto atacama_41_taxa.fasta > aligned.fasta
trimal -in aligned.fasta -out aligned_trimmed.fasta -automated1

# 2. Pre-Tree Data Diagnostics (Symmetry Test & Likelihood Mapping)
iqtree -s aligned_trimmed.fasta --symtest-only
iqtree -s aligned_trimmed.fasta -lmap 2000 -n 0 -m TEST --prefix lmap_check

# 3. Maximum Likelihood Tree (ModelFinder + SH-aLRT + aBayes + UFBoot2 + bnni)
iqtree -s aligned_trimmed.fasta \
  -m MFP \
  -alrt 1000 \
  -abayes \
  -B 1000 \
  -bnni \
  -o OUTGROUP_Archaea_f_Nitrososphaeraceae_g_Candi \
  -T AUTO \
  --prefix ml_iqtree

# 4. Non-Reversible Root Testing (UNREST + AU Root Test)
iqtree -s aligned_trimmed.fasta \
  -m UNREST \
  -B 1000 \
  --root-test -zb 1000 -au \
  -T AUTO \
  --prefix root_test

# 5. Convert Trimmed Alignment to NEXUS Format for MrBayes
cat << 'EOF' > make_nex.py
seqs = {}
with open("aligned_trimmed.fasta") as f:
    curr = None
    for line in f:
        s = line.strip()
        if s.startswith(">"):
            curr = s[1:]
            seqs[curr] = ""
        else:
            seqs[curr] += s

ntax = len(seqs)
nchar = len(next(iter(seqs.values())))
with open("atacama_mb.nex", "w") as out:
    out.write("#NEXUS\nbegin data;\n")
    out.write(f"dimensions ntax={ntax} nchar={nchar};\n")
    out.write("format datatype=dna missing=? gap=-;\nmatrix\n")
    for k, v in seqs.items():
        out.write(f"{k} {v}\n")
    out.write(";\nend;\n")
EOF
python3 make_nex.py

# 6. Bayesian Inference with Reversible-Jump GTR Model Jumping (MrBayes 3.2)
cat << 'EOF' > run_mrbayes.nex
begin mrbayes;
  set autoclose=yes nowarnings=yes;
  execute atacama_mb.nex;
  outgroup OUTGROUP_Archaea_f_Nitrososphaeraceae_g_Candi;
  lset nst=mixed rates=invgamma;
  mcmcp nruns=2 nchains=4 ngen=500000 samplefreq=250 printfreq=25000 diagnfreq=10000 stoprule=yes stopval=0.01;
  mcmc;
  sump;
  sumt conformat=simple;
  quit;
end;
EOF

mb run_mrbayes.nex | tee mrbayes_run.log

# 7. Map Bayesian Posterior Probabilities onto ML Topology (Hybrid Support Tree)
cat << 'EOF' > merge_trees.py
import re

mapping = {}
with open("atacama_mb.nex.run1.t") as f:
    in_trans = False
    for line in f:
        s = line.strip()
        if s.lower() == "translate":
            in_trans = True
            continue
        if in_trans:
            if s.startswith(";"):
                break
            parts = s.rstrip(",;").split()
            if len(parts) >= 2:
                mapping[parts[0]] = parts[1]

def replace_ids(tree_str):
    return re.sub(r'(?<=[(,])(\d+)(?=:)', lambda m: mapping[m.group(1)], tree_str)

trees = []
for fname in ["atacama_mb.nex.run1.t", "atacama_mb.nex.run2.t"]:
    with open(fname) as f:
        run_trees = [line.split("= [&U] ")[1].strip() for line in f if "tree gen." in line]
        trees.extend([replace_ids(t) for t in run_trees[int(len(run_trees)*0.25):]])

with open("all_mb_named_trees.nwk", "w") as out:
    out.write("\n".join(trees) + "\n")
EOF

python3 merge_trees.py
iqtree -sup ml_iqtree.treefile all_mb_named_trees.nwk --prefix hybrid_final

# 8. Generate iTOL Multi-Layer Annotation Datasets (Abundance Heatmap & Okabe-Ito Phylum Strip)
qiime tools export --input-path ../asv-table-ms2.qza --output-path temp_itol
qiime tools export --input-path ../taxonomy.qza --output-path temp_itol
biom convert -i temp_itol/feature-table.biom -o temp_itol/table.tsv --to-tsv

cat << 'EOF' > make_itol_datasets.py
import pandas as pd
import numpy as np
import re

table = pd.read_csv("temp_itol/table.tsv", sep="\t", skiprows=1, index_col=0)
tax = pd.read_csv("temp_itol/taxonomy.tsv", sep="\t", index_col=0)
meta = pd.read_csv("../sample-metadata.tsv", sep="\t", index_col=0)

common_samples = table.columns.intersection(meta.index)
table = table[common_samples]
meta = meta.loc[common_samples]

df = pd.DataFrame({"abundance": table.sum(axis=1), "taxon": tax["Taxon"]}).dropna()
df = df.sort_values("abundance", ascending=False)

def clean_name(prefix, tax_str):
    parts = [p.strip() for p in tax_str.split(";") if len(p.strip()) > 3 and not p.strip().endswith("__")]
    chosen = "_".join(parts[-2:]) if len(parts) >= 2 else parts[-1]
    chosen = re.sub(r'[^A-Za-z0-9_]', '_', chosen)
    chosen = re.sub(r'_+', '_', chosen).strip('_')
    return f"{prefix}_{chosen}"[:45]

archaea = df[df["taxon"].str.contains("d__Archaea", na=False)]
bacteria = df[df["taxon"].str.contains("d__Bacteria", na=False)]

outgroup_id = archaea.index[0]
outgroup_name = clean_name("OUTGROUP_Archaea", archaea.loc[outgroup_id, "taxon"])
top_bact = bacteria.head(40)

selected_ids = [outgroup_id] + list(top_bact.index)
selected_names = [outgroup_name] + [clean_name(f"ASV{i:02d}", top_bact.loc[fid, "taxon"]) for i, fid in enumerate(top_bact.index, 1)]

rel_table = table.div(table.sum(axis=0), axis=1) * 100
baq_samples = meta[meta["transect_name"] == "Baquedano"].index
yun_samples = meta[meta["transect_name"] == "Yungay"].index

with open("itol_abundance_heatmap.txt", "w") as f:
    f.write("DATASET_HEATMAP\nSEPARATOR TAB\nDATASET_LABEL\tTransect_Abundance\nCOLOR\t#ff0000\n")
    f.write("FIELD_LABELS\tBaquedano\tYungay\n")
    f.write("COLOR_MIN\t#f7fbff\nCOLOR_MAX\t#08306b\nSTRIP_WIDTH\t35\nSHOW_INTERNAL\t0\nDATA\n")
    for fid, name in zip(selected_ids, selected_names):
        b_val = np.log10(rel_table.loc[fid, baq_samples].mean() + 0.01)
        y_val = np.log10(rel_table.loc[fid, yun_samples].mean() + 0.01)
        f.write(f"{name}\t{b_val:.3f}\t{y_val:.3f}\n")

phylum_colors = {
    "p__Actinobacteriota": "#E69F00",
    "p__Proteobacteria": "#56B4E9",
    "p__Firmicutes": "#009E73",
    "p__Chloroflexi": "#F0E442",
    "p__Gemmatimonadota": "#CC79A7",
    "p__Verrucomicrobiota": "#D55E00",
    "p__Crenarchaeota": "#999999"
}

with open("itol_phylum_strip.txt", "w") as f:
    f.write("DATASET_COLORSTRIP\nSEPARATOR TAB\nDATASET_LABEL\tPhylum_Classification\nCOLOR\t#000000\n")
    f.write("LEGEND_TITLE\tPhylum (Okabe-Ito Palette)\n")
    f.write("LEGEND_SHAPES\t" + "\t".join(["1"]*len(phylum_colors)) + "\n")
    f.write("LEGEND_COLORS\t" + "\t".join(phylum_colors.values()) + "\n")
    f.write("LEGEND_LABELS\t" + "\t".join([k.replace("p__", "") for k in phylum_colors.keys()]) + "\n")
    f.write("STRIP_WIDTH\t25\nDATA\n")
    for fid, name in zip(selected_ids, selected_names):
        t_str = df.loc[fid, "taxon"]
        col = "#CCCCCC"
        phyl = "Other"
        for p, c in phylum_colors.items():
            if p in t_str:
                col = c
                phyl = p.replace("p__", "")
                break
        f.write(f"{name}\t{col}\t{phyl}\n")
EOF

python3 make_itol_datasets.py
rm -rf temp_itol make_itol_datasets.py
