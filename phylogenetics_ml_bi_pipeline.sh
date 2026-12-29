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
