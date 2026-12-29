# Phylogenetic Analysis of Atacama Desert Soil Microbiome (ML & Bayesian Inference)

In this project, I built a multi-method phylogenetic workflow combining **Maximum Likelihood (IQ-TREE 3)** and **Bayesian Inference (MrBayes 3.2)** to study the evolutionary relationships among dominant bacterial taxa from hyper-arid Atacama Desert soil samples, rooted with an archaeal outgroup.

---

## 📁 What's Inside

* **`images/`** — Quartet likelihood mapping plot and the final annotated iTOL phylogenetic tree.
* **`results/`** — Curated 16S rRNA sequences (`atacama_41_taxa.fasta`), trimmed alignment (`aligned_trimmed.fasta`), symmetry and root test outputs, IQ-TREE log, and the merged consensus tree (`hybrid_final.suptree`).

---

## 🔬 Step-by-Step Workflow & Results

### 1. Sequence Selection & Alignment (`MAFFT` + `TrimAl`)
* Selected the top 40 most abundant bacterial ASVs from my Atacama 16S dataset along with one basal archaeal sequence (*Nitrososphaeraceae*, labeled `OUTGROUP_Archaea`) to root the tree.
* Aligned the sequences using **MAFFT (`--auto`)** and removed poorly aligned gap regions with **TrimAl (`-automated1`)**.

### 2. Checking Phylogenetic Signal (`Symmetry Test` & `Likelihood Mapping`)
* **Tests of Symmetry (`--symtest-only`):** Checked whether the alignment violated stationarity or homogeneity assumptions. All p-values were well above 0.05 (**`SymPval = 0.810`**, **`MarPval = 0.484`**, **`IntPval = 0.910`**), showing no compositional bias.
* **Likelihood Mapping (`-lmap 2000`):** Evaluated 2,000 random quartets to see if these short 16S amplicons held enough phylogenetic signal. Roughly **77% of quartets** fell into the resolved corner and lateral regions.

![Likelihood Mapping Quartet Plot](images/01_likelihood_mapping.jpg)

### 3. Maximum Likelihood Tree & Root Testing (`IQ-TREE 3`)
* **Model Selection & Branch Support:** Used **ModelFinder (`-m MFP`)** to pick the best-fit substitution model and calculated branch support using **1,000 replicates** each of **SH-aLRT**, **aBayes**, and **Ultrafast Bootstrap 2 (`UFBoot2` with `-bnni`)**.
* **Testing Root Placement (`UNREST`):** Ran a non-reversible model test (`--root-test`) to check root placement independently of outgroup assumptions. The basal split separating `OUTGROUP_Archaea` from Bacteria (`Branch ID 1`) was supported with **`p-AU = 0.633`** (not rejected).

### 4. Bayesian Inference & Model Jumping (`MrBayes 3.2`)
* Ran two independent **MCMC** runs (4 chains each) using **Reversible-Jump GTR Model Jumping (`lset nst=mixed rates=invgamma`)** across 203 substitution models until the runs converged (**`ASDSF < 0.01`**).
* Mapped the Bayesian Posterior Probabilities (`BI%`) onto the ML tree topology via `iqtree -sup` to combine both support metrics into a single tree.

### 5. Final Tree Visualization (`iTOL`)
To make the final hybrid phylogeny publication-ready, I customized the tree in **iTOL** with the following settings:
* **Rooting & Layout:** Rooted the tree at `OUTGROUP_Archaea` (`Re-root the tree here`) using a **Rectangular** layout, right-aligned leaf labels (`Arial, 20 px`), and `2 px` branch thickness.
* **Branch Support Display:** Displayed hybrid support values (`SH-aLRT / aBayes / UFBoot2 / BI%`) at the midpoint of branches with a **`70–100%` threshold** (`18 px` font) to highlight well-supported nodes without visual clutter.
* **Multi-Layer Annotations:** Overlaid a colorblind-safe **Okabe-Ito phylum color strip** (`itol_phylum_strip.txt`) alongside a **log10 relative abundance heatmap** (`itol_abundance_heatmap.txt`) comparing `Baquedano` vs. `Yungay` transects, and exported the figure at **300 DPI**.

![Hybrid Phylogenetic Tree](images/02_hybrid_phylogenetic_tree.jpg)

---

## 🛠️ Software & Environment
* **OS:** WSL2 (Ubuntu 22.04 LTS)
* **Tools:** IQ-TREE (`v3.1.4`), MrBayes (`v3.2.7` with BEAGLE), MAFFT, TrimAl (`v1.5.1`)
* **Visualization:** Interactive Tree Of Life (**iTOL v7**)
