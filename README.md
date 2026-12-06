# Clinical Antiviral Resistance Mutation Mapping & 3D Structural Genomics (HIV-1 Protease)

[![Bash](https://img.shields.io/badge/Pipeline-Linux%20%2F%20Bash-1e293b.svg)](https://www.gnu.org/software/bash/)
[![Python 3.11](https://img.shields.io/badge/Python-3.11-blue.svg)](https://www.python.org/)
[![Biopython](https://img.shields.io/badge/Structural-Biopython-0f766e.svg)](https://biopython.org/)
[![Stanford HIVdb](https://img.shields.io/badge/Data-Stanford%20HIVdb-b91c1c.svg)](https://hivdb.stanford.edu/)

A reproducible **Linux/Bash + Python biostatistics + 3D structural biology** pipeline analyzing **2,171 real clinical HIV-1 patient isolates** from the **Stanford HIV Drug Resistance Database (HIVdb)** across **8 FDA-approved protease inhibitors** (`NFV`, `IDV`, `SQV`, `LPV`, `ATV`, `FPV`, `TPV`, `DRV`), mapping statistically validated **Darunavir (`DRV`)** resistance mutations onto the 1.30 Å HIV-1 protease homodimer crystal structure (**`PDB: 2IEN`**).

---

## 1. Clinical & Therapeutic Context

HIV-1 protease is a symmetric **99-amino-acid homodimer** essential for viral maturation. While first-generation protease inhibitors (such as Nelfinavir and Indinavir) fail rapidly as resistance mutations accumulate, **Darunavir (`DRV`)** was structure-guided to form tight hydrogen bonds with the protease backbone, conferring a **high genetic barrier to resistance**.

Understanding **which mutations drive clinical failure**, **how drugs cluster in cross-resistance**, and **whether resistance acts through direct drug contact vs. distal allosteric/compensatory remodeling** is essential for clinical resistance surveillance and next-generation antiviral drug design.

---

## 2. Hybrid Linux/Bash + Python Pipeline Architecture

```text
Stanford HIVdb (PI_DataSet.txt, 2,171 clinical isolates) + RCSB PDB (2IEN.pdb, 1.30 Å)
        │
        ▼  scripts/01_bash_qc_and_cohort_split.sh   [Linux / Git Bash: awk, grep, cut, sort, uniq, wc]
CLI Quality Control, Per-Drug Availability Audit, DRV Stratified Cohorts (198 High-Res vs 688 Susc)
        │
        ▼  src/analyze_resistance_mutations.py      [Python: pandas, SciPy Fisher Exact + BH-FDR, seaborn]
Mutation- & Position-Level Enrichment, 8-Drug Genetic Barrier & Cross-Resistance Matrix (Fig 1)
        │
        ▼  src/map_mutations_3d.py                  [Python: Biopython PDBParser, homodimer 3D distances]
3D Structural Mapping onto HIV-1 PR Homodimer + Darunavir (017), Active-Site vs Distal Shell (Fig 2)
```

---

## 3. Clinical Genotype–Phenotype Landscape (8 FDA-Approved Drugs)

![Clinical HIV-1 Protease Resistance Landscape](results/figures/fig1_clinical_resistance_landscape.png)

### Key Clinical Biostatistics Findings (`results/tables/mutation_drv_association.csv` & `drug_genetic_barrier_summary.csv`)

1. **Top Darunavir (`DRV`) Resistance Mutations** (High-Resistance $\ge 10\times$ fold-change, $n=198$ vs. Susceptible $< 3\times$, $n=688$; two-sided Fisher's exact test + Benjamini-Hochberg FDR):

| Mutation | DRV-Res Freq (%) | DRV-Susc Freq (%) | Odds Ratio | Median DRV Fold-Change | BH-FDR $q$-value | 3D Distance to DRV (`2IEN`) | Mechanism |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`V32I`** | 52.0% | 2.0% | **50.4** | **53.0×** | $8.1 \times 10^{-61}$ | **3.33 Å** | Active-Site Pocket |
| **`I84V`** | 61.1% | 4.5% | **32.7** | 14.0× | $8.1 \times 10^{-64}$ | **3.72 Å** | Active-Site Pocket |
| **`I47V`** | 32.3% | 1.2% | **38.4** | **51.0×** | $1.6 \times 10^{-35}$ | **4.05 Å** | Active-Site Flap |
| **`I54M`** | 20.7% | 0.4% | **51.6** | **51.0×** | $5.0 \times 10^{-24}$ | 7.65 Å | Flap Hinge |
| **`I54L`** | 28.3% | 0.9% | **41.6** | **45.0×** | $1.3 \times 10^{-31}$ | 7.65 Å | Flap Hinge |
| **`L33F`** | 64.1% | 4.9% | **33.8** | 16.0× | $5.7 \times 10^{-67}$ | 7.93 Å | Distal / Core |
| **`L89V`** | 26.3% | 0.9% | **37.6** | **65.5×** | $6.7 \times 10^{-29}$ | 9.87 Å | Distal / Core |
| **`L90M`** | 74.8% | 18.5% | **13.0** | 6.2× | $4.7 \times 10^{-47}$ | 9.30 Å | Distal / Core |

2. **Quantified Genetic Barrier Across 8 Protease Inhibitors:**
   - First-generation **Nelfinavir (`NFV`)** shows **45.0%** high-level clinical resistance ($\ge 10\times$, median **15 mutations**).
   - High-barrier salvage agents **Darunavir (`DRV`, 19.9% resistant)** and **Tipranavir (`TPV`, 9.8% resistant)** require a **median of 19 accumulated protease mutations** to reach $\ge 10\times$ resistance.
   - Panel D demonstrates the threshold effect quantitatively: **0%** of clinical isolates with 0–7 mutations exhibit $\ge 10\times$ DRV resistance, rising to **4%** at 8–11 mutations, **16%** at 12–15 mutations, and **57%** at $\ge 16$ mutations.
3. **Clinical Cross-Resistance Architecture (Panel C):**
   - **Darunavir (`DRV`)** shares its strongest cross-resistance with structurally related **Fosamprenavir (`FPV`, Spearman $\rho = 0.91$)** and **Lopinavir (`LPV`, $\rho = 0.86$)**.
   - **Tipranavir (`TPV`)** exhibits the most orthogonal resistance profile ($\rho = 0.59\text{–}0.73$), reflecting its distinct non-peptidic dihydropyrone scaffold.

---

## 4. 3D Structural Mapping onto HIV-1 Protease (`PDB: 2IEN`, 1.30 Å)

![3D Structural Mapping of Darunavir Resistance](results/figures/fig2_3d_structural_resistance_map.png)

### Key Structural Virology Insight: High-Barrier Resistance Is Predominantly Allosteric & Compensatory

Mapping all **29 major Darunavir-associated positions** (position-level FDR $< 0.01$ and $\text{OR} \ge 4.0$) onto the 1.30 Å homodimer crystal bound to Darunavir (`ligand 017`) reveals a striking mechanistic distribution (`results/tables/structural_3d_resistance_map.csv`):

- **Only 5 of 29 (17.2%) major DRV resistance positions directly contact Darunavir within 5.0 Å:** `V32I` (`3.33 Å`), `I84V` (`3.72 Å`), `I47V` (`4.05 Å`), `V82A` (`3.52 Å`), and `L76V` (`4.32 Å`).
- **4 of 29 (13.8%) sit in the mobile Flap Hinge (`45–55`):** `M46I`, `F53L`, `I54V/L/M`, and `K55R`, modulating flap opening/closing kinetics over the active cavity.
- **20 of 29 (69.0%) lie in the Distal Allosteric / Compensatory Shell ($> 5.0\text{ Å}$):** including `L10I/F` (`8.56 Å`), `L33F` (`7.93 Å`), `L90M` (`9.30 Å`), `L89V` (`9.87 Å`), `V11I` (`12.46 Å`), and `A71V` (`15.35 Å`).
- Consequently, the median 3D distance of major DRV positions to the drug (**`9.87 Å`**) is **not significantly smaller** than non-associated positions (**`11.29 Å`**, Mann-Whitney U $p = 0.179$). Rather than failing from a single active-site clash, clinical Darunavir resistance requires a **cooperative network** of primary pocket substitutions supported by distal core/flap mutations that reshape binding energetics and rescue catalytic fitness.

---

## 5. Limitations & Scientific Considerations

1. **Marginal Association vs. Epistasis (Co-Mutation):** Single-mutation Fisher tests capture strong individual enrichments, but highly resistant DRV isolates carry a median of 19 mutations; some distal mutations (e.g., `A71V`, `L10I`) act primarily as **compensatory fitness enhancers** co-selected alongside primary active-site mutations (`V32I`, `I84V`, `I47V`). Multivariate penalized regression or epistatic interaction modeling is needed to isolate independent causal effects.
2. **Static Crystal Structure:** `2IEN.pdb` captures a single closed-flap holo state; flap dynamics (`I54L/M`, `M46I`) and backbone plasticity are best interrogated further with molecular dynamics (MD) simulations.

---

## 6. Reproducibility

```bash
# 1. Create and activate lightweight Mamba environment
mamba env create -f environment.yml
mamba activate hiv-resistance

# 2. Run Linux/Bash clinical QC and cohort stratification (Linux / macOS / Windows Git Bash)
bash scripts/01_bash_qc_and_cohort_split.sh

# 3. Run clinical genotype-phenotype biostatistics & 3D structural mapping
python src/analyze_resistance_mutations.py
python src/map_mutations_3d.py
```

### Repository Structure
```text
hiv1-protease-resistance-mapping/
├── data/
│   ├── raw/            # Stanford HIVdb PI_DataSet.txt (2,171 isolates) & PDB 2IEN.pdb (1.30 Å)
│   └── processed/      # Bash QC summaries & Darunavir stratified cohorts
├── scripts/
│   └── 01_bash_qc_and_cohort_split.sh   # Native Linux/Bash text-processing pipeline
├── src/
│   ├── analyze_resistance_mutations.py  # Fisher exact + BH-FDR, 8-drug genetic barrier & cross-resistance
│   └── map_mutations_3d.py              # Homodimer 3D drug-distance & structural zone mapping
├── results/
│   ├── tables/         # Bash QC report, mutation/position stats, 8-drug matrices, 3D distance table
│   └── figures/        # High-resolution (300 DPI) Figs 1–2
├── environment.yml
└── README.md
```
