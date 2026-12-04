# Ensemble ML for Clinical Variant Prioritisation

A research and learning project that builds an explainable machine-learning model to estimate whether a human **missense variant** resembles ClinVar-labelled **pathogenic** or **benign** variants, and tests whether the model generalises to **genes it has never seen**.

> **Research use only.** A model score is not a clinical diagnosis and is not an ACMG/AMP classification. Nothing in this repository should be used for clinical decision-making.

## Project status

| Stage | Description | Script | Status |
|---|---|---|---|
| 1 | Environment and ClinVar download (GRCh38) | n/a | Done |
| 2 | Label curation: missense SNVs, review filter, deduplication | `01_parse_clinvar.py` | Done |
| 3 | VEP annotation and feature table | `02_build_features.py` | Done |
| 4 | Exploratory data analysis | `03_eda.py` | Done |
| 5 | Baseline models, gene-held-out validation, feature-set ablation | `04_train_baselines.py` | Script written and smoke-tested on synthetic data; not yet run on the real table |
| 6 | Hyperparameter tuning, SVM, ensembles, calibration | n/a | Planned |
| 7 | SHAP explainability and error analysis | n/a | Planned |
| 8 | Final test-set evaluation and 2+ star robustness check | n/a | Planned |
| 9 | Application to a VEP-annotated VCF (HG00096, demonstration only) | n/a | Planned |

## Objectives

- Build a traceable variant dataset with defensible labels and recorded provenance.
- Extract biological and computational features from VEP annotation.
- Compare a prevalence baseline, logistic regression, Random Forest, XGBoost, SVM and ensembles.
- Evaluate with leakage-resistant validation (gene-held-out splits), not accuracy alone.
- Run an ablation to separate what the model learns from substitution biology, population frequency and existing predictor scores.
- Explain model behaviour with permutation importance and SHAP.

## Repository structure

```
.
├── README.md
├── docs/
│   └── label_policy.md                  # exact inclusion/exclusion rules
├── scripts/
│   ├── 01_parse_clinvar.py              # ClinVar VCF -> labelled missense-SNV table + VEP input VCF
│   ├── 02_build_features.py             # VEP output + labels -> feature table
│   ├── 03_eda.py                        # exploratory analysis
│   └── 04_train_baselines.py            # gene-held-out baselines and ablation
├── results/
│   ├── reports/                         # curation, feature, EDA and baseline reports
│   └── figures/                         # EDA figures
├── logs/                                # not tracked
└── data/                                # not tracked (reproducible, see below)
```

Large data files are excluded from version control (see `.gitignore`).

## Data

- **Source:** ClinVar GRCh38 VCF from NCBI (`https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz`).
- **Release used:** file dated **2026-11-29** (stored in every output row as `clinvar_file_date`).
- **Reference build:** GRCh38. Chromosome names follow ClinVar (no `chr` prefix).
- **Annotation:** Ensembl VEP, offline GRCh38 cache. *Add your VEP version and cache release here* (`/home/wellgenome/ensembl-vep/vep --help | head -n 8`).

ClinVar changes monthly, so a newer release will give slightly different counts.

## Label policy

Full details in [`docs/label_policy.md`](docs/label_policy.md).

| ClinVar `CLNSIG` | Label | Handling |
|---|---|---|
| Pathogenic, Likely pathogenic | 1 | Included |
| Benign, Likely benign | 0 | Included |
| Uncertain significance, conflicting, risk factor, drug response, mixed terms | none | Excluded |

- **Scope:** single-nucleotide variants whose molecular consequence includes `missense_variant`.
- **Review status:** at least 1 review star.
- **Deduplication:** variant key `GRCh38:chrom:pos:ref:alt`; duplicates with conflicting labels are removed.

## Results by stage

### Stage 2: label curation

| Step | Records |
|---|---|
| Total ClinVar records | 4,621,475 |
| Missense SNVs | 2,595,709 |
| Clean pathogenic or benign label | 227,542 |
| Pass review filter (1+ stars) | **211,010** (62,647 pathogenic, 148,363 benign) |

The benign class is mostly single-submitter (105,104 of 148,363 at 1 star), so raising the cut-off to 2+ stars would remove most benign examples. The 2+ star subset (69,444 variants) is kept for a robustness check instead.

### Stage 3: VEP annotation and feature table

| Step | Variants |
|---|---|
| Labelled variants | 211,010 |
| VEP rows returned | 211,005 (5 variants had no annotation) |
| Picked transcript not missense (dropped) | 19,639 |
| **Final feature table** | **191,366** (58,126 pathogenic, 133,240 benign, 14,351 genes) |

Dropped picked consequences were mostly upstream/downstream gene variants (10,353; a neighbouring gene's MANE transcript won the pick), synonymous, intronic and UTR variants (about 6,700; ClinVar's missense tag came from another transcript) and start-lost, stop-gained and splice-donor variants (about 1,800). About 7.2% of pathogenic and 10.2% of benign variants were dropped; the pathogenic fraction moved only from 0.297 to 0.304.

VEP command used:

```bash
vep -i data/processed/clinvar_labelled_missense.vcf \
    -o data/processed/clinvar_vep.tsv --tab --force_overwrite \
    --offline --cache --dir_cache ~/.vep \
    --species homo_sapiens --assembly GRCh38 \
    --fork 4 --symbol --canonical --mane \
    --sift b --polyphen b --af_gnomade --af_gnomadg \
    --pick --stats_file results/reports/vep_summary.html
```

Features built: SIFT and PolyPhen scores and labels; gnomAD exome and genome allele frequency, their maximum, and an explicit `af_missing` flag; consequence; reference and alternate amino acid; BLOSUM62, hydrophobicity change and residue-volume change.

### Stage 4: exploratory analysis

Class balance: 30.4% pathogenic (no-skill PR-AUC = 0.304).

**Missingness carries label information for allele frequency, not for SIFT or PolyPhen.**

| Feature | Missing in benign | Missing in pathogenic | AUC of the is-missing flag |
|---|---|---|---|
| af_gnomad_max | 10.1% | 67.6% | 0.79 |
| polyphen_score | 6.2% | 10.5% | 0.52 |
| sift_score | 3.0% | 1.2% | 0.49 |

**Single-feature discrimination** (rows where the feature is present; oriented AUC):

| Feature | Oriented AUC | Average precision | Direction |
|---|---|---|---|
| SIFT score | 0.895 | 0.698 | lower = pathogenic |
| PolyPhen-2 score | 0.891 | 0.786 | higher = pathogenic |
| gnomAD allele frequency (max) | 0.833 | 0.438 | lower = pathogenic |
| BLOSUM62 | 0.695 | 0.449 | lower = pathogenic |
| Hydrophobicity change | 0.558 | 0.424 | |
| Volume change | 0.534 | 0.396 | |

SIFT and PolyPhen alone are strong benchmarks; a learned model has to beat them to add value.

**Allele frequency partly defines the labels.** 67.6% of pathogenic variants are absent from gnomAD versus 10.1% of benign; only 0.1% of pathogenic variants have a frequency above 1e-3, compared with 23.6% of benign variants. ACMG/AMP criteria use population frequency as evidence (common = benign, absent = supportive of pathogenic), so frequency partly encodes how the labels were assigned. This is why every model is also run without allele frequency.

**Gene structure.** The median gene has only 5 variants. Of the 7,253 genes with at least 5 variants, 4,736 (65%) are at least 95% one class, covering 43% of all variants. Labels are strongly gene-dependent, so a random split lets a model exploit gene-correlated patterns. Validation is therefore gene-held-out.

**Other findings.** Allele-frequency columns are highly correlated (Spearman 0.89 to 0.98) and SIFT vs PolyPhen is -0.74. Missense variants that also affect the splice region are 58.5% pathogenic compared with 29.5% for plain missense (about 3% of variants).

Figures: `results/figures/eda_*.png`. Full report: `results/reports/eda_report.md`.

### Stage 5: baselines and ablation (in progress)

`04_train_baselines.py` assigns each **gene** to train (70%), validation (15%) or test (15%), saves the assignment, and scores models on the validation set only. The test partition is never scored until the final evaluation.

| Feature set | Contents |
|---|---|
| 1_substitution_only | consequence, amino acids, BLOSUM62, hydrophobicity, volume |
| 2_plus_AF (Model A) | 1 plus gnomAD allele frequency |
| 3_plus_SIFT_PolyPhen (Model B) | 2 plus SIFT and PolyPhen |
| 4_SIFT_PolyPhen_noAF | 1 plus SIFT and PolyPhen, without allele frequency |

Models: prevalence baseline, logistic regression, Random Forest, XGBoost. XGBoost is also repeated on a random split to quantify how much a random split overstates performance.

*Results will be added here once the script has been run on the full table.*

## Reproducing the pipeline

### 1. Environment

```bash
conda create -n variant_ml python=3.11 -y
conda activate variant_ml
pip install pandas numpy scipy matplotlib seaborn scikit-learn xgboost \
            imbalanced-learn shap joblib jupyterlab cyvcf2 biopython
```

### 2. Download ClinVar

```bash
mkdir -p data/raw data/processed results/reports results/figures logs
cd data/raw
wget https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
wget https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi
cd ../..
```

### 3. Curate labels

```bash
python scripts/01_parse_clinvar.py \
    --input data/raw/clinvar.vcf.gz --outdir data/processed \
    --report results/reports/clinvar_curation_report.md --min-stars 1
```

### 4. Annotate with VEP

Use the VEP command shown under Stage 3 (takes roughly an hour or more on a laptop; run it in `tmux`).

### 5. Build the feature table

```bash
python scripts/02_build_features.py \
    --labels data/processed/clinvar_labelled_missense.csv \
    --vep    data/processed/clinvar_vep.tsv \
    --out    data/processed/clinvar_features.csv \
    --report results/reports/feature_report.md
```

### 6. Exploratory analysis

```bash
python scripts/03_eda.py \
    --features data/processed/clinvar_features.csv \
    --spec     data/processed/feature_columns.json \
    --figdir   results/figures \
    --report   results/reports/eda_report.md
```

### 7. Baseline models

```bash
# quick smoke test
python scripts/04_train_baselines.py \
    --features data/processed/clinvar_features.csv \
    --splits-out data/processed/split_gene_holdout.csv \
    --report results/reports/baseline_report.md \
    --results-csv results/reports/baseline_results.csv \
    --max-rows 20000 --fast

# full run: same command without --max-rows and --fast
```

## Design decisions

- **Missense SNVs first.** Indels and loss-of-function variants have different features and label structure, so they will be separate models. A combined model could score well by learning "frameshift means pathogenic" rather than solving the harder missense problem.
- **One transcript per variant.** VEP `--pick` gives a consistent transcript policy. Variants whose picked transcript is not missense are dropped and counted.
- **Missing values are not zero.** Missing allele frequency is kept as missing, with an explicit flag. Imputation (median plus indicator) is fitted on training data only; XGBoost uses native missing-value handling.
- **Split by gene.** All variants of a gene stay in one partition. The split is saved so every later stage uses the identical partition.
- **Ablation over claims.** Feature sets with and without allele frequency, and with and without SIFT/PolyPhen, show how much of any performance comes from each source.

## Leakage safeguards

- `feature_columns.json` lists the exact numeric and categorical feature columns; every provenance column (`clnsig`, `clnrevstat`, `review_stars`, `conditions`, IDs, release date) is listed as never-a-feature. Training code selects columns from that explicit list instead of dropping only the label.
- Allele frequency is partly label-defining (see Stage 4), hence the no-AF ablation.
- SIFT and PolyPhen (and any later CADD or REVEL scores) may have been trained on related data; Model A and Model B are always compared.
- Variants listing more than one gene (about 11%) are assigned to their first listed gene for splitting.
- The test partition is untouched until the final evaluation.

## Limitations

- ClinVar classifications are not error-free ground truth; submission bias, gene-specific evidence and changing classifications affect any model trained on them.
- Performance on a random split is not evidence of clinical usefulness, which is why validation is gene-held-out.
- Model probabilities are only meaningful if calibrated; calibration is checked before any probability is reported.
- Not yet included: CADD, REVEL and conservation scores, which need large separate files.

## Resources

- [ClinVar downloads](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/)
- [Ensembl VEP documentation](https://www.ensembl.org/info/docs/tools/vep/index.html)
- [scikit-learn](https://scikit-learn.org/), [XGBoost](https://xgboost.readthedocs.io/), [SHAP](https://shap.readthedocs.io/)
- [ClinGen](https://clinicalgenome.org/)

## Author

Abishek T. MSc Bioinformatics.

## License

Add a `LICENSE` file before publishing (for example MIT). ClinVar data is public and provided by NCBI; follow NCBI's data-use guidelines when redistributing derived data.
