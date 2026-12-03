# Ensemble Machine Learning for Human Variant Pathogenicity Prioritisation

Research/portfolio project to develop an ML workflow for prioritising human missense SNVs using Ensembl VEP annotations and curated ClinVar labels.

**Status:** Initial ClinVar curation stage. The current labelled table is not yet an ML feature matrix.

## Objective
Train and evaluate classifiers distinguishing ClinVar-labelled pathogenic/likely pathogenic variants (label 1) from benign/likely benign variants (label 0). This is for research prioritisation only—not clinical diagnosis or automated ACMG/AMP classification.

## Workflow
1. Curate GRCh38 ClinVar missense SNVs using conservative review categories.
2. Annotate curated variants consistently with Ensembl VEP.
3. QC labels, duplicates, missingness, class balance and genome build.
4. Build features from population frequencies, SIFT, PolyPhen, conservation and other supported predictors. Never use CLNSIG as a predictor.
5. Compare Logistic Regression, Random Forest, gradient boosting/XGBoost and ensemble models.
6. Evaluate using gene-aware/leakage-resistant validation where feasible; report PR-AUC, ROC-AUC, precision, recall, F1, calibration and confusion matrix.

## Repository layout
```text
data/       # Raw, external and processed data (not committed)
scripts/    # Reproducible scripts
notebooks/  # Exploratory analysis and modelling
models/     # Model artifacts (not committed)
results/    # Figures and reports
logs/
```

## Setup
Ubuntu / Python 3.11:
```bash
conda create -n variant_ml python=3.11 -y
conda activate variant_ml
pip install -r requirements.txt
```

Put the GRCh38 ClinVar VCF at `data/clinvar.vcf.gz`, then run:
```bash
python scripts/01_curate_clinvar.py
```
Output: `data/processed/clinvar_missense_training.csv` and a local SQLite database. This table contains variant identifiers and labels only; VEP annotation and feature QC are still required.

## Data sources
- ClinVar: https://www.ncbi.nlm.nih.gov/clinvar/
- Ensembl VEP: https://www.ensembl.org/info/docs/tools/vep/index.html

Record ClinVar release date, assembly, VEP version/cache, transcript policy and filtering rules for reproducibility.

## Scientific limitations
ClinVar assertions are imperfect labels. Review status is an evidence-quality filter, not a guarantee. Dataset ascertainment, gene composition and annotation coverage can bias models. Avoid leakage between related variants/genes across splits. Missing predictor values are not zero. Model scores are prioritisation signals, not clinical classifications; clinical interpretation requires expert review and broader evidence.

## Data/privacy
Do not commit raw VCFs, large annotation files, patient-identifiable/clinical data, credentials, tokens, local environments or model artifacts. Share derived data only when licence, privacy and redistribution terms allow.

## Milestones
- [x] Repository documentation and initial curation script
- [ ] Run curation and review summary
- [ ] Validate labels and duplicate handling
- [ ] VEP annotation and feature matrix
- [ ] Baseline models and evaluation
- [ ] Ensemble comparison and interpretation

**Disclaimer:** Educational/research project; not a medical device and not for patient-care decisions.
