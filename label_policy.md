# Label policy

Defined before any modelling, so labels cannot be tuned to model results.

- **Source:** ClinVar GRCh38 VCF, file dated 2026-11-29.
- **Scope:** single-nucleotide variants (`CLNVC = single_nucleotide_variant`) whose molecular consequence (`MC`) includes `missense_variant`.
- **Label 1 (positive):** `CLNSIG` contains only Pathogenic and/or Likely pathogenic terms.
- **Label 0 (negative):** `CLNSIG` contains only Benign and/or Likely benign terms.
- **Excluded:** Uncertain significance, conflicting classifications, risk factor, drug response, and any record with mixed or other terms.
- **Review status:** at least 1 star.

  | Stars | `CLNREVSTAT` |
  |---|---|
  | 4 | practice_guideline |
  | 3 | reviewed_by_expert_panel |
  | 2 | criteria_provided, multiple_submitters, no_conflicts |
  | 1 | criteria_provided, single_submitter |
  | 0 | no_assertion_criteria_provided and similar |

- **Variant key:** `GRCh38:chrom:pos:ref:alt`.
- **Duplicates:** identical key and label are collapsed to one record; identical key with conflicting labels are removed.
- **Gene assignment:** first gene listed in `GENEINFO`; the number of genes listed is stored in `n_genes`.
- **Robustness subset:** variants with 2 or more review stars, used for sensitivity analysis only.
- **Not used as features:** `clnsig`, `clnrevstat`, `review_stars`, `conditions`, `variation_id`, `allele_id`, `clinvar_file_date`.

Record any later change to these rules here, with the date and the reason.
