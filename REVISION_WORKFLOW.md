
# Revision workflow

Start at the repository root with the existing outputs of the [locked workflow](RUN_ORDER.md) at 11aaf17. Use Python 3 with pandas and NumPy, and R with Cairo PNG support. Run in a working copy to regenerate revision files. The commands below use PowerShell.

## Stage 1

    python -B revision_stage1_outputs/stage1_report.py

The report script imports stage1_archive.py. Inputs are history/standardized/historical_long_primary_observed.csv, history/cross_year_analysis/tables/06_eligible_cross_year_gid_candidates.csv and history/validation_portfolio_analysis/tables/01_nonredundant_validation_portfolio.csv.

- 01 counts distinct shared GIDs within pairs of strata and pairs of environments.
- 02 measures the zero-disease average tied rank divided by stratum size and compares it with 0.40.
- 03 examines 104 eligible GIDs. HP1 requires a local check median of at least 50% and IQR of at least 10 percentage points. HP2 requires a check median of at least 70% and a mean of at least 10%.
- 04 compares second minus first sowing across the archive using matched entries and a GID-median sensitivity analysis. HP1 reversals use at least 20 shared GIDs and include quintile ties.

The report and summaries are tracked. Paired records and local ZIP archives stay local under the [data terms](DATA_LICENSE.md).

## Stage 2

    Push-Location revision_stage2_outputs
    Rscript --vanilla reproduce.R
    Pop-Location

This stage reads Stage 1 summaries and locked history tables. It produces Tables 1–3 and S1–S2 as CSV, Figures 3–5 and corrected Figures S1 and S3 as PNG, and supporting data. The two high-pressure supplements remain separate from the 14 core selections. Pedigree tokens alone cannot establish 2NS genotype. The 2022–2023 transition has no selections.

## Stage 3

    Rscript --vanilla revision_stage3_assembly/make_fig1_v2.R

Only the Figure 1 workflow script is tracked in this directory. It writes Fig1_workflow_v2.png locally. Keep assembly outputs and correspondence outside commits.
