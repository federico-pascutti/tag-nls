# R version

`tag_nls.R` implements the same method and options as the Python package (except `nnls`, which is Python-only). With the same settings both give the same tables; see `validation/run_parity.sh`.

## Usage

1. Put the NL peak lists of one sample (`10_0.txt`, `12_0.txt`, …) in a folder.
2. Edit the SETTINGS block at the top of the script:
   - `sample_id` and `mass_mg`.
   - `fa_files` and `standard_files`.
   - The internal standards.
   - The isotope model, the blank and the method.
3. Run the script from that folder (in RStudio: *Source*).

The script writes `<sample_id>_features.csv`, `<sample_id>_tag_table.csv` and `<sample_id>_fa_profile.csv`.

Figures (PNG + PDF) need ggplot2 (`install.packages("ggplot2")`); without it they are skipped. To compare samples, run each sample, then set `plot_samples <- c("M1", "M2", "M3")` (and optionally `plot_reference <- "M1"`) on the last run: the script reads their results from `output_dir`.

By default the TAG table is computed from formulas (`tag_db_file <- NA`). To use a LIPID MAPS export instead, set `tag_db_file <- "TAGs.csv"`.

Requires R ≥ 4.1 with dplyr ≥ 1.1 and tidyr; ggplot2 for figures.
