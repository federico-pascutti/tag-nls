# tagnls: TAG species from neutral-loss MS/MS

Identification and quantification of triacylglycerol (TAG) molecular species from **direct-infusion ESI-MS/MS neutral-loss scans** (shotgun lipidomics, [M+NH4]+ adducts, triple quadrupole), following the method of Li et al. 2014 (*Plant J* 77:160; *Sci Rep* 4:6581).

Each neutral-loss scan (NL of RCOOH + NH3) reports which TAG precursors carry one fatty acid (FA). `tagnls`:

1. Matches the precursors to a TAG table.
2. Corrects isotope overlaps, within and across scans.
3. Normalises to an internal standard and subtracts a blank.
4. Reconstructs the FA combinations consistent with each TAG's C:D.
5. Quantifies every species.

It grew out of an R workflow I wrote during my PhD. The R version (`R/tag_nls.R`) is kept in step with the Python package and validated against it table by table. A step-by-step description of the method is in [`docs/explicacion_paso_a_paso.md`](docs/explicacion_paso_a_paso.md) (Spanish).

## Features

- **Any fatty acid, any internal standard.** Each FA scan is mapped explicitly to its file; FA masses and formulas come from the `C:D` label. Standards are located by their TAG name (e.g. `"51:3"` for tri17:1), optionally in their own scan.
- **Isotope correction as in Li et al. 2014:**
  - The M+2 fraction is computed from the product ion and applied in cascade.
  - Neutral-fragment M+2 overlap between scans of FAs that differ by one double bond is also removed.
  - A fixed-fraction mode is kept for comparison.
- **Blank subtraction** from an internal-standard-only run (normalised) or a solvent run (intensity).
- **Three quantification methods:**
  - `li2014`: mean of each species' unique FAs. Candidates without a unique FA are obtained by difference, or reported as a group.
  - `unique_fa`: one unique FA chosen by a preference list (simpler; unresolved species are flagged).
  - `nnls`: non-negative least squares over all FA channels of a TAG, with identifiability flags (Python only).
- **Absolute units:** amounts in the unit of the standard (e.g. nmol), mol %, and amount per mg of sample. Optional per-TAG response factors (AF_TAG) and per-FA factors (AF_FA).
- **Safety checks:** one file cannot feed two FAs, missing files stop the run, the standard must be found near its m/z, and unquantified species are reported.
- **Excel-safe outputs:** an `.xlsx` with FA labels kept as text, so Excel does not turn `12:0` into a time.
- **Figures for every run** (PNG + SVG/PDF):
  - species profile (dot plot, one colour per sample);
  - composition by chain length and unsaturation;
  - FA profile;
  - a TAG × FA heatmap per sample, for quality control;
  - log2 change relative to a reference sample.

## Install

```bash
git clone https://github.com/federico-pascutti/tag-nls.git
cd tag-nls
pip install -e ".[dev]"
```

## Quick start (synthetic data)

```bash
python examples/make_synthetic.py examples/synthetic      # known composition + blank run
tagnls run examples/synthetic/config.toml -o results/     # Li et al. 2014 method, two samples + figures
tagnls run examples/synthetic/config_nnls.toml -o results_nnls/
tagnls run examples/synthetic/config_unique_fa.toml -o results_unique_fa/   # simpler settings
```

Input: one centroided peak list per NL scan (`m/z,int,r.int.`, as exported from MassLynx or mMass). All settings live in a TOML file; see [`examples/synthetic/config.toml`](examples/synthetic/config.toml).

| Output | Content |
|---|---|
| `<sample>_features.csv` | Each TAG × FA signal through every correction step |
| `<sample>_tag_table.csv` | Species, amount, % profile, `status` (resolved / by_difference / group / unresolved) |
| `<sample>_fa_profile.csv` | FA composition implied by the TAG table |
| `all_tags.csv`, `results.xlsx` | All samples side by side |
| `species_profile`, `composition`, `fa_profile` | Figures comparing all samples |
| `<sample>_tag_fa` | TAG mass × FA scan matrix of one sample (QC) |
| `log2_change` | log2(sample / reference) per species, when `[plots] reference` is set |

## Accuracy on synthetic data

The synthetic set has 18 species, including TAGs where several FA combinations are possible, plus a blank with background signal. Sum of absolute errors in the mol % profile:

| Pipeline | Error (pp) |
|---|---:|
| `unique_fa`: endogenous IS, fixed 13 % M+2 fraction, no blank | 28.2 |
| `li2014` + product-ion and cross-scan isotope correction + blank | 3.1 |
| `nnls` with the same corrections | 2.2 |

## Validation

```bash
pytest                          # 13 tests, including R parity when Rscript is available
bash validation/run_parity.sh   # R vs Python on three configurations
```

The R script and the Python package agree to a relative difference below 1e-14 on every output column.

## Limitations

- Species are reported as FA combinations; sn-positions are not resolved.
- Per-TAG response factors (AF_TAG) require synthetic TAG standards measured on the same instrument. Without them every TAG is given AF_TAG = 1.
- Neutral-loss efficiency also depends on sn-position. The per-FA factors (AF_FA, from GC) correct only for the average effect.
- With an endogenous internal standard (e.g. tripalmitin), that TAG cannot be measured in the sample. A non-endogenous standard (odd-chain or deuterated) avoids this.

## License

MIT
