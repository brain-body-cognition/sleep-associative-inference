# Sleep and associative inference

Data, analysis code, and fitted Bayesian models for Wibroe and Lindsay, *No evidence that overnight sleep improves associative inference* (preprint: https://doi.org/10.31234/osf.io/836jh_v1).

The package starts from the final analysis sample of 167 participants (75 AM–PM, 92 PM–AM) and reproduces the reported models, figures, tables, and summary values. Participants are identified by release-specific codes (P001–P167) across the data and fitted models; dates, clock times, time zones, and platform identifiers are omitted.

## Contents

- `data/processed/df_primary.csv` (and `.rds`): trial-level behavioural data for the analysis sample.
- `data/processed/participants.csv` (and `.rds`): participant-level Stanford Sleepiness Scale ratings and retention interval (hours).
- `data/processed/codebook.md`: variable definitions and coding for both files.
- `config/models.yml`: specifications of the 12 reported Bayesian models.
- `_targets.R` and `R/`: pipeline and helper functions for fitting and summarising the models.
- `scripts/`: Quarto reports and R scripts producing the reported results:
  - `04_metacognition.qmd`: T1 confidence and T2 source-classification descriptives.
  - `05_publication_outputs.qmd`: manuscript figures and tables.
  - `06_bayesian_models.qmd`: convergence diagnostics and checks for the saved fits.
  - `high_performers_bayes.qmd`: high-performer subgroup model reported in the supplement.
  - `run_review_response.R`: premise-conditional A–C estimates, sleepiness descriptives, and retention intervals.
  - `brms_emit_assets.R`, `brms_emit_supplement_assets.R`, `brms_emit_sensitivity_assets.R`: write reported model summaries to `outputs/summary.yml`.
- `outputs/models/`: fitted `brms` models (`<model_id>.rds`) with metadata, summaries, predictions, and LOO results, plus subgroup and T1 premise-conditional fits.
- `outputs/figures/publication/`, `outputs/tables/publication/`: manuscript figures and tables.
- `outputs/review_response/`, `outputs/summaries/`, `outputs/summary.yml`: reported summary values and model diagnostics.
- `outputs/reports/`: rendered Markdown reports.
- `environment.yml` and `Env/lock-linux-64.txt`: software environment specification.

## Reproduce from the saved fits

Run from the repository root. Reports write to `outputs/reports/`, and `04` must run before `05`:

```bash
quarto render scripts/04_metacognition.qmd --to gfm --output-dir outputs/reports -P execute.freeze=false
quarto render scripts/05_publication_outputs.qmd --to gfm --output-dir outputs/reports -P execute.freeze=false
quarto render scripts/06_bayesian_models.qmd --to gfm --output-dir outputs/reports -P execute.freeze=false
quarto render scripts/high_performers_bayes.qmd --to gfm --output-dir outputs/reports -P execute.freeze=false
Rscript scripts/run_review_response.R
```

The subgroup and premise-conditional scripts load their saved fits from `outputs/models/`. Remove `high_perf_bayes_ac_hi.rds` or `review_response_t1_both.rds` to refit them.

## Refit all Bayesian models

```bash
ENABLE_BAYES=1 Rscript -e 'targets::tar_make()'
Rscript scripts/brms_emit_assets.R
Rscript scripts/brms_emit_supplement_assets.R
Rscript scripts/brms_emit_sensitivity_assets.R
```

A full refit takes several hours on a multicore machine. The saved fits were sampled on Linux with `brms` 2.22.0 and CmdStan 2.36.0 (sampler settings and seeds are recorded in each model's `.yml` metadata file).

## Environment

`environment.yml` pins the direct dependencies; `Env/lock-linux-64.txt` gives the complete Linux package list (R 4.5.3, Quarto 1.11.4):

```bash
micromamba create -n sleep-associative-inference -f environment.yml
micromamba activate sleep-associative-inference
```

For an exact Linux environment, use `micromamba create -n sleep-associative-inference --file Env/lock-linux-64.txt`.

## Licence

Code: MIT; data, fitted models, and documentation: CC BY 4.0 (see `LICENSE`).

