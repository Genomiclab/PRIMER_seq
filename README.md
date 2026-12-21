# PRIMER_seq

PRIMER_seq provides the analysis workflow for PRIMER plasma DNA sequencing and CancerPRIMER, a stacked ensemble for multicancer detection and tissue-of-origin prediction.

![CancerPRIMER workflow: methylation and fragmentomic features, a two-layer ensemble, cancer detection and tissue-of-origin prediction.](docs/images/cancerprimer_overview.png)

The schematic illustrates the 12-cancer study. The runnable example below uses simulated lung, colorectal and liver cancer samples, with non-cancer controls.

Five CpG-island methylation features (MM, MHL, Entropy, CHALM and PDR) and two fragmentomic features (end motifs, EM; breakpoint motifs, BPM) enter the model through task-specific marker lists. Each feature type is modelled separately.

At **Level 1**, five learners are fitted for each feature type: elastic-net logistic regression (LR), GBM, linear SVM, XGBoost and CatBoost. The ellipsis in the figure includes XGBoost and CatBoost. Five-fold out-of-fold probabilities form the inputs to a **Level 2 linear SVM**. See [model settings](docs/METHODS.md#ensemble-and-training-presets).

Cancer detection and tissue-of-origin prediction use separately trained ensembles. Detection distinguishes cancer from non-cancer controls; tissue-of-origin training includes cancer cases only. During validation and blinded testing, tissue-of-origin probabilities are generated for detection-positive samples.

The study marker lists are in [`marker_file/`](marker_file/README.md). Training uses these lists by default. Example samples are simulated; participant data and the original fitted models are not included.

[Installation](docs/ENVIRONMENT.md) · [Input formats](docs/INPUTS.md) · [Methods](docs/METHODS.md) · [中文说明](docs/QUICKSTART_zh.md)

## System requirements and installation

The full demo runs on a CPU. It requires no GPU or other specialized hardware. The [Linux benchmark](docs/VERIFICATION.md#full-demo-benchmark) used `--threads 1` on an AMD EPYC 7H12 node. The scheduler allocated six CPUs and 24 GiB of RAM. Peak resident memory was about 7.6 GiB and the output directory occupied 2.4 GiB. Allow extra space for dependencies and temporary files.

| Component | Versions used for the full demo |
| --- | --- |
| Operating system | CentOS Linux 7.9 (x86-64) |
| Python | 3.7.12 with [pinned Python packages](config/requirements-mhap.txt) |
| BAM tools | mHapTools 0.10 with HTSlib 1.10.2, mHapTk 1.0, samtools 1.6, tabix 1.9 |
| R and Bioconductor | R 4.1.3, Bioconductor 3.14 |
| Feature extraction | data.table 1.16.4, Rsamtools 2.10.0, GenomicAlignments 1.30.0, GenomeInfoDb 1.30.1, Biostrings 2.62.0, BSgenome.Hsapiens.UCSC.hg19 1.4.3 |
| Modelling | caret 7.0-1, glmnet 4.1-10, gbm 2.2.2, e1071 1.7-17, xgboost 1.7.11.1, catboost 1.2, doParallel 1.0.17, foreach 1.5.2 |

1. Download the repository or run `git clone https://github.com/Genomiclab/PRIMER_seq.git`. Open a terminal in the repository root.
2. Follow the [installation guide](docs/ENVIRONMENT.md) to set up Python, the BAM tools and R packages. Use the versions above to match the Linux run. The C++ executable `mhaptools` and the Python command `mhaptk` are separate requirements.
3. Run `Rscript scripts/check_environment.R all` and check that all packages and executables are found. The scripts run directly from the repository.

**Installation time.** Allow about 10 minutes with pre-downloaded packages and compatible R binaries. Offline setup took 8 min 40 s on the test system. This included creating a Python environment, installing the Python packages, compiling pytabix, configuring the BAM tools and copying prebuilt R packages into a fresh library. Downloading files, installing the base interpreters and compiling R packages from source take additional time.

## Run the example

From the repository root, choose an output directory that does not already exist. The demo checks dependencies at startup.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export MPLBACKEND=Agg
python3 examples/run_demo.py --out work/demo --threads 1
```

This runs Steps 1–5 with the complete marker panel, all five learners and five folds. It processes one simulated BAM, trains on 160 synthetic samples (Normal, Lung, Colorectum and Liver), and evaluates separate validation and blind sets of 40 samples each. The BAM-derived sample is also scored. All model weights are fitted during the run.

The supplied small synthetic tables are expanded to the full methylation marker panel by `examples/make_study_demo.R`. Generated values are simulated, including values at the study marker coordinates. Full-panel training is CPU intensive: 360 fold models are fitted even with the shortened demo preset. Use a new output directory for each run.

**Expected runtime.** Allow about 90 minutes on a desktop with comparable single-core performance. The complete run took **1 h 24 min 22 s** on the Linux system above, including the built-in dependency check, data preparation, training, prediction and evaluation. Timing is based on one run on a compute node. Desktop time is an estimate and depends on CPU speed, memory and storage.

### Expected output

A successful run prints `Completed:` followed by the output path and creates `work/demo/COMPLETED.txt`. The paths below are relative to `work/demo/`.

| Path | What to check |
| --- | --- |
| `step1/` | Indexed mHap file, 27,718 rows in `cgi.tsv`, and 15,625 six-base motifs in each of `motifs.tsv`, `EM.tsv` and `BPM.tsv` (including motifs with N). The matrices retain the 4,096 A/C/G/T motifs. Compare with [reference files](examples/expected_step1/). |
| `matrices/` | Seven feature matrices and `samples.tsv` for each of `bam`, `train`, `validation` and `blind`. |
| `model/` | 360 model files in `weights/`, 126,198 records in `markers_used.tsv`, a threshold, fold assignments and `sessionInfo.txt`. |
| `predictions/` | Each subdirectory contains `predictions.tsv` with one row for the BAM, 40 for validation or 40 for blind testing. Tissue probabilities are missing for detection-negative samples by design. |
| `reports/validation/` and `reports/blind/` | Detection metrics, sensitivity by subgroup, ROC coordinates and `performance.pdf`. Runs with true positives also produce `origin_top_k.tsv` and `origin_confusion.tsv`. |

Row counts exclude headers. The demo tests the software on simulated data. Reproducing the manuscript's clinical results would also require the original participant data and study settings.

The individual commands below show how to run each step separately. They write to paths outside `work/demo/`.

## Step 1: BAM to mHap, methylation features, EM and BPM

```bash
python3 scripts/step1_bam_to_features.py \
  --bam examples/bam/synthetic.bam \
  --cpg examples/bam/hg19_demo_CpG.gz \
  --bed config/hg19_cpgIsland.bed \
  --out work/step1
```

The output directory contains `sample.mhap.gz` and its index, `cgi.tsv`, raw counts in `motifs.tsv`, and separate `EM.tsv` and `BPM.tsv` files. The model uses autosomal CGI features and canonical six-base motifs.

For other BAMs, supply the full indexed hg19 CpG reference. The small reference shipped with the example covers only the simulated reads. Use the supplied full CGI BED to retain every marker region.

## Step 2: Build sample-by-feature matrices

Assemble the single BAM profile:

```bash
Rscript scripts/step2_build_matrices.R \
  --profiles examples/bam_sample.tsv --out work/matrices/bam
```

Prepare and import the synthetic cohorts:

```bash
Rscript examples/make_study_demo.R --out work/tables
for cohort in train validation blind; do
  Rscript scripts/step2_build_matrices.R \
    --tables work/tables/$cohort --out work/matrices/$cohort
done
```

Each output contains seven R matrices and `samples.tsv`. Training metadata include `group`; held-out diagnoses are kept in separate `truth.tsv` files.

## Step 3: Train the ensemble

```bash
Rscript scripts/step3_train_ensemble.R \
  --train work/matrices/train --out work/model --preset demo --threads 1
```

The default panel is `marker_file/markers.tsv`, with separate detection and tissue-of-origin lists for all seven channels. The script checks that every marker is present before fitting. The ordered features actually used are saved as `markers_used.tsv` in the model directory.

The first layer fits elastic-net logistic regression, GBM, linear SVM, XGBoost and CatBoost. A second-layer linear SVM combines their out-of-fold probabilities. Each task uses five folds at each layer. The `demo` preset reduces tuning and boosting iterations; `--preset study` uses the original script settings. See [training settings](docs/METHODS.md#ensemble-and-training-presets).

## Step 4: Predict validation and blind samples

```bash
for cohort in validation blind; do
  Rscript scripts/step4_predict.R \
    --data work/matrices/$cohort --model work/model \
    --cohort $cohort --out work/predictions/$cohort
done
```

Predictions include detection scores, calls at the training-derived threshold, and tissue probabilities for detection-positive samples. `--cohort blind` applies the original blind-cohort motif normalization. Inference does not read truth labels.

The single BAM can be scored with the same command using `--data work/matrices/bam --cohort validation --out work/predictions/bam`.

## Step 5: Evaluate fixed predictions

```bash
for cohort in validation blind; do
  Rscript scripts/step5_evaluate.R \
    --predictions work/predictions/$cohort/predictions.tsv \
    --truth work/tables/$cohort/truth.tsv --out work/reports/$cohort
done
```

Reports contain sensitivity, specificity, AUC, ROC coordinates, tissue top-k accuracy, confusion counts and a PDF. Synthetic example results are software checks, not clinical performance estimates.

## Run on your own data

For BAM inputs, copy the [cohort template](examples/cohorts_template.tsv), replace the example rows with one row per participant and provide the full indexed hg19 CpG reference. Keep participants in separate cohorts. Supply training diagnoses and keep validation and blind diagnoses in separate truth tables for Step 5.

```bash
python3 workflow/cohorts.py --manifest /path/to/bam_cohorts.tsv \
  --cpg /path/to/hg19_CpG.gz --out work/cohorts --jobs 1
```

Use the training command below and continue with Steps 4–5. Choose one input route for each output directory.

### Start from existing mHap and EM/BPM matrices

Fill [`examples/processed_cohorts_template.tsv`](examples/processed_cohorts_template.tsv) with one specimen per participant and the existing cohort assignments. Use one mHap file or CGI statistics file per row. EM/BPM matrices may be TSV, CSV, RDS or single-object RData files; see [formats and normalization](docs/INPUTS.md).

```bash
python3 workflow/processed_cohorts.py \
  --manifest /path/to/cohorts.tsv \
  --em /path/to/EM.tsv.gz --bpm /path/to/BPM.tsv.gz \
  --motif-format counts --cpg /path/to/hg19_CpG.gz \
  --out work/cohorts --jobs 2
```

### Train on the prepared cohorts

```bash
Rscript scripts/step3_train_ensemble.R \
  --train work/cohorts/matrices/train --out work/cohort_model \
  --preset study --threads 4
```

Continue with Steps 4–5 using `work/cohorts/matrices/validation` and `work/cohorts/matrices/blind`, the newly fitted `work/cohort_model`, and the corresponding truth tables. The batch driver checks sample and participant separation across cohorts.

Input checks and reference outputs are described in [verification](docs/VERIFICATION.md). Generated matrices, models and predictions belong under `work/`.
