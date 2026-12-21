# Synthetic examples and checks

## Example inputs

`examples/bam/` contains 3,880 simulated read pairs across 97 hg19 CpG islands. The BAM is generated from the public reference using simulated fragment positions, methylation states and bisulfite-converted bases. Read names begin `SIMFRAG`. Regenerate it with:

```bash
Rscript examples/make_demo_bam.R work/new_simulated_bam
```

`examples/three_cancers/` contains fixed synthetic seed tables for Normal, Lung, Colorectum and Liver. Training has 160 samples, validation 40 and blind testing 40, with equal group sizes. Identifiers, sex and stage labels are simulated. Held-out diagnoses are stored in separate truth files.

`examples/make_study_demo.R` expands the five methylation tables to the complete study marker panel. It uses seeded mixtures of existing synthetic columns and added noise, bounded to [0,1]. The same column mixtures are used across cohorts; noise is generated separately. EM/BPM already contain all 4,096 canonical motifs. This generator reads only public example tables and marker identities.

The small seed panel in `examples/three_cancers/markers.tsv` is used to construct the initial example, including the 97-region BAM. Default model training uses `marker_file/markers.tsv`.

## Reference outputs

`examples/expected_step1/` contains the simulated BAM outputs with the full `config/hg19_cpgIsland.bed`. Most regions have no coverage in this small BAM. Compare uncompressed mHap records and numerical contents rather than gzip headers.

## Full demo benchmark

The [tested revision](https://github.com/Genomiclab/PRIMER_seq/commit/1e9caaea11cfb2691b1abcbee8749d8e5261834a) completed Steps 1–5 using the [one-command demo](../README.md#run-the-example), the default marker panel and `--threads 1`. The timer started immediately before launching the Python driver and stopped when it exited successfully. The time excludes queueing, downloads, installation and independent output checks.

| Stage | Elapsed time |
| --- | ---: |
| Environment check and startup | 0 min 20 s |
| BAM feature extraction | 3 min 50 s |
| Synthetic data preparation and matrix assembly | 10 min 52 s |
| Training both ensembles | 1 h 5 min 7 s |
| Prediction, evaluation and report generation | 4 min 12 s |
| **Total** | **1 h 24 min 22 s** |

Stage times are rounded independently. See [system requirements](../README.md#system-requirements-and-installation) for the Linux configuration and installation time.

The 4,280 decompressed mHap records matched the reference. The CGI and three motif tables matched their reference values. The model used all 126,198 marker entries in the expected order within each of the 14 lists. Each task produced 175 first-layer and five second-layer models. The detection folds covered 160 training samples and the tissue-of-origin folds covered 120 cancer samples.

The output checks matched sample identifiers for the single BAM and the two 40-sample cohorts, checked score ranges and tissue probabilities, and recomputed detection counts and AUC from the withheld labels. Both report directories contained the five TSV files and a PDF. The synthetic validation and blind cohorts yielded 12 and 18 positive calls, respectively. Numerical results can vary across package versions.

## Input checks

```bash
Rscript tests/motif_denominators.R
Rscript tests/participant_separation.R
Rscript tests/processed_inputs.R
Rscript tests/svm_input.R
```

These checks cover canonical/all-count denominators, missing motifs and zero coverage, text sample keys, sex handling, participant overlap, matrix orientation, raw/frequency imports and equivalence with the BAM-profile input route.

The mHap batch route was also checked with synthetic inputs, including an unindexed source mHap file, existing CGI statistics, reordered motif matrices and separate cohort manifests. The source file was preserved, and held-out diagnoses were omitted from the resulting prediction metadata.

To check the merged study panel against the source CSVs:

```bash
python3 scripts/build_markers.py --out work/marker_check
diff marker_file/markers.tsv work/marker_check/markers.tsv
diff marker_file/counts.tsv work/marker_check/counts.tsv
```

Training checks the full selected panel before fitting. A missing marker column stops the run without writing a model directory. Step 3 records the ordered `markers_used.tsv`, fold assignments and R session information on completion.
