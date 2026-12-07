# Isopair 0.99.6

## New features

* Mutually exclusive exons. An SE LOSS exon and an SE GAIN exon that do not
  overlap and have no exon of either isoform between them form a mutually
  exclusive exon (MXE) pair. `detectEvents()` always flags them in a new
  `mxe_id` column (NA for other events), and `buildProfiles()` counts them in a
  new `n_mxe` column. Event types and SE counts are unchanged by default.
* New argument `mxe_as_event` in `detectEvents()` and `buildProfiles()`
  (default FALSE). With TRUE, the two events of each pair are reported as
  event type `"MXE"`, keeping their LOSS/GAIN direction. Reconstruction, PTC
  attribution (`analyzeFrameWalk()`), `testCooccurrence()` and
  `comparePairSets()` handle the MXE type; `summarizeProfiles()` reports
  `n_mxe_pairs` and, when relabelled, an `MXE` event count.
* The vignette has a new section, "Skipped exons, cassette exons and mutually
  exclusive exons".

# Isopair 0.99.5

## New features

* `buildProfiles()` gains a `splice_site_threshold` argument, passed to
  `detectEvents()`. A shifted exon boundary is called A5SS/A3SS when the shift
  is below the threshold and Partial_IR_5/Partial_IR_3 at or above it (default
  100 bp, unchanged). `splice_site_threshold = Inf` reports every boundary
  shift as A5SS/A3SS, with no Partial_IR category. Previously the argument was
  available only in `detectEvents()`.
* `detectEvents()` and `buildProfiles()` now check that `splice_site_threshold`
  is a single positive number.
* Checkpoints written by `buildProfiles()` record the threshold; a checkpoint
  from a different threshold is not resumed.
* The vignette has a new section, "Boundary events: alternative splice site vs
  partial intron retention".

# Isopair 0.99.4

## New features

* New exported function `scoreKozakPWM()` computes continuous Kozak initiation
  strength scores using a log-odds position weight matrix (PWM) across 8
  positions (-6 to -1, +4, +5). Accepts custom weight matrices (e.g., Noderer
  et al. 2014 FACS-seq values). Vectorized for efficient scoring of many ATGs.
* `scan5UtrFeatures()` gains a `best_kozak_pwm_score` column — the highest
  PWM-based Kozak score among all uATGs (continuous, alongside the existing
  0-2 categorical `best_kozak_score`).
* `detectUorfs()` gains a `kozak_pwm_score` column per uORF (continuous,
  alongside the existing 0-2 categorical `kozak_score`).

# Isopair 0.99.3

## Bug fixes

* Fixed version bump for internal changes.

# Isopair 0.99.2

## Bug fixes

* `annotateRegionTypes()` now correctly assigns strand-aware region labels.
  Previously, 5'UTR/3'UTR and contains_orf_start/contains_orf_stop were
  based on genomic coordinate position without considering strand, causing
  all directional labels to be swapped for minus-strand genes (~50% of genes).
* `extractCdsAnnotations()` now returns a `strand` column ("+", "-", or NA
  for unknown isoforms). This column is required by `annotateRegionTypes()`.

# Isopair 0.99.1

* New `deduplicateStructures()` for merging and deduplicating isoform structures
  from multiple annotation sources (e.g., GENCODE + PacBio).
* New `bootstrapRegionalComparison()` for permutation-based testing of
  event-type x region-type proportion differences between two profile sets.
* `buildProfiles()` gains `checkpoint_dir` and `checkpoint_interval` parameters
  for intermediate saves and resumable processing of large pair sets.

# Isopair 0.99.0

* Initial Bioconductor submission.
* 12-type splicing event detection engine with reconstruction verification.
* Three pair generation methods: expression, differential expression, differential usage.
* Single-set characterization: co-occurrence, spatial, regional, PTC analysis.
* Cross-set comparison framework with self-documenting results.
* Random-effects meta-analysis via metafor.
