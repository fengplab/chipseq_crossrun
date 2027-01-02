# chipseq_crossrun

Cross-run summaries of motif, repeat, region and metadata results from many runs of the
[fengplab/chipseq](https://github.com/fengplab/chipseq) pipeline (`--run_xstreme`, optionally `--annotate_features`).
It runs outside the pipeline: point it at the pipeline output directories through a manifest, and it
writes tables (TSV) and figures (PDF + PNG). Heavy lifting uses MEME Suite and bedtools; all tables
and figures are built in R.

## Install

```bash
conda env create -f environment.yml
conda activate chipseq_crossrun
```

If you also use R outside conda, packages in your personal library (`~/R/<platform>-library/<version>`) can shadow the env's copies and crash conda's R. `run_all.sh` hides that library whenever `Rscript` comes from the active conda env, and checks that every R package loads before any step runs. Set `CROSSRUN_ALLOW_USER_RLIB=1` to turn the isolation off.

## Cluster settings (check before running elsewhere)

The Slurm scripts (`models/level1.sbatch`, `tune/run_tuning.sbatch`, `tune/tune_families.sbatch`, `extra/*.sbatch`, `extra/oligo_activation/oligo_motif_activation.sh`, `tests/bench_level1.sbatch`)
were written for one Slurm cluster. Before using them on yours, check that their settings suit it:

- **Wall time:** the scripts set no time limit. If your cluster requires one, or its default is short, add
  `#SBATCH --time=...` sized for your data.
- **Partition:** they use `--partition=defq` (`bigmem` for the Level 1, bin-size tuning and benchmark jobs); change
  these to partitions that exist on your cluster.
- **CPUs and memory:** `--cpus-per-task` and `--mem` were sized for the original data; adjust them to your data
  and node sizes (and `binding_models.level1_threads` to match the Level 1 CPUs).
- **Mail:** the scripts set no `--mail-user`; add your own `--mail-user` / `--mail-type` lines if you want job emails.

## Inputs

**`manifest.tsv`** (see `manifest_template.tsv`): one row per IP sample.

- **Required columns:**
  - `sample_id`: the pipeline's `meta.id`, i.e. the samplesheet `sample` plus `_REP<replicate>` (e.g. `HSV_THP1_WT_24h_REP1`). If you leave off `_REP<n>`, setup accepts the ID when exactly one replicate matches, and warns.
  - `run_id`.
  - `results_dir`: that run's `--outdir`. Relative paths are resolved from the manifest's folder.
- **Metadata columns:** any names you like. List them in `config.yaml` under `categorical_covariates`, `numeric_covariates`, `series_var` (time-course ID, blank for stand-alone samples) and `time_var`.
- Spreadsheet placeholders (`N/A`, `NA`, `#N/A`, `null`, `-`) in any cell are treated as blank. `none` is kept as a real value, e.g. `virus = none` for mock samples.
- **Optional columns:**
  - `control_id`: used for read-level control comparisons and input-peak artifact flags.
  - `aligner`, `peak_type`: per-row overrides; leave blank (or `N/A`/`NA`) to auto-detect. By default (`auto`) both are detected per run from the `<aligner>/merged_library/macs3/<narrow_peak|broad_peak>` directories that exist. The pipeline's own defaults are `bwa` and `broad_peak`.
  - `peaks_file`, `xstreme_dir`, `bam_file`, `homer_file`: explicit paths, if the standard layout doesn't apply.
  - `with_allo`, `genome_build`: bookkeeping.

**`config.yaml`** sets the genome, annotations, motif databases and parameters. Every setting is commented. The main things to set:

- **Genome:** `genome_fasta` (indexed) and `chrom_sizes` (`<outdir>/genome/*.sizes` from any run).
- **Annotations:** `repeatmasker` and `censat`. Use the pipeline's `genome/annotation/*.bb`, or any BED, UCSC `rmsk.txt`, or RepeatMasker `.out`. For CenSat, the feature names have to carry the usual `class_n_n(description)` form, because both the primary and the secondary classes are parsed from them (see "CenSat secondary classes"); `censat_class_map` and `censat_secondary_rules` point at the rule files, by default the copies in `assets/`.
- **Null-model regions:** `include_bed` and/or `exclude_bed`. The pipeline's `*.include_regions.bed` is ideal, because it encodes the blacklist you actually filtered on.
- **`known_motif_dbs`:** for example, JASPAR 2024 CORE vertebrates plus HOCOMOCO v12, both in MEME format. The same files are applied to every sample. This deliberately replaces the per-run `SIM_MOTIF` columns, which are empty wherever `--xstreme_motif_db` was not set.

**Chromosome names.** All tables and figures use UCSC-style names (`chr1`…`chr22`, `chrX`, `chrY`, `chrM`), whatever convention the inputs use. Peaks, BigBeds, BEDs, the chrom-sizes file and the include/exclude BEDs are renamed on the way in. Where a tool must read the original FASTA or BAMs, the canonical names are translated back to that file's own naming. The map is built automatically:

1. alias files you list under `chrom_alias` (an NCBI `*_assembly_report.txt`, a UCSC `chromAlias.txt`, or any TSV with a `chr`-style column);
2. FASTA header descriptions such as `>NC_060925.1 ... chromosome 1`;
3. a built-in T2T-CHM13v2.0 table covering RefSeq `NC_0609xx.1` and GenBank `CP0682xx.2` accessions;
4. simple rules (`1` → `chr1`, `MT` → `chrM`).

Check `work/annot/chrom_naming_report.tsv`, `rename_log.tsv` (records renamed or unrecognised per input) and `chrom_overlap.tsv` (chromosomes shared between peaks and each annotation). Step 01 stops if an annotation shares no chromosomes with the peaks.

All samples in one analysis must share a genome build; setup stops if they don't. Keep Allo and non-Allo runs, or runs with different blacklists, in separate analyses if satellites are the focus. The filtering changes what is callable in centromeric DNA.

## Run

```bash
./run_all.sh config.yaml            # everything
./run_all.sh config.yaml 9 14       # only re-draw the R tables/figures (DNA physics, step 12, recomputes when enabled)
./run_all.sh config.yaml 17 23      # bin table, binding models (steps 17-21), extra figures and the report
./run_all.sh config.yaml 23 23      # only rebuild the report
```

Steps are resumable. Finished per-sample outputs are reused; delete them from `<outdir>/work` to force a rerun.

| Step | Script | What it does |
|---|---|---|
| 0 | `bin/00_setup.py` | Validate config/manifest, locate every pipeline file, write `work/samples.tsv`, `work/layouts.tsv` (layouts found and used) and `work/missing_files.tsv` (what was looked for, and what exists nearby) |
| 1 | `steps/01_prepare_inputs.sh` | Chromosome alias table and canonical genome sizes; label BEDs for RepeatMasker (`class/family`) and CenSat (class); normalized peak BEDs; naming consistency checks |
| 2 | `steps/02_motif_discovery.sh` | Motif discovery: rerun XSTREME per sample with control sequences from its control alignment (default), or reuse the pipeline's XSTREME; then parse `xstreme.tsv`, `sea_out/sea.tsv`, `combined.meme` and pool all de novo motifs |
| 3 | `steps/03_sequences.sh` | Peak sequences (whole peak or summit ± flank), plus one genomic-background relocation per sample |
| 4 | `steps/04_motif_families.sh` | Tomtom all-vs-all, then clustering into cross-run motif families with one representative PWM each |
| 5 | `steps/05_motif_scan.sh` | FIMO scan of every sample (and its background) with every family; SEA of known motifs per sample; Tomtom vs known; genome-wide FIMO of every family and sites by CenSat class and chromosome (`motifs.genome_sites`) |
| 6 | `steps/06_repeat_enrichment.sh` | Observed vs shuffled peak counts per repeat/CenSat label |
| 7 | `steps/07_reads_in_repeats.sh` | Optional: IP vs control read fractions per label (featureCounts) |
| 8 | `steps/08_regions.sh` | Merged cross-sample regions, labels, nearest gene, input overlap, pairwise Jaccard, genome bins, summit-anchored consensus peaks |
| 9 | `steps/09_peak_info.sh`, `R/05_peaks.R`, `R/06_contigs.R`, `R/10_motifs.R` | Sample overview (report section 1) and motif content, Q1 (section 2) |
| 10 | `R/20_repeats.R` | Repeats, centromeres and satellites, Q2 (section 3) |
| 11 | `R/30_known_motifs.R`, `R/31_known_tf_terms.R` | Known motifs and TF terms, Q3 (section 4) |
| 12 | `steps/12_dna_physics.sh` | DNA physical properties of the motif sites (section 5; `dna_physics.enabled`, off by default) |
| 13 | `R/40_regions.R` | Recurrent regions and overlap, Q4 (section 6) |
| 14 | `R/50_metadata.R` | Sample features and clusters, Q5 (section 7) |
| 15 | `steps/15_qc.sh` | QC: single-copy k-mer mappability (GenMap, k = insert size) turned into per-base mappability and summarised per CenSat class and per peak; insert-size distributions per CenSat class for every IP and control library |
| 16 | `R/60_qc.R` | QC tables and figures (section 8) |
| 17 | `steps/17_bin_table.sh` | Bin table for the binding models at the tuned bin size: per-bin repeat class, satellite array and edge distance, repeat fraction, mappability, GC and N fraction; genome-wide FIMO sites per motif family; per-library fragment coverage (all reads, MAPQ ≥ `bins.unique_mapq`, two read-name halves, fragment length); drift check against the tuning record |
| 18 | `R/65_design.R` | Binding models, Stage 0: sample-level design, estimable and aliased covariate levels, covariate associations |
| 19 | `steps/19_level1.sh` | Binding models, Level 1: one fit per sample and read version (inline, or a Slurm array job) |
| 20 | `R/72_levels23.R` | Binding models, Levels 2–3: meta-regression and shrinkage (section 9) |
| 21 | `R/74_similarity.R` | Binding models: similarity between samples (section 9) |
| 22 | `steps/22_extra_plots.sh` | Extra figures, not in the report: coverage along every contig, pie charts, insert sizes (`<outdir>/extra/`) |
| 23 | `bin/build_report.py` | One self-contained HTML report: every figure with its meaning, axes and abbreviations, plus a data dictionary for every table column (no tables). Always the last step |

**Numbering.** Tables and figures are numbered by report section: `figNN<letter>_*` is Figure N<letter> (for example `fig03d_*` is Figure 3d, the fourth figure of section 3), and `tableNN<letter>_*` belongs to section NN (the known-motif tables keep their names `table04_*` … `table04f_*`). Sections: 1 sample overview, 2 motif content, 3 repeats, 4 known motifs, 5 DNA physical properties, 6 recurrent regions, 7 metadata, 8 quality control, 9 binding models. A figure id that covers several files shows them as Figure 3a.1, 3a.2, ... The renumbering of December 2026 is listed in `report/renamed_outputs.tsv` (old → new); step 0 deletes old-named tables and figures from earlier runs. Old → new step numbers: 0–11 unchanged, 12 → 13, 13 → 14, 14 → 15, 15 → 16, 16 → 17, 17 → 18, 18 → 19, 19 → 20, 20 → 21, 23 (DNA physics) → 12, 22 (extra figures) unchanged, 21 (report) → 23.

### Profiling resource use

`CROSSRUN_PROFILE=1 ./run_all.sh config.yaml` samples every step's whole process tree every 5 s (`CROSSRUN_PROFILE_INTERVAL` to change) with `bin/profile_run.py` (Linux `/proc`, no extra packages): memory (PSS, so forked R workers are not double-counted), cores in use, and disk I/O. Per-step traces go to `<outdir>/logs/profile/stepNN.tsv`. At the end, `bin/profile_summary.py <outdir>` prints and writes `summary.tsv` with wall time, peak memory, peak and mean cores, CPU hours and efficiency (mean cores / `threads`) per step, and a suggested `--mem`, `--cpus-per-task` and `--time`. Profile a subset of steps the same way, for example `CROSSRUN_PROFILE=1 ./run_all.sh config.yaml 17 18`.

**Run record.** Every `run_all.sh` call appends one row to `<outdir>/logs/run_info.tsv`: start time, git commit and branch of the bundle, the number of modified tracked files not yet committed, the steps asked for, the config, host and Slurm job id. Each step log (`logs/stepNN.log`) starts with the same line, and the report header names the commit of its run and any other commits earlier runs into the same output folder used (their cached results may still be in use). With uncommitted changes, the commit alone does not describe the code that ran.

**Preflight.** Before any slow step, `run_all.sh` loads every R package and draws a small heatmap with a colour-bar legend, so a broken R setup stops the run at once. ggplot2 4.0.5 with S7 0.2.2 loads fine but fails on every colour-bar legend; `environment.yml` requires `r-s7>=1.0.1`.

Parallelism: steps 2, 3, 5, 6, 9 (BAM counts), 15 and 22 run one sample per thread (`xargs -P threads`), so threads beyond the number of samples (or libraries, for 9 and 15) do not help. Step 7 passes `threads` to featureCounts; step 12 runs one motif family per thread; step 17 runs FIMO (one family per thread) and the per-library signal (one BAM per thread); step 19 uses `binding_models.level1_threads`. Steps 1, 4, 8, 10, 11, 13, 14, 16, 18, 20 and 21 are single-threaded.

`steps/optional_call_input_peaks.sh` calls MACS3 peaks on control BAMs. Point `regions.input_peaks_dir` at its output, and recurrent regions that are also "peaks" in inputs are flagged as likely artifacts.

## Outputs

**`<outdir>/report/crossrun_report.html`** is a single document containing every figure. Before each figure it explains what the figure means, what every axis, colour and symbol encodes, and the abbreviations used. It ends with a data dictionary covering every column of every table. Figure numbers match the figure file names. Open it in a browser; print to PDF for a paginated copy (each figure starts on a new page). Figure descriptions live in `report/figures.yaml` and column descriptions in `report/data_dictionary.tsv`. The build warns if a table column has no dictionary entry.

Run IDs (`batch_var`) are never a heatmap key, a model term, part of the confounding analysis or a PCA colour. When `batch_var` is set, the binding models' Stage 0 reports its association with each covariate (`table09c_design_associations`); it is never a model term.

All outputs go to `<outdir>/tables` and `<outdir>/figures`.

**Viral genomes and chrM.** Reads aligned to the viral genomes in `contigs.viral` (display name: accession in the BAMs; lengths from `contigs.viral_fasta` or the BAM headers) and to host contigs in `contigs.host_exclude` (default chrM) are counted per library but never enter the peak-based analyses. `work/annot/genome.sizes` holds only the host nuclear chromosomes; `genome_all.sizes` and `contigs.tsv` list every contig with its group. Library sizes for IP/control ratios (steps 7, 17 and `plot_chrom_coverage.R`) are reads on the host nuclear chromosomes, so viral load does not shift them. Viral reads are counted at MAPQ ≥ `contigs.viral_mapq` (default 10); host contigs are not MAPQ-filtered. `tables/table01d_viral_mapq_summary` shows the MAPQ distribution before that filter, so you can choose the cutoff. Each BAM is read once (one streaming pass, cached in `work/contigs/`; any cutoff is applied later from the cached MAPQ table).

**Pipeline contig tables.** Pipeline versions that remove chrM and viral reads before writing the filtered BAMs report them in `<merged_library>/contig_reads/<id>.contig_reads.tsv` (counted before host filtering, duplicates removed), with the duplicate-marked viral alignments in `contig_reads/viral_bam/<id>*.bam`. Step 0 finds both for every IP and control (columns `contig_table`, `viral_bam`, `control_contig_table`, `control_viral_bam` in `work/samples.tsv`; override per sample in the manifest). When a library has the table, its chrM and viral reads are the table's `reads_dedup`, and the library splits into parts that add up to `total_reads_dedup`: host nuclear (`mapped_reads − duplicates −` the listed contigs, split over the chromosomes in proportion to the filtered BAM), chrM, each viral genome, and unaligned (`total_reads − mapped_reads`). Shares in table01c, Figure 1e and the pies are then of all reads, as in the pipeline's report. With `contigs.viral_mapq` > 0 the viral reads are recounted from the viral BAM at that cutoff, and table01d comes from the viral BAM; set it to 0 to use the pipeline's counts unchanged (they are not MAPQ-filtered, and reads placed by Allo keep low MAPQ). Libraries without a table fall back to the filtered BAM, with a warning.

**Sample overview** (first section of the report; made at the start of step 9)

- `table01a_peak_summary`: one row per sample with its metadata, number of peaks, base pairs and % of the genome covered, peak width (min, quartiles, median, mean, max), fold enrichment (same statistics), peaks with fold enrichment ≥ 2 and with q < 0.05 / 0.01, and the chromosome with the most peaks.
- `table01b_peaks_by_chromosome`: sample × chromosome, for every chromosome of the genome: peak count, % of the sample's peaks, peaks per Mb, and log2(share of peaks / share of genome).
- Figures: `fig01a` peaks per sample (count and Mb covered), `fig01b` peaks per chromosome (count, coloured by density relative to chromosome length), `fig01c` peak width and `fig01d` fold enrichment distributions per sample. They are numbered P1–P4 in the report.
- `table01c_contig_reads`: reads per sample, library and contig (host chromosomes, chrM, viral genomes), share of reads, relative coverage and log2 IP/control; `table01d_viral_mapq_summary`: viral-read MAPQ distribution before filtering. Figure 1e (`fig01e`): share of reads, relative coverage and IP enrichment for chrM and each viral genome, per sample and pooled.
- Fold enrichment, -log10 p and -log10 q are columns 7–9 of the narrowPeak/broadPeak files (for MACS, fold enrichment at the summit for narrow peaks, over the region for broad peaks). They are kept per peak in `work/peaks/<sample>.info.tsv`.

**Q1. Motif occurrence and repeat-likeness**

- `table02a_master_motifs`: every de novo motif that entered a family, with its family, best known match, and sample metadata.
- `table02b_dropped_motifs`: de novo motifs dropped before clustering by `motifs.family_min_informative_cols` (written only when any were dropped).
- `table02k_inverted_repeats`, `table02l_inverted_repeats_by_censat`: inverted repeats (possible hairpins) in the peak windows vs their dinucleotide shuffles and the genomic background, per sample and per CenSat class (Figure 2e; see "Palindromes and inverted repeats" below).
- `table02h_family_modules`: the evidence between every pair of families that builds the modules (`module_id`, `secondary_modules` and `module_stability` in `table02e_repeat_likeness`, Figure 2d; `family_cooccupancy_mode: modules`); `table02i_module_overlap` (module x module similarity and shared families) and `table02j_module_resolution_sweep` (the Leiden resolutions tried and their stability).
- `table02c_motif_prevalence`: family × sample. Contains % of peaks with ≥ 1 site, genomic-background %, fold enrichment, Fisher q, `detected`, sites per occupied peak, and whether XSTREME found it de novo in that sample. The `_matrix` version is wide.
- `table02e_repeat_likeness`: one row per family. Contains:
  - mean and max sites per occupied peak
  - spacing mode and periodic fraction, with the fraction expected by chance (`periodic_chance`, about
    3 / spacing mode) and the excess over it (`periodic_excess`). Tandem evidence from periodicity uses the
    excess (`motifs.repeat_min_periodic_excess`, default 0.3), so a common 10 bp spacing no longer counts as a
    repeat period by itself. `motifs.repeat_min_periodic_frac` is no longer read; setup warns if it is set.
  - with `motifs.spacing_flank` set, the same spacing statistics from the wider spacing windows (`*_wide`
    columns; see "Site spacing in wider windows" below)
  - PWM self-periodicity and trimer diversity
  - % of sites in RepeatMasker and CenSat labels, and the top label
  - optional best hit among repeat consensus sequences (`repeat_consensus_hit`, `repeat_consensus_p`), the best
    hit to a different repeat (`repeat_consensus_runner_up`, `_p`), the gap between them in orders of magnitude
    (`repeat_consensus_gap_log10`) and the resulting `repeat_consensus_identity`: the repeat is named only when
    it beats every other repeat by at least `motifs.repeat_consensus_min_gap` (default 2, i.e. 100-fold);
    otherwise `ambiguous`. Variants that differ by one trailing lowercase letter (ALR/ALRa/ALRb) count as one
    repeat. This replaces `repeat_consensus_q`: the BH values in `table02m_dfam_matches` pass almost every
    reported match and do not separate a family's real source from chance matches to long consensus sequences.
  - a flag: `repeat (tandem)`, `repeat-embedded`, `low-complexity / periodic`, or `TF-like`
- `table02n_dfam_module_terms`, `table02o_dfam_universal` and Figure 2f (`motifs.dfam_terms`, needs
  `repeat_consensus_fasta`): which Dfam repeat groups each co-occupancy module's motifs match more than other
  families' motifs do (families without a module are tested alone).
  - Terms: level `class_family` (Dfam class/family, the part after `#` in a Dfam name, e.g. `LINE/L1`) and level
    `class` (before the `/`, e.g. `LINE`).
  - Score per family and consensus: −log10 of the FIMO best p corrected for the consensus length,
    1 − (1 − p)^(2(L − w + 1)); 0 without a match.
  - Statistic: the module's mean score on the term minus on all other sequences, averaged over its families.
  - elim: class/families are tested first; a module's significant class/families are removed before it is tested
    on their class, so a class is reported only when other members carry it (else `implied by`).
  - BH within each level; one-sided permutation p. `null_model`:
    - `families` (default): families permuted between modules. Each consensus keeps its tendency to be matched by
      every motif, but p cannot go below 1 / (number of family sets of the module's size): with 24 families a
      2-family module cannot get below 1/276 and a 1-family module below 1/24, so after BH small modules may never
      reach q < `fdr`. Every set is evaluated (exact p) when there are at most `exact_max`; `min_possible_p` is
      reported and the log warns when no test can pass.
    - `sequences`: scores centred per consensus on their median over families (a sequence most motifs match adds
      about 0), then random sets of as many sequences. p goes down to 1/(`permutations` + 1), but subfamilies of one
      term resemble each other, so p is optimistic: use it to rank, and confirm with `families` where modules are
      large enough.
  - Universal consensus sequences (matched by ≥ `universal_frac` of the families at length-corrected p ≤
    `universal_p`) are listed in `table02o`; each term reports its share of them (`pct_universal`).
- `table02f_genome_sites_by_censat` and `table02g_genome_sites_by_chromosome` (`motifs.genome_sites`, default on):
  every family representative scanned over the whole genome (FIMO at `motifs.fimo_thresh`), by the CenSat class of
  the site midpoint (`outside_censat` for the rest) and by chromosome.
  - Each row: sites, sites in peaks (midpoint in a peak of any sample) and outside peaks, percentage of the
    family's sites, sites per Mb, and log2 density ratio (share of the family's sites / share of the genome).
  - The scans run in step 05 through `bin/genome_fimo.sh`, cached per motif, genome and threshold in
    `work/bins/fimo/` and shared with step 17, so the genome is scanned once per family. Each scan's time is in
    `work/bins/fimo/timings.tsv`.
  - Time: about 10-15 min per family per CPU on a ~3.1 Gb genome, `threads` scans at a time; counting afterwards
    takes a few minutes. A changed motif, genome or `fimo_thresh` is rescanned; unchanged families are reused.
  - `Rscript extra/plot_censat_heatmap.R tables/table02f_genome_sites_by_censat.tsv out.png` draws the class
    breakdown as a heatmap (families by number).
- `table02m_dfam_matches`: one row per family x repeat-consensus sequence, written only when
  `repeat_consensus_fasta` is set. The best match for each pair, with `best_p` and two
  Benjamini-Hochberg corrections: `q_bh_pair` (over the family x sequence pairs; this is what
  `table02e_repeat_likeness` and Supplemental 2h report) and `q_bh_match` (over every reported
  positional match). `fimo_q` carries FIMO's own q-value, which is empty for the default run.
  **The correction is applied after the fact, to the matches FIMO reported.** Step 05 runs
  `fimo --text`, which the MEME documentation says disables q-value calculation, and FIMO only
  reports matches passing `motifs.fimo_thresh`. Correcting over survivors of that threshold rather
  than over every position tested is anti-conservative, so use these to rank the reported hits, not
  as a calibrated FDR. For a true q-value, drop `--text` from the repeat-consensus scan in step 05,
  write to `--oc`, and read `fimo.tsv`. `n_pairs_corrected`, `n_matches_corrected`, `fimo_thresh`
  and `correction` record the scope on every row.
- Figures: `fig02a` prevalence heatmap, `fig02b` repeat-likeness scatter, `fig02c` site-spacing histograms.
  To plot the spacing histogram of any family (not just the 20 in `fig02c`): `Rscript R/plot_spacing.R <outdir> F001 [--period] [--max-bp 60] [--by-sample] [--samples a,b] [--set wide|standard]`; `--help` lists all options.

*Site spacing in wider windows (`motifs.spacing_flank`).* Spacing is measured between adjacent same-strand
sites inside one scanned window, so it can never be longer than the window: with `seq_mode: summit` and
`summit_flank: 100`, nothing above about 200 bp can appear, whatever `spacing_max` says. Widening the motif-scan
windows would also widen motif discovery and prevalence, adding sequence the peaks do not support. Instead, with
`spacing_flank` set (default 350), step 05 runs a separate FIMO scan used only for spacing:

- each peak is extended to at least summit ± `spacing_flank` (the peak itself is always included; peaks
  without a summit use their midpoint), clipped to contig ends;
- overlapping or touching windows of one sample are merged (`bedtools merge`), so a site pair is never counted
  twice; the step-05 log reports peaks and merged windows per sample;
- the result is `work/scan/<sample>.wide.spacing.tsv` (windows in `<sample>.wide.bed`). Figure 2c, the `*_wide`
  columns of `table02e_repeat_likeness` and `R/plot_spacing.R` (by default) use it.

Motif discovery, prevalence, sites, SEA, the repeat-likeness classification and the binding models keep the
standard windows. Sites far from the summit can lie in unbound flanking DNA, so the wide spacing describes the
sequence around peaks (for example a repeat's period and its multiples: 171, 342, 513 bp for alpha satellite),
not bound sites. Use `spacing_flank` of at least `spacing_max` / 2 plus the longest motif width; setup and step 05
warn otherwise. Changing `spacing_flank` or `spacing_max` reruns only this scan. Set `spacing_flank: null` to turn
it off (step 05 then deletes earlier wide-window results).

**Extra figures** (step 22, written to `<outdir>/extra/`, not in the report; settings under `extra_plots`)

- `extra/coverage/<sample>/<contig>_<norm>.png`: coverage along every host chromosome, chrM and viral genome for each normalisation in `extra_plots.coverage_norms` (raw, cpm, genome, input). Viral genomes use the viral MAPQ cutoff and are drawn from the pipeline's viral BAM when there is one (library sizes still from the filtered BAM). Contigs other than the host nuclear chromosomes are skipped when the BAM used has no reads on them (e.g. chrM removed by the pipeline); the log lists them. Binned counts are cached in `work/coverage/`, and plots newer than their BAM are skipped on reruns.
- `extra/pies/`: per sample, reads per contig (IP and control side by side) with and without the viral genomes, each with and without an inner ring showing contig-length shares, plus peaks per chromosome with and without the ring; pooled over all samples, coverage as RPKM shares (no ring, with and without viruses) and peaks (with and without the ring). Every pie has a TSV of its numbers.
- `extra/insert_sizes/<sample>.png`: insert-size distributions by CenSat class (formerly Figure QC3; made in step 16).

**Coverage along a chromosome** (standalone; does not need a finished run)

`extra/make_supp_flag_endogenous.R --crossrun <outdir> --flag <id> --endo <id> --labels-file <tsv> [--motif-labels-file <tsv>]` makes the FLAG-cGAS versus endogenous supplementary figure: A pies of peaks per chromosome for the matched pair (table01b, via `extra/redraw_pies.R`), B pairwise Jaccard similarity of peak sets (table06c) with the pair outlined, C motif family prevalence for chosen samples (via `extra/plot_motif_prevalence.R`), each as .png/.pdf/.tsv at its printed size, and `supp_figure.png/.pdf` with the panels placed 1:1. `extra/compile_qc_table.py --crossrun <outdir> --labels-file <tsv>` writes a supplementary QC table (TSV and Excel with a data dictionary): one row per chosen IP sample and per input it uses, with sequencing (FastQC, Trim Galore), alignment (Bowtie2, samtools flagstat, Picard, deepTools fingerprint), composition (chrM, viral, unaligned) and peak columns, no thresholds or flags; `_sources.tsv` names the file behind every value and `_missing.tsv` what was not found. `extra/hotspot_coverage_table.py --crossrun <outdir>` (Slurm: `sbatch extra/hotspot_coverage_table.sbatch --crossrun <outdir>`, from the bundle directory with the crossrun environment active) writes a supplementary version of `table06d_hotspot_bins` after the whole run, to `tables/supplemental_hotspot_bins.tsv`: the same rows (or `--bins all --min-samples N`) plus `mean_cov_ip` (mean over IP libraries of mean per-base read depth per million counted reads; `--norm raw` for raw depth), `mean_cov_input` (each IP's matched input), `log2_ip_over_input` (pseudocount `--pseudocount`, 0.01) and `max_depth` (largest raw per-base depth in any IP library, `--max-from all` to include inputs) with `max_depth_library`. Depth is `samtools depth -a -b <bins> -Q <--min-mapq>` (samtools' default filter: no unmapped, secondary, QC-fail or duplicate records); the per-million denominator is `samtools view -c -F 0xF04 -q <--min-mapq>`. `--min-mapq 0` (default) uses the BAMs as MACS did; 255 keeps uniquely placed reads only. It also writes `.per_library.tsv` (every bin x library), `.columns.tsv` (data dictionary) and `.run_info.tsv` (settings, samtools version, read counts). `extra/plot_motif_prevalence.R` draws motif family prevalence (`tables/table02c_motif_prevalence.tsv`) for chosen samples only, as dots (size = % of peaks with a site, filled = detected) or a heatmap, at a fixed point size: `--labels-file` (the same sample_id/label file as the chromosome heatmap) picks the samples and their order, families are the report's top-5-per-sample rule applied to those samples (`--top`, `--max-families`) or `--families F001,F007`, and `--highlight` shades chosen columns. `bin/plot_family_logos.py --samples a,b` likewise ranks the logo families on chosen samples only. `extra/plot_chrom_heatmap.R` redraws the report's peaks-per-chromosome heatmap (`tables/table01b_peaks_by_chromosome.tsv`) for a figure panel, at the size it will be printed so its text comes out at a fixed point size (`--width 5.75 --font 9`, Arial by default via `--family`). It measures the laid-out tiles with the real font: `--count-font auto` (default) picks the largest count size up to `--count-max` (6 pt) that fits a tile, `--x-angle auto` turns the chromosome names 90 degrees when they don't fit upright, and fixed sizes that don't fit are reported; `--labels-file` (columns sample_id, label) sets the row names and also which samples are drawn and their order, top to bottom as in the file (`--samples` overrides the selection), row names can also be given with `--labels a=Label,...`; chromosomes in genome order (1–22, X, Y). By default a bold Total column (each sample's peaks), Total row (each chromosome's peaks over the samples drawn) and grand total are added on grey tiles outside the colour scale (`--no-totals` to leave them out; `--total-font`); chromosome totals too wide for their tile are turned 90 degrees in a taller Total row. Chromosomes in table01b and in the report heatmap are now also in genome order.

`R/plot_chrom_coverage.R` plots binned read coverage over a whole chromosome, a viral genome or a region, for one or more libraries, with optional annotation tracks: an ideogram from a cytoband file and CenSat arrays. Coverage comes from BAM files (via `samtools bedcov`), bigWig or bedGraph. BAM tracks can be shown as mean depth, per million reads, fold over the genome-wide mean, or log2 IP/control. `--crossrun <outdir> --samples a,b` takes the BAMs, controls, peaks, annotations and chromosome aliases from a run; add `--viral-bam` to plot a viral genome from the pipeline's viral BAMs. With many bins (a whole chromosome), bins narrower than a pixel are drawn faint; `--px-per-bin 2` widens the figure so each bin gets at least 2 pixels (PNG up to 32,767 pixels wide; `--dpi` sets the resolution); without `--bin` it picks the smallest bin (at least 10 bp) that fits and draws the figure at the full 32,767 pixels. The x-axis always labels both ends of the plotted region (to 0.01 of the unit, e.g. 248.39 Mb), with round-number ticks in between. `--label-pos left|center|right` moves each track's sample label along the top of its panel. `--label-top 10` numbers the 10 highest-scoring peaks in the plotted region in a band under each track's peak ticks (never on the coverage) (`--top-by score|signal|p|q`) and writes them to `<out>_top_peaks.tsv`. To show peaks ranked elsewhere instead (e.g. the genome-wide top peaks from `R/extract_top_peak_sequences.R`), `--mark-peaks <that TSV>` draws the listed peaks that fall in the plotted region with their own ranks, under the track named in the TSV, and `--peak-labels "1=text,3=text"` replaces the numbers with your text and draws only those ranks. `Rscript R/plot_peak_sequences.R --top-peaks <that TSV> --crossrun <outdir>` then draws the genome sequence in a 120 bp window around each summit as a coloured grid (A yellow, C green, G blue, T pink-red; 3560 px wide by default) and writes the sequences to a TSV. To bring out repeats: `--repeat-units` boxes every copy of each row's tandem repeat unit and names it; `--highlight TTCGNNNNANNCGGG` outlines motif matches on either strand; `--shared-kmer 8` fades everything except k-mers shared by at least half the rows; `--align` aligns the rows with MAFFT (reverse-complemented rows marked *) and fades bases that differ from their column's consensus. With `--align`, motif matches and repeat copies whose bases are split by alignment gaps are not boxed (logged; TSV columns `highlight_gapped`, `repeat_copies_drawn`). They can be combined. `Rscript R/plot_chrom_coverage.R --help` lists every option, for example:

```bash
Rscript R/plot_chrom_coverage.R --chrom chr9 --crossrun crossrun_out_human_broad \
    --samples THP1_HSV1_8h_IP-cGAS,THP1_IAV_6h_IP-cGAS --norm genome --bands chm13v2.0_cytobands_allchrs.bed --cap 0.999
```

**Q2. Peaks over repeats, centromeres and satellites**

- `table03a_repeat_enrichment`: observed, expected (mean of shuffles), SD, log2 O/E, z-score, empirical enrichment/depletion p and BH q, with the null settings recorded in each row.
- `table03b_log2oe_censat`, `table03c_log2oe_repeatmasker`: wide matrices.
- `table03d_censat_by_chromosome`: peaks per CenSat class per chromosome, summed over all samples.
- `table03e_repeat_enrichment_vs_universe`: this sample vs all merged regions across samples (a LOLA-style stricter null).
- `table03f_reads_in_repeats`: optional.
- Figures: `fig03a` O/E heatmaps, `fig03b` CenSat composition, `fig03c` CenSat by chromosome, `fig03d` read-level heatmaps.

**CenSat secondary classes** (`repeats.secondary_classes`, default on). The CenSat feature name carries a primary
class and, in its parentheses, one or more secondary classes: `hsat2_1_1(A1,B)` is primary `hsat2` with secondary
`HSat2A1` and `HSat2B`, `hor_1_1(S1C1H1L)` is primary `hor` with the active HOR array `S1C1H1L`. Step 01 parses both
with `bin/censat_classes.py` and the rule files in `assets/`, which are copies of `fengplab/chipseq` (commit
`aab7787`), so the two pipelines classify the same annotation identically: the primary class is the name without its
parenthetical and trailing `_<number>` parts, mapped through `censat_class_map.tsv` (the CenSat v2.1 X/Y arrays
`hsat1B_Y`, `hsat3_Y`, `hor_X`, `hor_Y`, `bsat_Y`, `censat_Y` and `ct_Y` stay separate, the other X/Y twins merge
into their main class), and the secondary classes come from the parenthetical after `censat_secondary_rules.tsv`
(splitting on `,` and `;`, joining HOR suffix fragments, merging case and order duplicates, prefixing short labels
with their primary class, and dropping `Unknown`). A CenSat annotation whose names carry no parenthetical stops the
step; set `repeats.secondary_classes: false` to use primary classes only. The classification summary and its long
table are written to `work/annot/censat_classification/` and published as `table03g_censat_secondary_classification`;
read the "possible parsing artifacts" section of the summary after changing the annotation.

**Active vs inactive HOR.** CenSat v2.0 had a primary class `active_hor`; **v2.1 dropped it** and marks the live
(active) array with a trailing `L` on the array name inside the parentheses (`hor_1_1(S1C1H1L)`), which is a
secondary class here. So under v2.1 every alpha-satellite HOR array has primary class `hor`, `hor_X` or `hor_Y`
whether or not it is active, and the primary-class labels say only "Alpha-satellite HOR" — they must not call any
of them inactive. The activity split is reported through two aggregate labels that step 01 adds to the
`censat_secondary` feature set beside the individual arrays: `hor_active` (a secondary class of that record ends in
`L`) and `hor_not_active` (the array is named and does not). A HOR record with **no** secondary class gets neither
label, because an unnamed array cannot be called not-active; `work/annot/censat_classification/censat.hor_activity.tsv`
records every HOR record with `active`, `not_active` or `unknown`, and flags any record carrying both an `L` and a
non-`L` array (counted as active, since a live array is present in it). `dhor` and every other class are left
alone even if a label of theirs ends in `L`.

The aggregates are in the `censat_secondary` class BED but deliberately **not** in `censat.secondary_sets.tsv`:
they are a grouping over peaks and motif sites, not a per-bin stratum. Putting them in the sets file would make
every HOR bin multi-label and so drop it from the binding models' secondary strata under the default
`multilabel: hold_out`. The binding models are therefore unaffected by them.

Being labels of that feature set, they go through the same shuffled null as every other label, which is why they
are emitted at step 01 rather than summed afterwards: a peak spanning two live arrays would be counted twice by a
sum over array labels, while `count_labels` keys on peak x label and counts it once. A HOR peak is counted under
both its array and its activity, so these labels overlap the array labels in the same feature set -- one more
reason its counts do not sum to the peak total.

The secondary classes are then a third feature set, `censat_secondary`, running through the same enrichment as the
primary classes (`table03h_log2oe_censat_secondary`, `fig03a_log2oe_censat_secondary_heatmap`,
`table03i_censat_secondary_by_primary`, `table03j_censat_secondary_by_chromosome`), and through the motif site
labels and `genome_sites.by_censat_secondary.tsv` of step 05. **Their labels are not mutually exclusive:** a record
can carry several, so a peak or motif site is counted under each of them, counts do not sum to the peak total, and
there is no composition figure for them — a stacked composition of overlapping labels would read as shares of a
whole. The feature set has no `ANY` row either; `ANY` of the `censat` feature set, over the identical intervals, is
the one to read. Peaks in a record with no secondary class are simply absent from this feature set.

**Q3. Similarity to known DNA-binding-protein motifs**

- `table04_known_motif_ranking`: per known motif, the number of samples where SEA finds it enriched (with median enrichment ratio), the number of samples with a Tomtom-matching de novo motif, the best E-value, and the matched families.
- `table04b_known_by_tf_class`: collapses redundant motifs by TF class. Supply `tf_class_table`, which `bin/fetch_jaspar_classes.py` can build for JASPAR IDs; otherwise motifs are grouped by TF name.
- `table04c_family_known_matches`: top 5 known matches per family.
- `table04d_sea_known_long`.
- `table04e_module_tf_terms` / `table04f_module_tf_genes` and `fig04c` (`R/31_known_tf_terms.R`): for each
  co-occupancy module (primary members; a family without a module on its own), the TF genes of the known motifs its
  family representatives match (Tomtom E ≤ `known_evalue`; JASPAR dimers `A::B` give both genes, each gene counts
  once) are tested for TF class and family (`tf_class_table`), GO biological process and Reactome terms
  (`tf_gene_sets`). Universe: all TF genes of `known_motif_dbs` that the source annotates, not the genome. One-sided
  Fisher test, terms of `min_set_size`..`max_set_size` (10..500) universe TFs, BH within each source
  (`motifs.tf_terms`). Paralogous TFs share motifs, so a term made of one paralogous group restates motif similarity:
  read the genes column.
  Build `tf_gene_sets` once (cluster, login node, from the project directory; about 30–60 MB downloaded):
  `python3 bin/fetch_tf_gene_sets.py --out resources/tf_gene_sets.tsv --keep-downloads resources/tf_gene_sets_src --log-dir logs`.
  GO comes from a dated release (`--go-release`, default 2026-08-05); Reactome only publishes its current release,
  so the file's MD5 and date are written into the table header and the downloads are kept for rebuilding.
- Figures: `fig04a` dot plot (a black ring marks samples where a de novo motif also matched), `fig04b` class bar chart,
  `fig04c` module TF terms.

**Q4. Recurrent regions and overlap**

- `table06b_recurrent_regions` (top N) and `table06a_all_regions`. Per region: number of samples, distinct conditions, batches and levels of each condition variable, repeat/CenSat labels, nearest gene, input-peak overlap, and a `likely_artifact` flag.
- `table06c_jaccard_matrix`, `table06d_hotspot_bins`.
- Figures: `fig06a` recurrence histogram, `fig06b` Jaccard heatmap, `fig06c` UpSet by `upset_group_var`, `fig06d` genome-wide hotspot bins.

*Consensus peaks: support for one peak, not for a range.* A merged region says that a range holds peaks from N
samples, which over a wide satellite region can be N different peaks in N different places. The consensus peaks
answer the locus-specific question instead: a peak is **supported** by another sample when that sample has a peak
**summit** within `regions.consensus_radius` bp of this peak's summit (150 by default, about half a fragment, which
is the precision a summit has). `n_support_covering` reports the looser question, whether the summit merely falls
inside another sample's peak. Summits are clustered with the anchor rule of `bin/bin_table.py` (`distinct_clusters`):
a summit joins the open cluster only when it is within the radius of the cluster's *first* summit and its sample is
not in the cluster yet, never by chaining, so peaks tiling a satellite array cannot merge into one consensus peak --
the same failure as the merged regions, one level down. Only samples the `regions` key of `qc_exclude` keeps are
counted, and a sample with no peak file still counts in the denominator of `support_fraction`.

- `table06e_consensus_peaks`: one row per consensus peak, with its representative summit (the strongest member's),
  the member samples, the spread of their summits, the signal summary, the CenSat/RepeatMasker labels, the nearest
  gene and the `likely_artifact` flag.
- `table06f_peak_support`: one row per peak of every eligible sample, with its consensus peak, `n_support`, the
  supporting samples, the distance to the closest supporting summit and that annotation. This is the table to query
  when choosing a sequence to test; sequences themselves come from `chrom` and `rep_summit` in `table06e`.
- `table06g_support_by_sample` (replicates kept separate: reproducibility is a property of one library) and
  `table06h_support_sensitivity` (the same counts at other radii).
- Figures: `fig06e` support per sample, `fig06f` support against peak strength, `fig06g` the radius sensitivity,
  `fig06h` UpSet on consensus peaks by `upset_group_var`.

**Q5. Metadata effects**

- `table07a_sample_features`: one row per sample. Contains peak load, FRiP, HOMER composition, repeat/CenSat log2 O/E, motif family prevalence, and known-motif SEA enrichment.
- `table07b_sample_clusters`: cluster of each sample from Ward hierarchical clustering of the scaled sample features, with the number of clusters chosen by mean silhouette width (2–8).
- Figure: `fig07a` PCA with a sample-cluster panel followed by one panel per covariate.
- Covariate effects on binding are estimated by the binding models (steps 17–21, below). The earlier per-feature linear models, linear time trends, detection tests and PERMANOVA (`table06_metadata_effects`, `table06b`, `table06c`, `table06d`, `table07`, `table07b`, Figures 14–15) were removed; step 14 deletes their files from earlier runs.

## DNA physical properties (step 12)

Off by default (`dna_physics.enabled`). For every motif family and every co-occupancy module (primary members),
`steps/12_dna_physics.sh` asks whether the sites have unusual DNA physical properties:
- **(a) background** (`table05a_dna_physics_background`, Figure 5a): the family's genome-wide sites against random
  genome positions with the same GC distribution (GC of the 147-bp window, 2% bins);
- **(b) bound** (`table05b_dna_physics_bound`, Figure 5b): the family's in-peak sites (midpoint in a peak of any
  sample) against its out-of-peak sites matched on CenSat class and GC. The motif is the same on both sides, so a
  difference describes the context of the bound sites.

Features (`R/dna_physics_lib.R`): DNA shape from DNAshapeR (minor groove width, propeller twist, roll, helix twist,
electrostatic potential) averaged over the motif site (`core_*`, comparison (b) only) and the 147-bp window
(`window_*`); NuPoP nucleosome occupancy (human model) at the centre and over the central 147 bp of a 1,001-bp window,
on up to `nucleosome_max_sites` sites per set because NuPoP takes one sequence at a time; a 10-bp A/T periodicity
score (normalised periodogram of AA/TT/TA at 10.4 bp; written for this pipeline, not an established tool); CpG o/e.
GC is matched and not tested.

Statistics: difference of means. Sites in one array are not independent, so p comes from a bootstrap over 10-Mb
genome blocks (`resamples`, 999,999 by default): the smallest possible p is 1 / (resamples + 1) = 1e-6. The number
of sites (`max_sites`) sets power, not this floor. Effect sizes: standardised difference and Cliff's delta. BH within
each comparison, separately for families and modules. `table05c_dna_physics_sets` gives the set sizes and how many
sites could not be matched.

Time: the per-family sets and features run `threads` families at a time; the bootstrap takes about 20 s per family
or module and comparison at 999,999 resamples (about an hour for 70 families and 15 modules). NuPoP time is not yet
measured: try `nucleosome_max_sites` on a few families first. Alone: `./run_all.sh config.yaml 12 12`, then `./run_all.sh config.yaml 23 23` to rebuild the report.

## Binding models (steps 17–21) and bin-size tuning

Binding is the mean per-base fragment coverage of a fixed-size genomic bin, as log2 IP over input (both per million fragments, plus ε = the 1st percentile of non-zero input). Bins tile every host nuclear chromosome from position 0 (BED, 0-based half-open). The old peak-window regression models (tables 08–12, Figures 17–20, `models:` block) were removed; a config that still has a `models:` block gets a warning and the block is ignored.

**Bin-size tuning (run once).** `tune/run_tuning.sh config.yaml` (on the cluster: `sbatch tune/run_tuning.sbatch config.yaml`, bigmem) computes coverage at `tuning.base` (10 bp) on `tuning.chromosomes` for every IP and control library and sums it exactly to each size in `tuning.sizes`. For each size it measures, separately for CenSat bins and other bins:
- signal retained, R(w): the covariance of binding between the two halves of the reads (split by a hash of the read name; noise is independent between halves, so the covariance estimates real signal variance), relative to the smallest size;
- reproducibility: the split-half correlation;
- optionally, with `tuning.reference_motifs`, each reference motif's within-stratum effect on binding relative to the smallest size.

The chosen size is the largest one for which it and every smaller size keep the median ratio ≥ 1 − `tuning.tolerance` in both groups (and for the motif effects). The record `<tuning.outdir>/bin_size.tsv` is reused by every later run: set `bins.tuning_record` to it (or set `bins.size` directly) and rerun step 0. Outputs: `bin_size.tsv`, `tuning_curves.tsv`, `tuning_summary.tsv`, `tuning_motif_effects.tsv`, `tuning_curves.png`.

**Drift check.** With `bins.drift_check: true`, step 17 recomputes R(chosen)/R(floor) on `tuning.drift_chromosome` for the current samples and writes `work/bins/drift_check.tsv`; a median below 1 − tolerance prints a warning to retune.

**Bin table (step 17).** `work/bins/w<size>/`: `manifest.tsv`, `classes.tsv`, `arrays.tsv`, per chromosome raw little-endian columns (`class.int16`, `array_id.int32`, `edge_dist.int32`, `repeat_frac.float32`, `mappability.float32`, `gc.float32`, `n_frac.float32`), `sites.tsv.gz` (family, chrom, bin, number of FIMO sites whose midpoint is in the bin; FIMO 1-based closed → 0-based midpoint), and one directory per library with `all`, `uniq` (MAPQ ≥ `bins.unique_mapq`; 255 = placed uniquely by Bowtie2 in `-k` mode), `h1`, `h2` and `fl` columns plus `library.json`. Fragments: proper pairs counted once from read 1 (`-f 66 -F 3852`), length ≤ `bins.insert_max`; single-end reads as reads (`-F 3844`). Annotation, FIMO and signal are cached and recomputed only when their inputs change. Step 17 needs the per-base mappability track from step 15 (`qc.write_mappability_track: true`) or `bins.mappability_bedgraph`.

**Stage 0 (step 18).** `R/65_design.R` builds the sample-level design from `categorical_covariates` and `time_var` binned at `binding_models.time_bins`, for samples with both an IP and a control BAM: `tables/table09a_design_samples.tsv`, `table09b_design_estimability.tsv`, `table09c_design_associations.tsv`, `work/models/estimable_terms.tsv`, `work/models/design_matrix.tsv`. Step 18 then runs `R/66_term_coverage.R`: the site coverage of every model term in every class and the site gate (`table09p`, `table09q`; see "Tuning the site gate" below). It reads the bin table, so it needs about the memory of a Level 1 task.

Step numbers changed in December 2026 (see "Numbering" above): the report is always the last step (23).

**Settings.** Everything is under `binding_models` in `config.yaml`; the bin size comes from `bins.size` or `bins.tuning_record` (step 0 writes it to `work/config.env`), so the models always run on the bin table of that size.
- `terms`: `auto` (every level step 18 marks estimable) or a list of covariates, e.g. `[virus, cgas_construct]`, which uses their estimable levels. A covariate with no estimable level (aliased, or one level only) stops steps 20–21 with step 18's reason.
- `families`: `detected` (detected in at least one sample in table02c, at most `max_families`, ordered by samples detected then median % of peaks), `all`, or a list of family ids.
- `count_transform`: motif term per bin, `log2p1` = log2(1 + sites) (default), `raw`, `presence`.
- `model_classes`: the repeat classes of the per-class fits and of the class strata in `pooled_adjusted`, by bin midpoint. `censat` (default): each CenSat class, plus `outside_censat` for every other bin; RepeatMasker is not used. `censat_repeatmasker`: bins outside CenSat take their RepeatMasker class (e.g. LINE, SINE), and bins in neither are `none`.
- Bin filter: N fraction ≤ `max_n_frac`, finite GC and mappability, not in `work/annot/exclude.bed` (blacklist), inside `include.bed` if given (bin midpoint), and input per million fragments ≥ the `input_min_quantile` quantile of non-zero input. Counts at every filter are in `table09e_models_level1_info`.
- Strata: GC in `gc_bins` quantile bins × mappability cut at `mappability_breaks`. Clusters for standard errors: satellite arrays, and `nonarray_block` bp blocks elsewhere; a fit with fewer than `min_clusters` clusters gets heteroskedasticity-robust standard errors instead.
- `seed` (default 7) fixes the validation folds and the similarity subsample and permutations.
- `secondary`: the CenSat secondary classes in the models, as **two separate analyses** (column `stratum`).
  `covariate` (default true) adds one 0/1 covariate per secondary class to the per-class and pooled fits, so the
  motif terms are adjusted for the secondary composition of the bins and the secondary classes' own level shifts are
  reported (`table09s_models_secondary_class_covariates`, `term_set: secondary_class`, `kind: covariate`); no bin is
  duplicated, and `covariate_min_bins` (default 200) drops classes with too few bins. Inside one primary class whose
  bins are all covered by the same two secondary classes the two indicators are collinear, so one is dropped and the
  other is their contrast; the pooled fits are where to read their levels.
  `strata` (default true) adds `per_secondary_class` and `pooled_secondary_adjusted`: the same model stratified by
  secondary class instead of primary class, over the bins whose CenSat record carries one. Bins without a secondary
  class — and so the arrays made only of them — are held out, and bins carrying several follow `multilabel`:
  `hold_out` (default; they would otherwise enter several strata and make them non-independent), `duplicate` (each
  of its classes) or `composite` (the whole member list is one class). Because the secondary classes are fewer and
  more spatially segregated than the primary ones, they have their own, lower gates: `min_bins_per_class`
  (default 200, against 1000) and `site_gate.min_bins` / `min_clusters` (default 20 / 4, against 50 / 10). The two
  analyses are pooled, BH-adjusted and shrunk separately, so an effect in one is not directly comparable with the
  same motif's effect in the other, and the held-out-array validation covers the primary classes only.
  `exclude`: secondary classes left out, by exact name.
  To choose the gates before rerunning the models, `Rscript R/censat_gate_report.R <config>` writes
  `work/models/gate_report/secondary_class_coverage.tsv` (bins and arrays per secondary class) and `gate_grid.tsv`
  (for each candidate `min_bins` x `min_clusters`: the share of term x class comparisons gated out, how many classes
  keep a term at all, and the median terms per class). It fits nothing and writes nothing the pipeline reads.
- `exclude_censat_classes`: CenSat classes left out of every binding-model fit, by exact name as in the bin table (`hor`, `hsat3`, `ct`, …; `outside_censat` with `model_classes: censat`). An unknown name stops step 18 with the list of classes. The bins removed are counted in `table09e_models_level1_info.tsv`. Per-class fits of the other classes change only slightly (the GC strata are quantiles over all kept bins); pooled fits, Levels 2–3 and the similarity analysis no longer see these bins.
- `modules`: module terms (default on). Every Level 1 task also fits a second term set: one term per motif module (primary memberships from step 05, among the model families) plus each model family without a module. A module's term is the sum of its members' motif terms, so its effect is the average per-family effect of the module (the family model with one shared coefficient per module). Modules listed in `modules.distinct_sites` instead count distinct sites per bin: sites of different member families that overlap by at least `motifs.family_cooccupancy_overlap` of the shorter width count once (compared with the first site of each group, never chained, so overlapping sites tiling an array do not merge into one); step 17 builds these counts (`work/bins/w<size>/module_sites.tsv.gz`). Module ids come from step 05 and change when it re-clusters. Results: `term_set = modules` rows in the model tables, Figure 9h, and `table09r_models_family_vs_module_fit.tsv` (held-out error of the two models on the same folds).
- `site_gate` (`min_bins` 50, `min_clusters` 10): a term passes in a class when its sites fall in at least `min_bins` bins spread over at least `min_clusters` arrays / blocks (the standard-error clusters). A term with sites in a few bins or arrays gets a coefficient that just fits those bins, and its clustered standard error is unreliable. Coverage is counted once per run, before any sample's input filter, so the same terms pass in every sample. A failing term stays in the Level 1 fit (it keeps absorbing its own sites, so its signal is not pushed onto co-occurring families) but is marked `site_gate = fail` and left out of Levels 2–3.

**Tuning the site gate.** Step 18 writes the coverage of every term × class (`tables/table09p_models_term_coverage.tsv`) and `tables/table09q_models_site_gate_tuning.tsv`: per term set, for the per-class comparisons, the percentiles of `clusters_with_sites` and `bins_with_sites`, the threshold that gates out the comparisons at or below each percentile, and the share it gates out on its own. Its log also prints the thresholds for the sparsest 10% and 20% by clusters. To drop the sparsest 10–20%: run step 18 (`./run_all.sh config.yaml 18 18`; it needs the bin table of step 17), read the `threshold` at percentile 0.10–0.20 for `clusters_with_sites`, set `site_gate.min_clusters` to it (and `min_bins` to 0, or to its own percentile threshold), rerun step 18 and check the share of `site_gate == "fail"` in table09p; then run steps 19 onwards. Ties can make one threshold gate out more than its percentile.

**Level 1 (step 19).** For each modelled sample and read version (`arms`: `all`, `uniq`), `R/70_level1.R` regresses binding on every family's motif term within strata (fixest `feols`), and again on the module terms (`modules`):
- `per_class`: one fit per repeat class with at least `min_bins_per_class` bins;
- `pooled_adjusted`: all classes, strata = class × GC × mappability (bins compared within their class);
- `pooled_unadjusted`: all classes, strata = GC × mappability only. The difference to `pooled_adjusted` shows how much of a motif's apparent effect is its prevalence in highly bound repeats.
- Held-out arrays (`validation_arms`): in CenSat classes with at least `validation_folds` arrays, arrays are split into folds; `delta_mse` is the held-out error without the term minus with it. Both term sets use the same folds.

With `level1_mode: slurm` (default), step 19 writes `work/models/level1_tasks_todo.tsv`, prints `sbatch --array=1-N models/level1.sbatch config.yaml <todo>` and stops (exit 2). Submit that from the bundle directory, wait for the array to finish, then rerun `./run_all.sh config.yaml 19`: finished tasks are skipped and the run carries on. A task reruns when its output is older than the bin table, the design matrix or the config. Size `models/level1.sbatch` (`--cpus-per-task`, `--mem`) from the benchmark below and set `level1_threads` to the CPUs. `level1_mode: inline` runs the tasks inside step 19 (small data, tests).

**With `bins.size` set, the modelling runs through.** Setting `bins.size` in the config means the bin tuning is decided (a size taken only from `bins.tuning_record` does not count). Step 19 then submits the array job itself from the bundle directory with `sbatch --wait --job-name=level1_<outdir checksum> --array=1-N models/level1.sbatch …`, using that script's `#SBATCH` resources, and waits. When the job ends it checks that every submitted task's `info.tsv` says done or skipped; if the job's exit code is non-zero or any task is missing, step 19 lists them and fails, and `run_all.sh` stops there. Otherwise the run continues to steps 20–23. Step 19 refuses to submit while a job with the same name is queued or running, so a rerun after the head job was lost cannot start a second array writing the same files. The head job holds its own allocation while it waits, so size it for the inline steps, not for Level 1. Without a tuning record the step 17 drift check is skipped (it needs the record), as before.

**Levels 2–3 (step 20).** `R/72_levels23.R` combines each family's per-sample effects with a random-effects meta-analysis (metafor `rma`, REML; fixed effect when k < 3), and regresses them on the design terms (meta-regression). Effects are then shrunk with ashr (normal mixture) within read version × model (× term), giving `shrunk`, `lfsr` and a rank. Tables `table09f_models_motif_effects`, `table09g_models_condition_effects`, `table09h_models_before_after`, `table09k_models_read_version_agreement`, `table09i_models_validation(_by_sample)`; figures fig09a–fig09e.

**Similarity (step 21).** `R/74_similarity.R` correlates bin-level binding between every pair of samples (bins passing the filters in all samples, CenSat and other bins separately, at most `similarity_max_bins`), scales r by each sample's split-half ceiling (Spearman–Brown), and tests the design terms on 1 − scaled r with PERMANOVA (vegan `adonis2`, marginal, `permutations`) and a one-way ICC per covariate. Figures fig09f–fig09g.

**Not implemented.** The fragment-length (`fl`) sensitivity version is computed by step 17 but not modelled.

`tests/test_model_modules.sh` checks the CenSat exclusion, the module terms (summed and distinct sites) and the site gate on synthetic bins with planted effects.

**Tests.** `tests/run_model_test.sh` builds synthetic bins with planted effects (`tests/make_model_test_data.py`) and checks that the models recover them: a motif effect and its change with a condition, a motif acting only outside satellites, a null motif, and a motif that looks strong only because its sites sit in satellites (removed by `pooled_adjusted`). Effects are recovered at about 80% of the planted value because of ε in the binding definition (see above).

**Level-1 benchmark.** `sbatch tests/bench_level1.sbatch` times the within-stratum regression (fixest) at 50 families × 15 classes on synthetic bins and reports peak memory per bin.

## MEME Suite 5.5.4 and later

From version 5.5.4, FIMO (and SEA from 5.5.5) read FASTA headers of the form `name::chrom:start-end`, as written by `bedtools getfasta -name`, as genomic coordinates: they report the chromosome as the sequence name and genome positions as site positions. The bundle therefore writes headers that contain only the window name, passes `--no-pgc` to FIMO and SEA when the installed version supports it, and stops with an error if FIMO reports names that are not the scanned windows. Outputs of steps 03, 05 and 17 carry a format stamp, so a bundle update that changes sequence naming reruns them automatically. Results produced by earlier versions of the bundle with MEME 5.5.4+ (motif prevalence, spacing, sites in repeats, step 17–18 motif counts) should be regenerated from step 3.

## Motif discovery with control-library sequences

`motifs.min_width` (default 6) sets the shortest motif discovery may report (`--minw` for STREME, MEME and XSTREME). Motifs shorter than it from the pipeline's own XSTREME runs (`discovery: pipeline`) are dropped when the motifs are pooled. Changing it reruns discovery for every sample. Short motifs are worth excluding when they cannot reach `fimo_thresh`: a 6 bp motif's best possible FIMO p-value is usually above 1e-4, so it can never be scanned (`work/motifs/family_best_p.tsv` lists each family's best possible p-value).

The only bound is a floor of 3 bp, for that reason. There is **no upper limit**, but the two discovery tools differ above 30 bp and step 02 handles that for you:

| `min_width` / `xstreme_maxw` | what runs |
| - | - |
| both ≤ 30 | STREME and MEME, over the full range |
| range straddles 30 | STREME over `min_width`–30, MEME over the full range |
| `min_width` > 30 | **MEME alone**; STREME is skipped and the per-sample log says so |

`streme --help` (MEME Suite 5.5.9) states `--maxw` "must be <= 30"; MEME has no cap and recovers wide motifs fine. `motifs.discovery_engine: xstreme` runs STREME internally, so it cannot go above 30 at all — setup refuses that combination and points you at the `text` engine. Two things to know when MEME runs alone: `motifs.meme_nmotifs` then caps how many motifs each sample yields, where STREME usually returns more, and MEME is markedly slower at large widths.

`motifs.xstreme_maxw` is the maximum width, used exactly as given. Raise it whenever you raise `min_width` past it: if the two are equal, discovery searches a single width and **every motif found is exactly that long**. Setup warns when they are equal or inverted, and step 02 warns again per sample.

Before, step 02 read `pipeline_maxw.txt` from the sample's `xstreme_dir` and let it *replace* `motifs.xstreme_maxw`. That path only ever ran under `motifs.discovery: control_bam`, where crossrun runs its own STREME and MEME and has no reason to inherit the pipeline's width — and when the file said 20 with `min_width: 20`, the range collapsed silently. The inheritance is gone; `work/xstreme/<sample>_xstreme/pipeline_maxw.txt` is still written (it feeds `xstreme_run_info.maxw_used`) but is never read back as an input.

With `motifs.discovery: control_bam` (the default), step 02 reruns XSTREME for every sample with `--n` control sequences built from that sample's control (input/IgG) alignment, instead of shuffled peak sequences:
1. Control-library fragments are sampled from the control BAM: properly paired read-1 records for paired-end data, read alignments for single-end data.
2. A window is centred on each fragment midpoint. Window widths are drawn from the sample's own peak windows (whole peaks, or summit ± flank if `seq_mode: summit`), so primary and control sequences have the same length distribution. That matters because XSTREME's p-values assume it.
3. Windows overlapping the sample's peaks are discarded, and `control_ratio` sets how many control windows there are per peak window. The overlap test is applied to the full control window (any overlap of 1 bp or more), after it has been given its width; step 02 logs candidates, windows clear of the peaks, and windows kept for every sample.
4. **Significance gate.** `motifs.denovo_max_evalue` (default 0.05) is the one significance setting for de novo motifs from both STREME and MEME. A motif enters `work/motifs/all_discovered.meme`, and so the motif families, only when SEA's E-value for it against the sample's control sequences is at or below the setting; a motif with no SEA result counts as not significant, and `null` switches the gate off. Every reported motif stays in `tables/xstreme_motifs.tsv` with `sea_evalue` and `passes_denovo_evalue`; `tables/xstreme_run_info.tsv` has `n_denovo_reported` and `n_denovo_not_significant` per sample. SEA scores the same sequences discovery searched, so the gate removes weak motifs but is not a held-out test.
4. The sequences are taken from the genome FASTA at those positions.

This background carries the control library's own biases (mappability, copy number, fragmentation, open chromatin), so motifs must be enriched beyond them. Samples without a control BAM fall back to shuffled controls; `xstreme_run_info` records which was used. `--maxw` comes from `motifs.xstreme_maxw`.

**Discovery engine** (`motifs.discovery_engine`):
- **`text`** (default) runs the tools XSTREME wraps directly, each in its text-only mode, so no HTML report is ever written and a MEME install whose HTML templates are broken still works:
  1. `fasta-get-markov -m 2` builds an order-2 background model from the control sequences, as XSTREME does.
  2. `streme --text` discovers motifs against the controls.
  3. `meme -text` (ZOOPS model, differential-enrichment objective, `-neg` controls, `meme_nmotifs` motifs) discovers motifs against the same controls.
     `motifs.meme_searchsize` sets MEME's `-searchsize`: above that many letters of peak sequence MEME searches a **random sample** of it, so the motifs found depend on the sample drawn. It defaults to 100000, MEME's own default, which summit mode at `summit_flank: 100` passes above roughly 500 peaks; set `0` to search every sequence, at proportionally more run time. The differential-enrichment objective also holds out half the primary sequences, and holds out more when they exceed `searchsize`, so the searched portion is smaller than the number alone suggests.
  4. `sea --text` scores every discovered motif.

  The results are written in XSTREME's file layout, so all later steps are unchanged.
- **`xstreme`** runs XSTREME itself, which always writes an HTML report.

Step 02 first runs the chosen engine's tools on a tiny input and stops with a clear message if they fail. If MEME itself is broken, fix the install or set `meme_prefix` (e.g. `singularity exec /path/to/meme.sif`); the prefix is then used for every MEME tool, and paths must be visible inside the container. Changing discovery changes the motifs, and steps 04–05 detect that and recompute families and scans. Set `motifs.discovery: pipeline` to reuse the pipeline's results instead.

## Quality control

- **Mappability.** GenMap computes, for every 150-mer (`qc.mappability_k`), whether it occurs once in the genome (both strands, no mismatches). Each base's mappability is the fraction of the k-mers covering it that are single-copy. These per-base values are summarised over every base of each CenSat class (`table08e_censat_mappability_stats`) and over every peak. Peak mappability is related to peak score and CenSat class by linear models (`table08a_peak_mappability_models`). Per class, the relation between score and mappability is measured with Spearman's rho computed within each sample (`table08d_mappability_score_rho_by_sample`; classes need at least `qc.score_rho_min_peaks`, default 10, peaks in a sample). `table08c_mappability_score_by_censat` summarises those per-sample values per class (median, range, how many samples are positive or negative) and tests them against 0 with a two-sided Wilcoxon signed-rank test across samples, BH across classes. The samples are the replicates, not the peaks, and a class needs at least `qc.score_rho_min_samples` (default 5) samples to be tested. The smallest p the test can give is 2^(1 - n) for n samples (`min_possible_p`), so with few samples no class can reach a small q. Samples that share an input or a cell line are not fully independent, so treat q as a guide. Figure 8a puts each peak's score on a percentile scale within its own sample, so samples are comparable, and shows per class the density of peaks with the median and interquartile range of mappability per score decile, labelled with the per-sample rho summary. Figure 8b shows violins of peak mappability per class, against each class's genome-wide median. Indexing the genome is a one-off (about an hour for a human genome); keep the index via `qc.genmap_index`, or skip GenMap entirely by supplying a k-mer bedGraph in `qc.mappability_bedgraph`. Processing needs about 3 GB of RAM for the largest chromosome. The per-base track is written to `work/qc/mappability_k150.bedgraph.gz`.
- **Insert sizes.** For every IP and control library, fragments whose midpoint lies in each CenSat class are counted by length, plus a random sample of fragments outside CenSat (`qc.insert_genome_fraction`). The output is one figure per IP sample comparing it with its control (extra figures in `extra/insert_sizes/`), a summary of median shifts (Figure 8d), and `table08f_insert_size_stats`. Single-end libraries are reported and skipped.
- **Strand balance and read stacking** (Figure 8e, `table08g_peak_strand_stacking_by_censat`). For every peak, read 1 start positions give strand imbalance, start-site diversity relative to random placement, and the share of reads at the most-used start, compared between CenSat classes and peaks outside CenSat. Strand-biased, stacked peaks in repeats are likely alignment artifacts.
- **Position within arrays** (Figure 8f, `table08h_array_edge_distance_by_censat`). Distance from each summit to the nearest edge of its CenSat array, compared with random positions in the same arrays by Kolmogorov–Smirnov test. Pile-ups at array edges are a hallmark of mapping artifacts at unique/repeat boundaries.
- **Reuse.** All QC results reuse step 01's peaks and annotation and step 06's peak CenSat labels.

## Utilities

**Peak pies on their own.** `sbatch extra/peak_pies.sbatch config.yaml` (defq, 1 core, 4 GB) runs steps 0–1 and `Rscript R/plot_pies.R config.yaml --peaks-only`: pie charts of peaks per host chromosome for every sample and pooled, with and without the chromosome-length ring, plus `extra/pies/peaks_per_chromosome.tsv`. chrM and the viral genomes are not peak-calling contigs; step 1 leaves any peaks on them out and logs a warning. The same pies are drawn by step 22 in a full run.

**One-off pie comparisons.** `extra/compare_pies.R config.yaml comparisons.tsv` (or `sbatch extra/compare_pies.sbatch config.yaml comparisons.tsv`) draws pies side by side for hand-defined groups of samples, e.g. `extra/comparisons_cgas.tsv` (A549 vs THP1, THP1 Flag-cGAS vs endogenous, THP1 IAV vs HSV-1). Each row is `comparison`, `group`, `filter` (`column=value`, `;` = and, `|` = or). Output in `extra/pies/compare/`: peaks per host chromosome, IP coverage as RPKM shares (when step 9 has run) and a members table. Groups are pooled by summing; `--equal-weight` averages per-sample shares instead. Not part of `run_all.sh`.

**Motif family logos.** `python3 bin/plot_family_logos.py --crossrun <outdir> --top 5` draws the representative motif of the top families as sequence logos (bits, A green, C blue, G yellow, T red, numbered pink circles, as in the cGAS figure). Families are ranked from `table02c_motif_prevalence` by the number of samples in which they are detected (`--rank-by detected`, the default; or `prevalence`, `denovo`, `sea`), optionally on `--samples` only; `--families F001,F007` draws chosen families. A TSV next to the figure lists the families and their statistics. Needs matplotlib and logomaker.

**Pies for a figure panel.** `Rscript extra/redraw_pies.R <pie>.tsv --ncol 4 --width 8 --height 1.75 --font 4.5` redraws any pie TSV written by step 22 or `extra/compare_pies.R` without a legend: slices of at least `--inside-min` % (default 6) are labelled inside, smaller ones outside with the chromosome and percentage, stacked so they never overlap.

**Pies pooled by metadata.** `extra_plots.pie_group_by: [virus, cell_type]` in the config (step 22), or `--group-by virus,cell_type` on `R/plot_pies.R` (second argument of `extra/peak_pies.sbatch`), adds one figure per manifest column with one pie per level, labelled with the number of samples: `peaks_by_<column>_{ring,noring}.png` (peaks summed over the level's samples) and, outside `--peaks-only`, `coverage_rpkm_by_<column>_{host,with_viruses}.png` (IP reads pooled over the level's samples, as RPKM shares; controls are left out because one input serves several samples). Samples with no value are pooled as `NA` and listed in the log; an unknown column stops with the list of manifest columns.

**Human-only JASPAR motifs** (`bin/filter_jaspar_species.py`). JASPAR's MEME downloads carry no species; this queries the JASPAR REST API for the matrices annotated to a species and keeps only those. A motif is also kept if another version of the same profile is annotated to the species. Motif blocks are copied verbatim, and a `.species_filter.tsv` records what was kept or dropped and why.
```bash
python3 bin/filter_jaspar_species.py --meme JASPAR2024_CORE_vertebrates_non-redundant.meme --tax-id 9606 \
    --out JASPAR2024_CORE_vertebrates_human.meme --write-ids jaspar_human_ids.txt
# offline (e.g. a node without internet): reuse the ID list
python3 bin/filter_jaspar_species.py --meme JASPAR...meme --ids-file jaspar_human_ids.txt --out JASPAR..._human.meme
```
Point `known_motif_dbs` at the filtered file and rerun from step 5. Step 5 notices that the databases changed, by path or content, and recomputes the known-motif SEA and Tomtom results; everything else is reused.

**IGV session for one sample** (`bin/make_igv_session.py`, standalone: Python standard library only). It writes `session.xml` with the genome FASTA, its GTF annotation, the CenSat and RepeatMasker bigBeds, the sample's peaks, and its reads (IGV adds the coverage track). First it checks that every file uses the same chromosome notation as the genome, reading the names from the FASTA index, BAM header, bigBed chromosome index, and the GTF and peak files, and reports each file's notation and how many names match. If notations differ it stops (exit 2) unless told how to resolve it:
- `--resolve alias` writes an IGV genome definition (`genome.json`) with an alias file, so IGV maps all names onto the FASTA's names. No files are copied.
- `--resolve chr-fasta` also writes a header-renamed copy of the FASTA, so IGV displays `chr1`, `chr2`, ….
```bash
python3 bin/make_igv_session.py --out igv/HSV_24h --crossrun-config config_human.yaml \
    --sample THP1_HSV1_8h_IP-cGAS_REP1 --gtf annotation.gtf --resolve chr-fasta
```
With `--crossrun-config`, the FASTA, bigBeds, BAM, peaks and the bundle's alias table come from the run; explicit options override them. A GTF that is already bgzipped and indexed (`.tbi` or `.csi` beside it) is used as-is, and its chromosome names are read from the index; the script warns if the index is older than the GTF. Otherwise the script writes a sorted, bgzipped, tabix-indexed copy so IGV loads it quickly (`--no-index-gtf` uses the GTF as given). The two large derived files are written once, beside the originals, and reused by every later session, so all sessions reference one central copy: `chr_<fasta name>` plus `.fai` next to the FASTA (with `--resolve chr-fasta`), and `sorted_<gtf name>.gz` plus `.tbi` next to the GTF. Only the file-name prefix changes, because IGV chooses the format from the extension; a GTF must therefore end in `.gtf`, `.gff` or `.gff3` (optionally `.gz`), and the script warns otherwise. A derived file is rebuilt when its original is newer. `--shared-dir DIR` puts both in another folder; if the original's folder is not writable and no `--shared-dir` is given, the copy goes into the session folder with a warning. Copies that earlier versions wrote into a session folder (`genome.chr.fa`, `<name>.gtf.sorted.gz`, `<name>.sorted.gtf.gz`) are moved to the central location on the next run for that folder; sessions in other folders that pointed at them need regenerating. `--rewrite-prefix OLD=NEW` (repeatable) rewrites paths in the session for a computer that mounts the files elsewhere, e.g. `--rewrite-prefix /home/bradlem9/isilon=/Volumes/fengplab`. Files are still read through their local paths for the notation check. Matching is by whole folder name, and trailing slashes don't matter. Any session path that matches no prefix is listed as a warning, since IGV on the other computer won't find it. Put `--out` somewhere the other computer can see, because the session, `genome.json` and the alias file are written there; the FASTA and GTF folders must be visible there too. Open the result in IGV Desktop (2.11 or later) with File > Open Session.

## Sample QC (`qc_pass`)

An optional `qc_pass` column in the manifest marks each sample `pass` or `fail` (`y/n`, `true/false`, `1/0`,
`PASS/FAIL` are accepted and normalised; an absent column or an empty cell is a pass, so older manifests behave
exactly as before). The pipeline does not decide pass or fail: that judgement is made outside it and recorded in
the column. Write the gates used for the run into `qc_criteria` in the config, which the report reproduces in its
Sample QC section, and keep it in step with the column.

`qc_exclude` in the config lists the analyses that leave the failures out. Each defaults to true:

| Setting | Step | Why |
| - | - | - |
| `discovery` | 02 | a failed sample contributes no discovered motif. Step 04's Tomtom families are then clean without filtering, because none of their motifs exists |
| `family_cooccupancy` | 04 stage 2 | only runs with `motifs.family_cooccupancy_mode: merge` |
| `module_clustering` | 05 | the evidence that groups families into modules |
| `enrichment` | 06 | so also steps 10 and 14, which read its tables |
| `regions` | 08 | the consensus regions every other sample is then scored against (so also step 13) |
| `dna_physics` | 12 | the in-peak / out-of-peak split |
| `qc_metrics` | 15 | so also step 16; a control library reached only by a failed sample goes with it |
| `binding_models` | 18 | the design, so the Level 1-3 fits of steps 19 and 20 |
| `similarity_inference` | 21 | the PERMANOVA and ICC only |

Failures are **kept**, by design and not configurably, in: the motif scans and motif-site prevalence of step 05
(a failed sample still reports where motif sites are); the sample overview of section 1, where the failures are
meant to be visible; the known-motif enrichment of section 4; and the similarity heatmap, where an outlying sample
is informative. In the figures of sections 1 and 4 they are labelled `(QC fail)`, and `table01a_peak_summary`
carries the flag for every sample.

Every step that excludes them logs how many samples it used and which it left out, `table09a_design_samples`
records the reason per sample for the binding models, and the report's Sample QC section lists the failures, the
criteria and both exclusion lists. Nothing is dropped without a record of why.

## Clearing stale results (`bin/clean_outputs.py`)

A rerun reuses whatever is already in `work/`, and most steps decide that by looking for their output file, so
after a change of inputs or settings the safe move is to delete the outputs of every step the change affects.

```bash
python3 bin/clean_outputs.py config/<run>.yaml --steps 5-9,17-21        # dry run: what would go, with sizes
python3 bin/clean_outputs.py config/<run>.yaml --steps 6 --downstream   # step 6 and every step after it
python3 bin/clean_outputs.py config/<run>.yaml --steps 5-9 --yes        # delete
python3 bin/clean_outputs.py config/<run>.yaml --all --yes              # start the whole run again
python3 bin/clean_outputs.py --check                                    # the step map against the code
```

Nothing is deleted without `--yes`, and everything deleted has to lie inside the config's `outdir`: the raw data,
the config and the repository are never touched, and a path resolving outside `outdir` (through a symlink, say)
stops the run. Each deletion is logged to `<outdir>/logs/clean_outputs_<timestamp>.log`, one line per path.

Two caches are kept unless `--include-cache`, because they are keyed by content rather than by configuration and
both cost hours to rebuild: `work/bins/fimo/` (the genome-wide FIMO sites per family representative, shared by
steps 05 and 17) and `work/qc/mappability_k*.bedgraph*` (the GenMap track; the index itself usually lives outside
`outdir` and is never touched). They survive even when the step being cleaned deletes the directory around them.
Step logs under `<outdir>/logs/` are kept unless `--logs`.

Which tables and figures belong to a step is read out of that step's own source files rather than from a list in
the script, so it cannot drift as outputs are added or renamed; `--check` verifies that every table and figure the
code writes is claimed by exactly one step (`bin/check_names.py` checks the names themselves). Steps 2-4 are motif
discovery and the families: cleaning them means rediscovering motifs and renumbering families, so leave them alone
unless that is what you mean to do.

## Methods notes

**Motif families.** A family holds motifs that are the same motif up to a shift (frame) or reverse complement;
motifs that do not look alike are never merged. Step 04 (`R/04_cluster_families.R`, rules in
`R/family_clustering.R`):

1. **Information gate.** A motif with fewer than `family_min_informative_cols` (default 8) informative columns is
   dropped before clustering.
   - A column is informative when its most likely base has probability ≥ `family_informative_col_prob` (0.6).
   - Degenerate motifs (mostly N/S/W) resemble almost everything, so they would bridge unrelated motifs.
   - Mean information per column is deliberately not used: it would drop gapped motifs (CTCF with its upstream
     module) and GC-rich motifs whose informative columns are strong.
   - Dropped motifs are listed in `work/motifs/dropped_low_information.tsv` and `tables/table02b_dropped_motifs.tsv`,
     and stay in `xstreme_motifs.tsv`.
2. **Pair similarity.** Tomtom (`-dist family_tomtom_dist`, default pearson; min overlap 5) is run all-vs-all.
   - d = min(1, E / `family_evalue`), counted only when the alignment covers ≥ `family_min_overlap_frac` (0.5) of
     the shorter motif. A frame-shifted copy overlaps most of the other motif; a 5-bp corner does not.
   - All other pairs: d = 1.
3. **Clustering.** `family_linkage` (default complete), cut at `family_cut_height`.
   - With complete linkage *every* pair in a family has Tomtom E ≤ `family_cut_height` × `family_evalue` and
     enough overlap, so no motif joins only through a third one.
   - Average linkage (the earlier behaviour) is still available.
   - Pairs that count as similar are in `work/motifs/family_pairs.tsv`.

Each family's representative is the member with the best XSTREME SEA p-value. Every sample is rescanned with every
representative, so a family found de novo in only one run is still counted everywhere.

**Choosing the family settings (tuning, once per project).** The settings can be chosen on your own motifs before
the rest of the pipeline runs. After that, every run uses the config's values and runs straight through:

```bash
bash run_all.sh config.yaml 0 2                                  # setup, inputs and motif discovery
mkdir -p logs && sbatch tune/tune_families.sbatch config.yaml     # or: bash tune/tune_families.sh config.yaml
# read <outdir>/family_tuning/family_tuning.png and family_tuning_grid.tsv, then paste the values from
# <outdir>/family_tuning/recommended_config.yaml into the config's motifs: block
bash run_all.sh config.yaml 3                                    # the rest of the pipeline (steps 3-23)
```

`tune/tune_families.sh` changes nothing in the run. Its output goes to `<outdir>/family_tuning/` and its log to
`<outdir>/logs/tune_families_<time>.log`. It:
1. runs Tomtom once per distance in the grid;
2. runs FIMO of *every* discovered motif on every sample's peak windows (at `fimo_thresh`);
3. measures how much the sites of every two motifs coincide (`bin/cooccupancy.py motif-pairs`, the same
   similarity as the co-occupancy modules);
4. clusters the motifs with the pipeline's own code for every combination of `--dists` (pearson, ed, sandelin,
   kullback), `--evalues` (0.01–0.2), `--overlaps` (0.4–0.7) and `--min-cols` (0, 6, 8, 10).

Each setting is scored by where the motifs' sites fall. Frame-shifted copies of one motif hit the same positions,
while neighbouring pieces of a repeat hit adjacent ones:
- **within:** the lowest site co-occupancy between two members of a family (low = the family holds motifs that do
  not sit together);
- **split pairs:** pairs of families whose representatives' sites coincide ≥ `--split-max` (0.5), i.e. one motif
  split in two;
- **multi-sample:** the share of families rediscovered in ≥ 2 samples.

The recommended setting has no split pair and every family coherent (within ≥ `--within-min`, 0.5). Among those it
has the most families, counting only families with a motif that passes the config's own information gate:
otherwise keeping degenerate motifs, each as its own family, would always look best. Ties go to more multi-sample
families, then to the setting closest to the current config.

The information gate is therefore reported, not optimised. Keep your value unless the grid shows a reason to change
it. `family_cut_height`, `family_linkage` and `family_informative_col_prob` are taken from the config and held fixed.

Outputs:
- `family_tuning_grid.tsv`: every setting with its scores;
- `family_tuning_families.tsv`, `family_tuning_members.tsv`: every setting's families and their members;
- `family_tuning.png/.pdf`;
- `recommended_config.yaml`, `family_tuning_record.tsv`.

Motifs with fewer than `--min-sites` (20) sites are clustered but not scored. If no setting meets both criteria the
log says so and the least-bad one is recommended.

**Co-occupancy modules (default) or merging.**
- **Modules** (`family_cooccupancy_mode: modules`, default): step 05 groups the final families by where their sites
  fall, without merging anything:
  - `module_id`, `module_size` and `module_families` in `table02e_repeat_likeness`;
  - every pair in `table02h_family_modules`;
  - Figure 2d.

  A module records that families occur at the same places (for example neighbouring pieces of one satellite
  monomer); the families are still analysed separately.

  `motifs.family_modules.method: leiden` (default) builds the modules from combined evidence:
  - per pair (`bin/module_evidence.py`, `table02h`), each on [0, 1]:
    - `periodicity`: correlation of the two families' spacing histograms from the wide-window scan
      (`spacing_flank`): families from the same tandem repeat share its period;
    - `cooccupancy`: sharing `cooccupancy_bin` (1 kb) genome bins, a site counting in the bin of its midpoint.
      Per direction, (observed − expected) / (1 − expected), floored at 0, where expected is the other family's
      share of all bins (a family in a third of all bins shares a third of anyone's bins by chance); the two
      directions are combined by the containment / floor rule below. The earlier site-overlap measure and its
      in-peak value are reported only;
    - `censat`: the same corrected rule on individual CenSat records (each annotated array or region) instead of
      bins: two families in the same arrays. NA for a family in fewer than `min_censat_records` (3) records;
    - `offset`: one fixed distance between the families' nearest sites (within `offset_window`, 300 bp), above
      what the same sites moved at random give: the same repeat read in another frame;
    - `motif`: Tomtom similarity of the representatives, 1 − min(1, E / `family_evalue`);
  - `combined` = weighted mean of the kinds a pair has (`weights`; default periodicity 0.35, co-occupancy 0.2,
    CenSat 0.2, motif 0.15, offset 0.1);
  - Leiden communities (modularity) of the graph of pairs with `combined` ≥ `min_edge`, at the resolution in
    `resolutions` whose partition changes least (mean adjusted Rand index) when the genome is resampled in
    `resample_block` blocks (`resamples` times; co-occupancy, CenSat and offset recomputed). Partitions with one community or
    every family alone do not count. `resolution` fixes it instead;
  - a family is also a secondary member of another module when its mean similarity to that module is ≥
    `secondary_frac` (0.8) × its mean similarity to its own module; secondary memberships also enter the Dfam
    module test;
  - it needs the genome-wide FIMO scans (shared with the genome-site tables and step 17) and R igraph.
    Expect a few minutes for about 50 families once the scans exist.

  `method: linkage` keeps the earlier rule: peak-window co-occupancy, average linkage cut at
  `family_cooccupancy_min` (null = no modules).
- **Merge** (`family_cooccupancy_mode: merge`, the earlier behaviour): step 04 merges Tomtom families whose sites
  coincide. Setup warns that this joins motifs that do not look alike.

Similarity, for either mode:
- A site of A coincides with B when it overlaps a B site by at least `family_cooccupancy_overlap` (default 0.5) of
  the shorter motif, strand ignored.
- For each pair, `mutual` is the smaller and `containment` the larger of "share of A's sites on a B site" and "share
  of B's sites on an A site".
- The similarity is `containment` when `containment` ≥ `family_cooccupancy_containment` (0.85) and `mutual` ≥
  `family_cooccupancy_floor` (0.5); otherwise it is `mutual`.
- Groups are made by average linkage while the average similarity is at least `family_cooccupancy_min` (0.7;
  `null` turns modules or merging off).
- Families with fewer than 20 sites are not compared.

To see what a threshold does on a finished run (read only): `python3 bin/cooccupancy.py assess --crossrun <outdir> --show 0.7`.

**Palindromes and inverted repeats.** Two separate questions.

*Is a motif family palindromic?* Step 04 (`bin/memelib.py palindrome`) aligns each family representative with its
own reverse complement, at every offset covering ≥ 75% of the motif.
- **Score:** the mean correlation between aligned columns, weighted by the two columns' information content.
  - Uninformative spacer columns count little, so gapped palindromes (inverted half-sites with a spacer) score high.
  - An informative column facing an uninformative one counts against the score.
- **Reported:** `palindrome_score` (best correlation) and `palindrome_offset` (0 = centred; otherwise an off-centre
  palindromic core).
- **Significance:** `palindrome_p` compares the score with `motifs.palindrome_permutations` (1000) copies of the
  matrix with its column order shuffled (seed `motifs.palindrome_seed`, plus the family's number).
  - This keeps the composition, so (AT)n-like or GC-rich motifs, which also score high when shuffled, are not
    called palindromic.
  - On 200 random synthetic motifs the false-positive rate was 2.5% at p < 0.05.
- **Flag:** `palindrome_q` is BH over the families; `palindromic` = q < `motifs.palindrome_max_q` (0.05).
- All are columns of `table02e_repeat_likeness`.

*Do peaks hold DNA that can fold into a hairpin?* With `inverted_repeats.enabled`, step 05 runs EMBOSS `einverted`
(`emboss` in `environment.yml`) on every sample's peak windows and on two references:
- **dinucleotide shuffles:** a copy of each window shuffled with its dinucleotide composition kept
  (`fasta-shuffle-letters -kmer 2`), paired with its window;
- **genomic background:** the windows step 05 uses for motif prevalence.

How it works:
- **Settings:** `einverted` defaults (match 3, mismatch −4, gap 12, score ≥ 50), with the span limited to
  `inverted_repeats.max_span` (200 bp).
- **Low-complexity stems:** stems whose left arm has fewer than `min_trimer_types` (4) distinct trinucleotides,
  such as (AT)n or (CA)n, are self-complementary by composition and are counted separately.
- **Measures:** the share of windows with an inverted repeat, repeats per kb, and median arm and loop lengths.
- **Tests:**
  - peaks vs their shuffles: exact McNemar test on the paired windows;
  - peaks vs background: Fisher's exact test;
  - BH across samples.
- **Output:** per sample in `table02k`; per CenSat class (all samples pooled, class at the window midpoint) in
  `table02l`; Figure 2e.
- **Per repeat:** every inverted repeat with its genomic span (BED), arms, loop and score is in
  `work/scan/<sample>.ir_list.tsv.gz`.
- Changing an `inverted_repeats` setting reruns only this part of step 05.
- `inverted_repeats.enabled: false` turns it off and removes earlier results.

Satellite units can carry inverted repeats as part of their sequence, so read the per-class table before drawing
conclusions about the peaks as a whole.

Motif families enter the Q5 models if they are detected anywhere or found de novo in at least `q5_min_denovo_samples` samples, capped at the `q5_max_motif_features` most variable.

**Expected counts.** Each sample's peaks are shuffled `n_shuffles` times with `bedtools shuffle`, preserving widths. The shuffles use `include_bed`/`exclude_bed`, and `-chrom` if `same_chrom`. With `null_model: gc_matched`, each peak takes the closest-GC relocation out of `gc_candidates` tries. Observed and shuffled peaks use the same overlap rule. The default `midpoint` rule counts a peak when its midpoint lies inside a feature; `fraction` counts it when at least `overlap_fraction` of the peak lies inside. The pipeline's own `class_summary.tsv` (≥ 80% of the feature covered) is not used here, because a peak can never cover 80% of a multi-kb satellite array. The empirical p-value floor is 1/(n_shuffles + 1), so use ≥ 1000 shuffles for final q-values across many labels.

**Interpretation.** Motif similarity to a known factor is not protein homology. For a non-sequence-specific DNA binder, known-motif hits indicate whose binding sites or which repeat structures the peaks sit on.

## Oligo activation vs motifs (`extra/oligo_activation/`)

For transfection assays in which cells receive synthetic copies of peak sequences and cGAS activation is read out
by RT-qPCR. Two scripts, run after the crossrun has finished at least step 05 (they need its motif families).

**1. Tidy the qPCR exports** (cluster, login node, crossrun environment active; seconds):

```bash
python3 extra/oligo_activation/tidy_qpcr.py --plates plates.tsv --layout layout.tsv \
    --oligos oligos.fa --out <dir>/<name>        # [--reference ACTB] [--range-flag 0.5]
```

- Input: Bio-Rad CFX "Quantification Cq Results" exports (.xlsx or .csv), described by two small TSV files.
  - `plates.tsv` (`file`, `target`, `rows`): which plate rows hold which target, e.g. `ACTB A-F`, `IFNB1 G-L`.
  - `layout.tsv` (`block_well`, `sample`, `dose`, `condition`, `role`, `oligo_id`, `calibrator`): one row per well
    of the sample block, the same in every target block.
    - `role` is `oligo`, `negative_control` or `positive_control`.
    - `oligo_id` is the sequence's id in the oligo FASTA.
    - `calibrator` is the condition subtracted for ddCq (e.g. the dose-matched PEI-only wells).
- Each target well is paired with the reference-gene well at the same block position.
  - dCq per well; ddCq = mean dCq − calibrator mean dCq; log2 fold = −ddCq.
  - Undetermined wells are counted and left out of the means.
  - A condition with no fold (every well, or every calibrator well, undetermined) does not stop the run: it is
    written as NA with a loud `WARNING`, and step 2 skips that oligo. Undetermined can mean the transcript was
    below detection as well as a failed reaction, so check those wells before trusting the skip.
  - Triplicates whose Cq spans more than `--range-flag` are flagged, never removed.
- Writes `<name>.wells.tsv`, `<name>.summary.tsv`, `<name>.run_info.tsv` and `<name>.xlsx`. The workbook
  holds the same calculation as live formulas, plus the oligo sequences.

**2. Associate activation with motif content** (Slurm, from the bundle directory, `logs/` present; about a minute):

```bash
mkdir -p logs
sbatch extra/oligo_activation/oligo_motif_activation.sh --crossrun <outdir> \
    --qpcr <dir>/<name>.summary.tsv[,<dir>/<name2>.summary.tsv...] --oligos oligos.fa \
    # [--replicate-names rep1,rep2] [--out DIR] [--min-group 3] [--permutations 10000] [--seed 20261202] [--fdr 0.1] [--dup-jaccard 0.5]
    # [--min-carriers 2] [--exact-max 200000] [--pseudo 0.1]
```

- Biological replicates: run step 1 once per replicate (each calibrated against its own calibrator wells) and
  give the summaries to `--qpcr`, comma-separated.
  - Each oligo's value in a readout is the mean log2 fold over the replicates (the geometric mean of the folds);
    every test and rank uses it.
  - The spread (`log2_fold_sd`, `n_replicates`) is reported, not used as a weight.
  - Replicate agreement (Spearman and Pearson per readout) goes to `oligo_replicate_agreement.tsv` and the log.
- Missing data: an oligo without a fold in every readout of every replicate, or found in only one of the FASTA
  and the qPCR tables, is skipped from every readout, view, rank and figure.
  - A loud `WARNING` banner names each skipped oligo and why, at the start of the log and again at the end.
  - They are listed in `oligo_skipped.tsv` and `run_info.tsv`, and the figure subtitles say how many.
  - The run stops only if fewer than 3 oligos are left, or if a replicate has no oligo fold at all for a
    readout (a plate or calibrator problem).
- FIMO (the crossrun's MEME Suite) scans every family representative over every oligo on both strands.
- Each readout (target × dose, log2 fold over its calibrator) is analysed separately. Per family, two features
  are each tested by Spearman correlation with the log2 fold:
  - `site_count`: sites at the crossrun's `motifs.fimo_thresh`, tested only when at least `--min-group`
    oligos have a site and at least as many have none;
  - `best_score`: −log10 of the best FIMO p anywhere in the oligo.
- p-values come from the same seeded permutations of the oligos for every family; BH correction is per readout
  and feature.
- `best_score` below the site threshold mostly tracks base composition. An absent family can correlate with
  activation when a repeat that fills the oligos does, so read it together with `site_count`.
- **Presence patterns** (second view, for sparse sites).
  - Families whose carrier sets (oligos with ≥ 1 site) are identical are merged into one pattern, since no test
    can tell them apart.
  - Each pattern is compared between carriers and non-carriers, tested only with ≥ `--min-carriers` of each:
    - difference in median log2 fold;
    - Hodges–Lehmann shift with its confidence interval (the level actually achieved is reported);
    - two-sided permutation p, exact over all carrier assignments when there are at most `--exact-max` of them;
      BH per readout.
  - Empirical-Bayes shrinkage: each pattern's mean difference and pooled-variance standard error (df = n − 2)
    go to `ashr::ash`.
    - Patterns carried by few oligos are pulled toward zero.
    - Reported as posterior mean, posterior SD and local false sign rate.
    - Needs ≥ 3 tested patterns in the readout.
  - Patterns are tested one at a time, so a pattern that merely avoids the carriers of an active one shows an
    effect too. Compare carrier lists before reading two hits as two effects.
- **Affinity** (third view): log10 of the summed PWM likelihood ratio over every position on both strands.
  - `--pseudo` × background is added to each motif probability, then renormalised.
  - It is never zero, so it isn't sparse, but like `best_score` it largely tracks base composition.
  - It's tested like the Spearman features.
- Near-duplicate oligos (canonical 8-mer Jaccard ≥ `--dup-jaccard`) are reported, not merged.
- Positive controls that do not exceed every negative control of the same readout are reported in the log.
- No covariates (GC, peak signal, plate position) are adjusted for.
- The tests run over the oligos on the replicate means, so the results are a screen over the oligos, not
  replicated effects. Plate position is the same in every replicate.

Outputs go to `<outdir>/extra/oligo_activation/` (or `--out`):
- `oligo_activation.tsv`: one row per analysed oligo, sorted by `median_rank`, with its mean log2 fold, SD,
  number of replicates and rank (1 = strongest) for every readout, GC and near-duplicate group;
- `oligo_activation_replicates.tsv`: every replicate's log2 fold, skipped oligos included and marked;
- `oligo_replicate_agreement.tsv` (two or more replicates): replicate-vs-replicate correlation per readout;
- `oligo_skipped.tsv`: skipped oligos with the reason (header only when none);
- `oligo_motif_sites.tsv`: oligo × family site counts, best p and affinity;
- `oligo_motif_association.tsv`: rho, permutation p, q, groups, and why a test was skipped
  (features `site_count`, `best_score`, `affinity`);
- `oligo_motif_patterns.tsv`: one row per pattern and readout, with families, carriers, median difference,
  Hodges–Lehmann shift and CI, p, q, mean difference, SE and the ashr posterior;
- `oligo_controls.tsv`, `oligo_near_duplicates.tsv`;
- `oligo_motif_association.png/.pdf`: rho heatmap (site count, best score) with q < `--fdr` marked;
- `oligo_motif_patterns.png/.pdf`: patterns, with raw shift and CI and the shrunken difference;
- `oligo_motif_affinity.png/.pdf`: rho heatmap for affinity;
- `oligo_fimo_all.tsv`, `run_info.tsv`.

**DNA physical properties of the oligos** (`extra/oligo_activation/oligo_dna_physics.R`; cluster login node or
laptop, crossrun environment active; seconds to minutes). Reads `oligo_activation.tsv` from the run above and
correlates each oligo's DNA shape (DNAshapeR), GC, CpG o/e, 10-bp A/T periodicity and, when every oligo is at least
147 bp, NuPoP nucleosome occupancy (the same features as pipeline step 12) with the median activation rank, which is
taken on the replicate-averaged log2 folds. Spearman rho with a permutation p (99,999 permutations by default) and
BH over features; rho < 0 means the feature is higher in oligos that activate more. With a few dozen oligos this is
exploratory, and GC correlates with several shape features, so check the GC row first.

    Rscript extra/oligo_activation/oligo_dna_physics.R --activation <out>/oligo_activation.tsv

Writes `oligo_dna_physics_features.tsv`, `oligo_dna_physics_correlations.tsv` and `oligo_dna_physics.png/.pdf`
next to the activation table (`--out` to change).

**A shape table computed elsewhere** (`extra/oligo_activation/oligo_shape_table_vs_activation.R`; cluster login node
or laptop; needs only data.table; seconds). Same test as above, but on metrics you already have: it takes a table of
one row per oligo (`sequence_id`, `sequence`, one numeric column per metric, as written by an external DNA-shape or
modelling tool) and correlates every numeric column with `median_rank` from `oligo_activation.tsv`. The two tables
are matched by sequence (`--match id` to match `sequence_id` to `oligo_id` instead); oligos in only one of them are
named and left out. Spearman rho with a permutation p and BH over the metrics tested; constant, all-missing and
too-sparse metrics are reported rather than dropped, and a metric with fewer than five distinct values is flagged as
a grouping rather than a trend. `--rank-column` correlates against another column of the activation table.

    Rscript extra/oligo_activation/oligo_shape_table_vs_activation.R \
        --shape dna_shape_summary.tsv --activation <out>/oligo_activation.tsv

Writes `<shape table>_vs_activation.tsv` (`--out` to change the prefix).

## ERV report (`extra/erv/`)

`extra/erv/erv_report.py` builds one folder answering where a set of ERV elements sits in the run: in the genome, in
the peaks, in the motif families and modules, and in CenSat. Cluster login node (or laptop), crossrun environment
active, minutes; nothing in the run is changed.

It exists because the element name is lost twice in the pipeline: step 01 reduces the RepeatMasker annotation to
`class/family` (`LTR/ERVK`), so `LTR7`, `LTR17` and `HERVK-int` survive only in the original annotation, and the bin
table reduces RepeatMasker further to the class (`LTR`), so the binding models cannot resolve ERVK at all. The script
goes back to the annotation step 01 read (the `repeatmasker:` path recorded in `work/config.env`, a bigBed, BED,
`rmsk.txt` or `.out`) and keeps the names. An annotation without class and family columns cannot distinguish ERVK,
and the script stops and says so.

    python3 extra/erv/erv_report.py --crossrun <outdir> --family ERVK --name 'LTR7*' --name LTR17 \
        [--top20-fasta top_peaks.fa] [--erv-like-pct 20] [--q12 chr1:START-END] [--genome-wide]

`--family` matches the RepeatMasker family exactly; `--name` matches an element name, or a prefix when it ends in
`*`. The union is the "ERV set", and every table reports the names one by one as well. **chr1q12** is worked out
from the CenSat annotation as the largest merged hsat2/hsat3 block on the q arm of chr1 (`--q12-gap`, default
100 kb), taking only blocks that start after the chr1 alpha-satellite array; `--q12 chr1:START-END` overrides it.
That is the satellite block, not a cytoband call, and the coordinates used are written to the output.

Written to `<outdir>/extra/erv` (or `--out`), with a `README.txt` naming every file:

| File | Content |
| - | - |
| `erv00_sites`, `erv00_inputs` | every selected repeat copy; the annotation, selection, chr1q12 definition and settings |
| `erv01_sites_by_chromosome` | copies per element and chromosome, with copies and bp in chr1q12 |
| `erv02_peaks_in_erv` | one row per peak × overlapping copy, with `signal_value` and the overlap in bp |
| `erv03_peaks_in_erv_summary` | per sample: peaks in the ERV set, in chr1q12, a Fisher test against the other samples pooled (BH), and the median signal in and outside |
| `erv04_motif_sites_in_erv_per_sample`, `erv04b_..._genome_wide` | motif sites in peak windows falling in the ERV set, per family and element; with `--genome-wide`, the same over the whole genome |
| `erv05_erv_like_families`, `erv06_erv_like_modules` | the share of each family's peak sites in the ERV set, the `--erv-like-pct` flag, the best ERV-like Dfam match, and the same aggregated to modules |
| `erv07_censat_by_erv` | per CenSat class: ERV copies and bp in it, ERV bp per Mb, and the ERV-like families' sites |
| `erv08_top_peaks` | the top `--top-n` peaks of each sample by `signal_value`, flagged for ERV, CenSat class and chr1q12 |
| `erv09`, `erv10` | with `--top20-fasta`: FIMO of the family representatives in those sequences, per sequence and family |
| figures | copies per chromosome; peak signal in versus outside the ERV set; the ERV-like share per family |

Also copied in unchanged: the `LTR/*` rows of `table03a_repeat_enrichment` (the shuffled-peak null, at class level),
`table03c`, `table02a`, `table02m`, `table02h`, `table02f` and the RepeatMasker and module figures.

`--erv-like-pct` is a reporting cut, not a test, and `erv03`'s Fisher test compares samples with each other; the
genome-wide null for the whole class is the shuffle test already in `table03a`. `--genome-wide` reads the whole FIMO
cache (around 10^8 sites), so submit that one with `sbatch` rather than running it on the login node.

## Testing

```bash
bash tests/run_test.sh /tmp/crossrun_test
```

`python3 bin/check_names.py` checks, without running anything, that every table the code writes has a data-dictionary entry (and no entry is stale), that table and figure names follow the section numbering, and that `report/figures.yaml` matches the figures the code draws. Run it after adding or renaming an output.

This builds a synthetic genome with planted satellites, a CENP-B-box array, and ETS sites, plus 10 fake pipeline runs. Satellite enrichment rises with time in the WT-construct series only. The whole bundle then runs on it, with stub `fimo`/`tomtom`/`sea` that do exact consensus matching. The stubs exercise the plumbing only; they are not substitutes for MEME Suite. Before the main run it runs the bin-size tuning at test scale (chromosomes chr1–chr2, sizes 50–1000 bp) and then checks the bin table (coverage halves add up, unique ≤ all, GC in 0–1, CenSat bins classed), the tuning record, the drift check and the Stage 0 design tables. `tests/test_retention.R` checks the tuning measure on a planted 400 bp signal. `tests/test_palindrome.py` checks the palindrome score and its shuffle test. `tests/test_genome_sites.py` checks the genome-wide site counts (class boundaries, merged peaks, palindromes, excluded contigs, totals equal to the bin table). `tests/test_inverted_repeats.py` runs the real `einverted` on a planted stem-loop and an (AT)n stretch. Both run inside `tests/run_test.sh`, which therefore needs EMBOSS. `tests/test_family_clustering.R` checks the family rules (complete linkage, overlap and information gates).
`bash tests/test_family_tuning.sh [dir]` runs the family tuning on a synthetic run with a known answer:
frame-shifted copies of one motif, two neighbouring pieces of a tandem repeat, and a degenerate motif. It needs the
real MEME Suite `tomtom`/`fimo`. `bash tests/test_oligo_activation.sh [dir]` tests `extra/oligo_activation/` on synthetic plates and oligos
with a planted motif effect. It needs the real MEME Suite `fimo` (crossrun environment), not the stubs.

`bash tests/test_qc_pass_fail.sh [dir]` checks the QC flag end to end: the column's normalisation, the policy's
validation, the lib.sh and R helpers, that every step which should exclude does and that step 05's scans still
cover every sample, and the report's Sample QC section.
`bash tests/test_clean_outputs.sh [dir]` checks `bin/clean_outputs.py` on a fake output tree: the step map, that a
dry run changes nothing, that a cache inside a deleted directory survives, and that an outdir pointing at a
checkout or a path resolving outside it is refused.
`bash tests/test_censat_secondary.sh [dir]` tests the CenSat primary and secondary classification end to end: the
parser against a small annotation and, when `fengplab/chipseq` is checked out next to this repository (or
`CHIPSEQ_REPO` points at it), against that repository's own fixture and expected classification; then the per-bin
`secondary_set` column of `bin_table.py annotate`, and the `censat_secondary` feature set of the enrichment
(a peak in a record with several secondary classes counted once under each). It needs `bedtools`.
`bash tests/test_model_modules.sh [dir]` covers the binding models: the CenSat exclusion, module terms, the site
gate, and the secondary classes (covariates in the primary fits, the separate secondary-class fits, the gate
report). It uses the real `fixest` and `ashr` when they are installed and otherwise installs the `lm`-based
stand-ins of `tests/make_fake_model_pkgs.R`, which check the wiring and planted effects but not those packages'
own numerics; a run made with the stand-ins says so in its output.
