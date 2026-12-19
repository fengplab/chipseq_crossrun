#!/usr/bin/env bash
# Binding models: CenSat exclusion, module terms (summed and distinct sites), site gate, family vs module fit,
# and the CenSat secondary classes (covariates in the primary fits, the separate secondary-class analysis, gates).
# Synthetic data with planted effects (tests/make_module_model_test.py); runs bin_table.py sites / module_sites and the
# R scripts of steps 18-20 (R/66_term_coverage.R, R/70_level1.R inline, R/72_levels23.R) and checks the results.
# Usage: bash tests/test_model_modules.sh [outdir]      (needs metafor, ggplot2, pheatmap, sandwich in R)
# fixest and ashr: the real packages are used when installed; otherwise tests/make_fake_model_pkgs.R installs
# lm-based stand-ins into <outdir>/rlib and the run is labelled as such (see that script).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
O="${1:-$(mktemp -d)}"; rm -rf "$O"; mkdir -p "$O"
python3 "$ROOT/tests/make_module_model_test.py" "$O"
if ! Rscript -e 'q(status = as.integer(!all(c("fixest", "ashr") %in% rownames(installed.packages()))))'; then
    echo "[test] fixest / ashr not installed: using the lm-based stand-ins (results are approximate)"
    Rscript "$ROOT/tests/make_fake_model_pkgs.R" "$O/rlib"
    export R_LIBS_USER="$O/rlib"
fi
B="$O/work/bins"
FIMO=(); for f in F1 F2 F3 F4 F5 F6; do FIMO+=("$B/fimo/$f.k$f.tsv.gz"); done
python3 "$ROOT/bin/bin_table.py" sites --sizes "$O/genome.sizes" --bin 100 --out "$B" --fimo "${FIMO[@]}"
printf "module_id\tfamily_id\tfimo\nM02\tF3\t%s\nM02\tF4\t%s\n" "$B/fimo/F3.kF3.tsv.gz" "$B/fimo/F4.kF4.tsv.gz" > "$O/members.tsv"
python3 "$ROOT/bin/bin_table.py" module_sites --sizes "$O/genome.sizes" --bin 100 --out "$B" --members "$O/members.tsv" --min-overlap 0.5

cat > "$O/config.yaml" <<EOF
outdir: $O
threads: 2
binding_models:
  arms: [all]
  families: [F1, F2, F3, F4, F5, F6]
  min_bins_per_class: 1000
  nonarray_block: 100000
  level1_threads: 2
  validation_folds: 5
  validation_arms: [all]
  exclude_censat_classes: [hsat3]
  modules:
    enabled: true
    distinct_sites: [M02]
  site_gate:
    min_bins: 50
    min_clusters: 5
  secondary:
    covariate: true
    strata: true
    multilabel: hold_out
    min_bins_per_class: 200
    covariate_min_bins: 200
    site_gate:
      min_bins: 20
      min_clusters: 2
EOF
Rscript "$ROOT/R/66_term_coverage.R" "$O/config.yaml"
for s in S1 S2 S3 S4; do Rscript "$ROOT/R/70_level1.R" "$O/config.yaml" "$s" all; done
Rscript "$ROOT/R/72_levels23.R" "$O/config.yaml"
Rscript "$ROOT/R/censat_gate_report.R" "$O/config.yaml"

Rscript - "$O" <<'EOF'
suppressPackageStartupMessages(library(data.table))
O <- commandArgs(TRUE)[1]; T <- file.path(O, "tables")
ok <- function(cond, what) { if (!isTRUE(cond)) stop("FAIL: ", what, call. = FALSE); cat("  ok:", what, "\n") }
cva <- fread(file.path(T, "table09p_models_term_coverage.tsv"))
ok("stratum" %in% names(cva), "coverage carries the stratum column")
cv <- cva[stratum == "primary"]
ok(!"hsat3" %in% cv$class, "excluded class hsat3 has no coverage rows")
ok(cv[term_set == "families" & term_id == "F6" & class == "hor", site_gate] == "fail", "F6 (3 arrays) fails the site gate in hor")
ok(all(cv[term_set == "families" & term_id != "F6" & class %in% c("hor", "outside_censat"), site_gate] == "pass"), "F1-F5 pass in hor and outside_censat")
ok(setequal(cv[term_set == "modules", unique(term_id)], c("M01", "M02", "F5", "F6")), "module terms: M01, M02, lone F5 and F6 (secondary membership ignored)")
ok(cv[term_set == "modules" & term_id == "M02" & class == "ALL", kind] == "distinct", "M02 counted as distinct sites")
ms <- fread(cmd = sprintf("gzip -dc '%s'", file.path(O, "work/bins/w100/module_sites.tsv.gz")))
st <- fread(cmd = sprintf("gzip -dc '%s'", file.path(O, "work/bins/w100/sites.tsv.gz")))
n34 <- st[family %in% c("F3", "F4"), sum(n)]
ok(sum(ms$n) < 0.75 * n34 && sum(ms$n) > 0.5 * n34, sprintf("distinct M02 sites (%d) well below F3 + F4 sites (%d): shared sites counted once", sum(ms$n), n34))
tun <- fread(file.path(T, "table09q_models_site_gate_tuning.tsv"))
ok(nrow(tun) > 0 && all(tun$share_gated_out >= 0 & tun$share_gated_out <= 1), "gate tuning table")
info <- fread(file.path(T, "table09e_models_level1_info.tsv"))
ok(all(info$bins_excluded_censat > 0) && all(info$excluded_censat_classes == "hsat3"), "info records the excluded bins")
co <- fread(file.path(T, "table09d_models_level1_coefficients.tsv"))
ok(!"hsat3" %in% co$class, "no hsat3 fit")
ok(all(co[term_id == "F6" & class == "hor" & model == "per_class", site_gate] == "fail"), "F6 marked site_gate fail in Level 1")
ov <- fread(file.path(T, "table09f_models_motif_effects.tsv"))
ok(nrow(ov[term_id == "F6" & class == "hor"]) == 0, "F6 in hor left out of Level 2")
e <- function(ts, id, m = "pooled_adjusted", cl = "ALL") ov[term_set == ts & term_id == id & model == m & class == cl, estimate]
cat(sprintf("  families pooled_adjusted: F1 %.3f F2 %.3f F3 %.3f F4 %.3f F5 %.3f\n", e("families","F1"), e("families","F2"), e("families","F3"), e("families","F4"), e("families","F5")))
cat(sprintf("  modules  pooled_adjusted: M01 %.3f M02 %.3f F5 %.3f\n", e("modules","M01"), e("modules","M02"), e("modules","F5")))
ok(abs(e("families", "F1") - 0.5) < 0.15 && abs(e("families", "F2") - 0.5) < 0.15, "F1, F2 near the planted 0.5 (the hsat3 +3.0 is excluded)")
ok(abs(e("families", "F5")) < 0.05, "F5 (null) near 0")
ok(abs(e("modules", "M01") - (e("families", "F1") + e("families", "F2")) / 2) < 0.05, "M01 = average per-family effect of F1, F2")
att <- e("families", "F1") / 0.5            # effects are attenuated (epsilon in the binding definition; README)
ok(abs(e("modules", "M02") / 0.6 - att) < 0.1, sprintf("M02 (distinct sites) recovers the planted 0.6 with F1's attenuation (%.2f)", att))
ok(e("families", "F3") + e("families", "F4") < e("modules", "M02") * 1.2, "F3 + F4 family effects split the shared-site effect")
ok(abs(e("modules", "F5") - e("families", "F5")) < 0.02, "lone F5 the same in both sets")
fm <- fread(file.path(T, "table09r_models_family_vs_module_fit.tsv"))
ok(nrow(fm) > 0 && all(is.finite(fm$mean_mse_families) & is.finite(fm$mean_mse_modules)), "family vs module held-out fit table")
print(fm)
ok(file.exists(file.path(O, "figures/fig09h_module_effects.png")), "Figure 9h drawn")

## ---- CenSat secondary classes -----------------------------------------------------------------
cvs <- cva[stratum == "secondary"]
ok(nrow(cvs) > 0, "secondary-stratum coverage rows written")
ok(!any(grepl("HSat3A1", cvs$class)), "HSat3A1 (only in the excluded hsat3 arrays) has no secondary coverage")
ok(!"S1CxH2L,HSat2B" %in% cvs$class, "multi-label records are not a class of their own under multilabel hold_out")
ok(setequal(cvs[class != "ALL", unique(class)], c("S1CxH1L", "S1CxH2L")), "secondary classes fitted: the two single-label hor sets")
ok(all(cv$class != "S1CxH1L"), "secondary classes do not leak into the primary stratum")
## the gate is applied per stratum with its own thresholds
ok(cvs[term_set == "families" & term_id == "F6" & class == "S1CxH1L", .N] <= 1, "F6 appears at most once per secondary class")
sc <- co[kind == "covariate"]
ok(nrow(sc) > 0, "secondary-class covariates are in the Level 1 coefficients")
ok(all(sc$site_gate == "not applicable"), "covariates carry no site gate")
ok(setequal(unique(sc$term_id), c("S1CxH1L", "S1CxH2L", "HSat2B")), "one covariate per secondary class with enough bins")
cove <- ov[kind == "covariate" & term_id == "S1CxH2L" & model == "pooled_adjusted", estimate]
cat(sprintf("  pooled_adjusted covariates: S1CxH2L %.3f (planted level shift +0.4), S1CxH1L %.3f, HSat2B %.3f\n", cove,
            ov[kind == "covariate" & term_id == "S1CxH1L" & model == "pooled_adjusted", estimate],
            ov[kind == "covariate" & term_id == "HSat2B" & model == "pooled_adjusted", estimate]))
ok(length(cove) == 1 && cove > 0.2 && cove < 0.8, "the planted +0.4 shift of S1CxH2L is recovered as a covariate")
ok(abs(ov[kind == "covariate" & term_id == "HSat2B" & model == "pooled_adjusted", estimate]) < 0.1,
   "HSat2B, which only ever occurs together with S1CxH2L, carries no extra shift")
## inside one primary class the indicators of the secondary classes covering it are collinear: one is dropped and
## the other becomes the contrast between them (here S1CxH1L vs S1CxH2L, so the negative of the planted shift)
ok(nrow(ov[kind == "covariate" & term_id == "S1CxH2L" & model == "per_class" & class == "hor"]) == 0 &&
   ov[kind == "covariate" & term_id == "S1CxH1L" & model == "per_class" & class == "hor", estimate] < -0.2,
   "within hor the two covariates are collinear: one is dropped, the other is their contrast")
## the separate secondary analysis: F2 is planted 0.8 higher in S1CxH2L than in S1CxH1L
sec_e <- function(id, cl) ov[stratum == "secondary" & term_set == "families" & model == "per_secondary_class" &
                              class == cl & term_id == id, estimate]
cat(sprintf("  per_secondary_class F2: S1CxH1L %.3f, S1CxH2L %.3f; F1: %.3f / %.3f\n",
            sec_e("F2", "S1CxH1L"), sec_e("F2", "S1CxH2L"), sec_e("F1", "S1CxH1L"), sec_e("F1", "S1CxH2L")))
ok(sec_e("F2", "S1CxH2L") - sec_e("F2", "S1CxH1L") > 0.3, "F2 is clearly stronger in S1CxH2L (planted +0.8)")
ok(abs(sec_e("F1", "S1CxH2L") - sec_e("F1", "S1CxH1L")) < 0.2, "F1 (no secondary effect) is the same in both")
ok(nrow(ov[stratum == "secondary" & model == "pooled_secondary_adjusted"]) > 0, "pooled secondary fit written")
ok(nrow(ov[stratum == "secondary" & model == "per_class"]) == 0 &&
   nrow(ov[stratum == "primary" & model == "per_secondary_class"]) == 0, "the two analyses are not mixed")
ok(file.exists(file.path(T, "table09s_models_secondary_class_covariates.tsv")), "table09s written")
ok(file.exists(file.path(O, "figures/fig09i_motif_effects_secondary_classes.png")), "Figure 9i drawn")
gr <- fread(file.path(O, "work/models/gate_report/gate_grid.tsv"))
grf <- gr[term_set == "families"]
ok(nrow(grf) > 0 && all(gr$share_gated_out >= 0 & gr$share_gated_out <= 1) &&
   grf[min_bins == 50 & min_clusters == 10, share_gated_out] >= grf[min_bins == 5 & min_clusters == 2, share_gated_out],
   "gate grid: a stricter gate never removes less")
gcv <- fread(file.path(O, "work/models/gate_report/secondary_class_coverage.tsv"))
ok(all(c("S1CxH1L", "S1CxH2L") %in% gcv$class) && all(gcv$bins > 0), "gate report lists the secondary classes with their bins and clusters")
cat("[test] model modules / exclusion / site gate / CenSat secondary classes: all checks passed\n")
EOF
