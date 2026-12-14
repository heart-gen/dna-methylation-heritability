#### 10 / Figure 2: a reproducible gradient of local genetic influence ####
##
## AGENTS.md 11 assigns Figure 2 local SNP-explained variance and the secondary
## held-out prediction. Module 02's terminal decision is
## PASS_RELATIVE_GENETIC_CONTROL_FAIL_ABSOLUTE_LOCUS_PVE, so the *only*
## admissible endpoint is the relative score: absolute PVE percentages, any
## threshold (including 0.10), heritable/non-heritable groups, and the retired
## h2_en_calibrated are all prohibited. No main panel carries a PVE axis.
##
## What this figure can and cannot show
##   local_snp_contribution_score is a within-cell midrank percentile, so its
##   distribution is uniform BY CONSTRUCTION (observed sd 0.2887 = uniform).
##   Plotting that distribution, or its z-score, would show only the definition.
##   The evidence is in what the ranking predicts, agrees with, and reproduces
##   in. Genome Research redesign (2026-12-10), after the reviewer's storyboard:
##
##   a  three example VMRs: observed against out-of-fold predicted methylation
##      per donor, from module 03's per-donor files, chosen by the rule below
##   b  WGBS coverage outside the 450K and EPIC arrays (module 01 QC refresh;
##      the manuscript re-plotted it here from Fig. S3 on 2026-11)
##   c  agreement with conventional cis-GREML (module 02c), the benchmark a
##      geneticist recognizes. It replaces the estimator / locus-geometry
##      forest, which moves to Fig. S5
##   d  held-out prediction across the gradient (module 03 r2_pred_oof)
##   e  concordance across brain regions (2-D density of matched loci)
##   f  concordance across donor groups against its reliability ceiling
##      (module 08), restored from Fig. S10 at the reviewer's request
##
## Fig. S5 (figureS_score_qc) is drawn here as well, because it needs both arms:
## denominators, the unbounded estimate (audit only), the estimator and
## locus-geometry forest, and genic context across the gradient. It replaces
## the manuscript's pdfLaTeX composite figS6_score_qc and the three figures it
## was cut from (figureS_local_control_denominators,
## figureS_local_control_audit_unbounded,
## figureS_local_genetic_control_all_individuals). The all-donor cross-region
## density that was its panel e is its own figure since 2026-12-14
## (figureS_crossregion_concordance_all_donors, PI), so the manuscript can cite
## it wherever the all-donor concordance is reported. Modules 03 and 08 ran in
## the AA arm only, so Figure 2 is an AA figure and this script runs once, with
## --cohort AA; the all-donor arm enters through Fig. S5 and that figure.
##
## Which prediction number panel d may carry
##   AGENTS.md 7.3 names ONE primary v2 prediction endpoint: `r2_pred_oof`,
##   the END-TO-END out-of-fold R-squared emitted by module 03, in which the
##   locus screen and the residualization are also learned inside the outer
##   training donors. Module 02 emits its own `r2_oof` from the nested CV
##   inside its joint-feature elastic net; that is a MODEL-LEVEL out-of-fold
##   statistic, and AGENTS.md 4 separates the two standards explicitly. Until
##   2026-09-23 the prediction panel plotted module 02's `r2_oof` under the
##   label "Held-out R2". Module 02's `r2_oof` stays in Fig. S5's forest,
##   labelled as the model-level statistic it is.
##
## Usage:
##   Rscript 02_figure2_local_control.R --cohort AA --run-id fig-all-YYYYMMDD

source(file.path(Sys.getenv("V2_REPO_ROOT", "."), "00_shared", "load.R"))
source(file.path(V2_ROOT, "11_integrated_manuscript_outputs", "_h",
                 "00_figure_theme.R"))

suppressPackageStartupMessages({
    library(patchwork)
    library(scales)
    library(GenomicRanges)
})

opts <- parse_v2_args(require = c("cohort", "run_id"))
cohort <- opts$cohort
if (cohort != "AA") {
    stop("Figure 2 is the AA arm's figure, and Fig. S5 reads the all-donor arm ",
         "from the AA invocation. Run this script with --cohort AA only.")
}
ALL_ARM <- "all_individuals"
ARM_LABELS <- c(AA = "Black American donors", all_individuals = "All donors")
regions <- load_config("cohorts")$regions

module_root <- file.path(V2_ROOT, "11_integrated_manuscript_outputs")
## --out-dir renders a review draft outside the immutable run tree, so a panel
## can be iterated on without minting and sealing a run. Same flag as
## 06_figure_region_donor_generalization.R.
run_dir  <- if (!is.null(opts$out_dir)) opts$out_dir else
    file.path(module_root, "_m", "runs", opts$run_id)
fig_dir  <- file.path(run_dir, "figures")
data_dir <- file.path(run_dir, "source_data")

SCRIPT <- "11_integrated_manuscript_outputs/_h/02_figure2_local_control.R"
FILTER <- "local_genetic_control_eligible == TRUE"
STEM   <- "figure2_local_genetic_control"
S5     <- "figureS_score_qc"

## ------------------------------------------------- module 02, both arms
##
## Resolved through the acceptance gate (AGENTS.md 6), never from a run-ID
## template. The template this replaced read `lgv-{cohort}-{region}-20260823`,
## which Module 02 retired on 2026-09-17 in favour of the rescored
## `lgv-AA-*-rescore-20260913` runs -- and because nothing checked, the
## fig-all-20260826-a build shipped on the retired score and could not be cited.
LGV_RUN <- function(coh, r) {
    require_accepted_upstream("02_local_genetic_variance", cohort = coh,
                              region = r)$run_id
}
load_arm <- function(coh) {
    runs <- vapply(regions, function(r) LGV_RUN(coh, r), "")
    rows <- rbindlist(lapply(regions, function(r) {
        d <- fread(file.path(V2_ROOT, "02_local_genetic_variance", "_m", "runs",
                             runs[[r]], "results", "combined",
                             sprintf("local-genetic-control-%s-%s-vmrs.tsv", coh, r)))
        d[, region := r][]
    }), fill = TRUE)
    ## Guard the prohibition at runtime rather than trusting the script to stay
    ## clean: a retired column reappearing upstream must stop the figure, not
    ## silently enter it.
    banned <- intersect(c("h2_en_calibrated", "positive_signal"), names(rows))
    if (length(banned) > 0) {
        stop("Retired quantity present in the module 02 contract (", coh, "): ",
             paste(banned, collapse = ", "), ".")
    }
    stopifnot(all(rows$absolute_pve_interpretation_allowed == FALSE),
              all(rows$local_snp_contribution_score_basis == "pve_cis_joint_unbounded"))
    rows[, region := as_region(region)]
    list(rows = rows, elig = rows[local_genetic_control_eligible == TRUE],
         runs = runs)
}
arm_aa  <- load_arm(cohort)
arm_all <- load_arm(ALL_ARM)
all_rows  <- arm_aa$rows
elig      <- arm_aa$elig
runs_used <- arm_aa$runs
TBL <- function(coh) sprintf(paste0("02_local_genetic_variance results/combined/",
                                    "local-genetic-control-%s-{region}-vmrs.tsv"), coh)

## -------------------- module 03: the end-to-end out-of-fold prediction endpoint
##
## Resolved through the same acceptance gate, so the run IDs land in the source
## data and from there in the run manifest. The join is on vmr_id and is safe
## only because both modules key on the same accepted catalog: assert the
## vmr_set_id agrees rather than trusting it. Module 03's accepted runs consumed
## the PRE-rescore module 02 run for their locus screen, which is why the check
## is on vmr_set_id -- the catalog -- and not on the upstream module 02 run ID.
## `r2_pred_oof` is a genotype-to-phenotype quantity and carries no score in
## it, so the rescore does not touch it.
LSP_RUN <- function(r) {
    require_accepted_upstream("03_local_snp_prediction", cohort = cohort,
                              region = r)$run_id
}
lsp_runs <- vapply(regions, LSP_RUN, "")
lsp_dir <- function(r) file.path(V2_ROOT, "03_local_snp_prediction", "_m", "runs",
                                 lsp_runs[[r]], "results")
pred <- rbindlist(lapply(regions, function(r) {
    d <- fread(file.path(lsp_dir(r), "combined",
                         sprintf("oof-prediction-%s-%s-vmrs.tsv", cohort, r)))
    legacy <- intersect(c("r_squared_cv", "h2_unscaled", "h2_en_calibrated"), names(d))
    if (length(legacy) > 0) {
        stop("Module 03 table for ", r, " carries retired metric(s): ",
             paste(legacy, collapse = ", "), ".")
    }
    if (!"r2_pred_oof" %in% names(d)) {
        stop("Module 03 table for ", r, " has no r2_pred_oof column; it is the ",
             "primary prediction endpoint.")
    }
    want <- unique(all_rows[region == REGION_LABELS[[r]]]$vmr_set_id)
    got <- unique(as.character(d$vmr_set_id))
    if (!identical(sort(want), sort(got))) {
        stop("vmr_set_id disagrees between module 02 (", paste(want, collapse = ","),
             ") and module 03 (", paste(got, collapse = ","), ") for ", r,
             "; the prediction join would cross VMR catalogs.")
    }
    d[, .(vmr_id, region = r, r2_pred_oof)]
}))
pred[, region := as_region(region)]
n_before <- nrow(elig)
elig <- merge(elig, pred, by = c("vmr_id", "region"), all.x = TRUE)
if (nrow(elig) != n_before) {
    stop("Module 03 join changed the eligible row count (", n_before, " -> ",
         nrow(elig), "); vmr_id is not unique within region.")
}
message("[join] end-to-end OOF prediction matched ", sum(!is.na(elig$r2_pred_oof)),
        " of ", nrow(elig), " eligible VMRs")
runs_used_pred <- c(runs_used, lsp_runs)
TBL_PRED <- sprintf(paste("02_local_genetic_variance results/combined/local-genetic-control-%s-{region}-vmrs.tsv",
                          "+ 03_local_snp_prediction results/combined/oof-prediction-%s-{region}-vmrs.tsv"),
                    cohort, cohort)

## ------------------------------------------------------------- shared helpers
spearman_ci <- function(x, y) {
    ok <- stats::complete.cases(x, y); x <- x[ok]; y <- y[ok]
    n <- length(x)
    rho <- stats::cor(x, y, method = "spearman")
    ## Fisher z on the Spearman rho, with the Bonett-Wright standard error.
    se <- sqrt((1 + rho^2 / 2) / (n - 3))
    z <- atanh(rho)
    list(rho = rho, lo = tanh(z - 1.96 * se), hi = tanh(z + 1.96 * se), n = n)
}
## Deciles of the rank, not thresholds: no cut point is claimed.
add_decile <- function(el) {
    d <- copy(el)
    d[, decile := cut(local_snp_contribution_score, breaks = seq(0, 1, 0.1),
                      labels = 1:10, include.lowest = TRUE)]
    d[!is.na(decile)]
}
dec <- add_decile(elig)
rho_txt <- function(rho) sprintf("\u03c1 = %.2f", rho)

## ===================================================== a. three example VMRs
##
## What the ranking measures, at three loci. Each point is a donor: the
## covariate-adjusted methylation observed, against the methylation predicted
## from local genotypes by a model that never saw that donor (module 03's
## outer-fold predictions, averaged over the repeats). Shared axes, so the
## shrinkage of the prediction towards zero is comparable across the three.
##
## The rule, fixed here and stated in the legend:
##   * DLPFC. Caudate is perfectly confounded with sequencing batch, and of the
##     other two DLPFC is the region every other example in the manuscript uses.
##   * Deciles 2, 8 and 10: the three regimes panel d shows -- no prediction
##     (decile 2, rather than the extreme tail of decile 1), partial (8), strong
##     (10).
##   * In each decile, the VMR whose r2_pred_oof is closest to the decile's
##     median; ties broken by distance to the decile's median score. A typical
##     locus for its decile, not the best one.
## The donor key is replaced by an index in the source data.
EX_REGION  <- "dlpfc"
EX_DECILES <- c(2L, 8L, 10L)
ex_pool <- dec[region == REGION_LABELS[[EX_REGION]] & !is.na(r2_pred_oof)]
picks <- rbindlist(lapply(EX_DECILES, function(k) {
    d <- ex_pool[as.integer(decile) == k]
    med_r2 <- stats::median(d$r2_pred_oof)
    med_sc <- stats::median(d$local_snp_contribution_score)
    d[, `:=`(d_r2 = abs(r2_pred_oof - med_r2),
             d_sc = abs(local_snp_contribution_score - med_sc))]
    setorder(d, d_r2, d_sc)
    d[1, .(decile = k, vmr_id, score = local_snp_contribution_score, r2_pred_oof,
           decile_median_r2 = med_r2, decile_median_score = med_sc,
           n_in_decile = nrow(d))]
}))
ex <- rbindlist(lapply(seq_len(nrow(picks)), function(i) {
    p <- picks[i]
    f <- fread(file.path(lsp_dir(EX_REGION), "oof", paste0(p$vmr_id, ".tsv")))
    stopifnot(nrow(f) > 0, all(f$vmr_id == p$vmr_id))
    ## The panel's annotation is the stored endpoint; recompute it from the
    ## per-donor rows (every repeat, every donor, as module 03 pools them) so
    ## the plotted points and the printed R-squared are provably the same data.
    r2 <- 1 - sum((f$y_obs - f$y_pred)^2) / sum((f$y_obs - mean(f$y_obs))^2)
    if (abs(r2 - p$r2_pred_oof) > 1e-9 * max(1, abs(p$r2_pred_oof))) {
        stop("R-squared recomputed from ", p$vmr_id, "'s out-of-fold file (", r2,
             ") differs from module 03's r2_pred_oof (", p$r2_pred_oof, ").")
    }
    f[, .(y_obs = mean(y_obs), y_pred = mean(y_pred), n_repeats = .N),
      by = donor][, `:=`(decile = p$decile, vmr_id = p$vmr_id)][]
}))
ex[, donor_index := match(donor, unique(donor))]
ex[, donor := NULL]
DEC_STRIP <- function(k) factor(sprintf("Decile %d", k),
                                levels = sprintf("Decile %d", EX_DECILES))
ex[, strip := DEC_STRIP(decile)]
picks[, strip := DEC_STRIP(decile)]
## round() + 0 turns a negative zero into "0.00" rather than "-0.00".
picks[, lab := sprintf("R\u00b2 = %.2f", round(r2_pred_oof, 2) + 0)]
message("[examples] ", paste(sprintf("decile %d %s (score %.3f, R2 %.3f)",
                                     picks$decile, picks$vmr_id, picks$score,
                                     picks$r2_pred_oof), collapse = "; "))
ex_lim <- range(c(ex$y_obs, ex$y_pred))

pEx <- ggplot(ex, aes(y_obs, y_pred)) +
    geom_hline(yintercept = 0, colour = PAL_NULL, linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, colour = "grey45", linewidth = 0.35,
                linetype = "22") +
    geom_point(size = 0.75, alpha = 0.7, stroke = 0,
               colour = REGION_COLORS[["DLPFC"]]) +
    geom_text(data = picks, aes(x = -Inf, y = Inf, label = lab), hjust = -0.1,
              vjust = 1.3, size = 2.4, colour = "grey15") +
    facet_wrap(~ strip, nrow = 1) +
    coord_fixed(xlim = ex_lim, ylim = ex_lim) +
    labs(x = "Observed methylation (adjusted, SD units)",
         y = "Predicted from local\ngenotypes (out-of-fold)") +
    BASE_THEME + panel_heading("Representative VMRs") +
    theme(panel.spacing.x = unit(6, "pt"))
## The legend names each locus (PI, 2026-12-10): coordinates from the vmr_id,
## hg38 like every catalog coordinate, and the region.
ex_coord <- function(id) {
    m <- regmatches(id, regexec("^(chr[^:]+):([0-9]+)-([0-9]+)$", id))[[1]]
    stopifnot(length(m) == 4L)
    sprintf("%s:%s\u2013%s", m[2], format(as.numeric(m[3]), big.mark = ","),
            format(as.numeric(m[4]), big.mark = ","))
}
picks[, coord := vapply(vmr_id, ex_coord, "")]
legend_note(run_dir, STEM, "a", paste0(
    "Three ", REGION_LABELS[[EX_REGION]], " VMRs (hg38), one from each of deciles ",
    paste(EX_DECILES, collapse = ", "), " of relative local genetic influence: ",
    paste(sprintf("%s (decile %d, held-out R-squared %.2f)", picks$coord,
                  picks$decile, round(picks$r2_pred_oof, 2) + 0), collapse = "; "),
    ". In each decile, the VMR whose held-out R-squared is closest to the decile ",
    "median (ties broken by distance to the median score). Each point is a ",
    "donor: covariate-adjusted methylation against the methylation predicted ",
    "from local genotypes by a model fitted without that donor, averaged over ",
    "cross-validation repeats. Dashed line, identity."))

## ================================================ b. beyond array coverage
##
## Both arrays in the panel, named in the legend: the fraction is meaningless
## without knowing which array it is relative to. Module 01's QC refresh holds
## the coverage; assert it was computed on the catalog the score ranks.
PLATFORMS <- c("450K", "EPIC")
cov_runs <- vapply(regions, function(r) QC_REFRESH_RUN(cohort, r), "")
coverage <- rbindlist(lapply(regions, function(r) {
    d <- fread(file.path(V2_ROOT, "01_vmr_catalog", "_m", "runs", cov_runs[[r]],
                         "qc", "array_coverage.tsv"))
    stopifnot(identical(unique(d$vmr_set_id),
                        unique(all_rows[region == REGION_LABELS[[r]]]$vmr_set_id)))
    d[, region := r][]
}), fill = TRUE)
cov_p <- coverage[array_platform %in% PLATFORMS]
if (!setequal(unique(cov_p$array_platform), PLATFORMS)) {
    stop("Array coverage rows missing for ",
         paste(setdiff(PLATFORMS, cov_p$array_platform), collapse = ", "),
         ". Run 01_vmr_catalog/_h/04b_rerun_array_coverage.R first.")
}
cov_long <- melt(cov_p, id.vars = c("region", "array_platform"),
                 measure.vars = c("frac_vmr_cpgs_off_array",
                                  "frac_vmrs_invisible_to_array"),
                 variable.name = "metric", value.name = "frac")
cov_long[, metric := factor(metric, levels = c("frac_vmr_cpgs_off_array",
                                               "frac_vmrs_invisible_to_array"),
                            labels = c("CpGs", "VMRs"))]
cov_long[, region := factor(unname(REGION_LABELS[region]),
                            levels = rev(unname(REGION_LABELS)))]
cov_long[, array_platform := factor(array_platform, levels = PLATFORMS)]
## The percentages print inside the bar ends, which needs every bar long.
stopifnot(all(cov_long$frac > 0.4))

pCov <- ggplot(cov_long, aes(frac, region, fill = array_platform)) +
    geom_col(width = 0.78, position = position_dodge(width = 0.8)) +
    geom_text(aes(label = percent(frac, accuracy = 0.1)),
              position = position_dodge(width = 0.8), hjust = 1.08, size = 1.9,
              colour = "white") +
    facet_grid(metric ~ .) +
    scale_fill_manual(values = PLATFORM_COLORS, name = NULL) +
    scale_x_continuous(labels = percent_format(accuracy = 1), breaks = c(0, 0.5, 1),
                       limits = c(0, 1), expand = expansion(mult = c(0, 0.04))) +
    labs(x = "Outside array coverage", y = NULL) +
    BASE_THEME + GRID_X + panel_heading("Methylation array coverage") +
    theme(legend.position = "top", legend.margin = margin(0, 0, -6, 0),
          legend.key.size = unit(0.3, "cm"),
          strip.text.y.right = element_text(angle = -90, face = "bold", size = 8),
          panel.spacing.y = unit(5, "pt"))
legend_note(run_dir, STEM, "b", paste(
    "Share of VMR CpGs, and of VMRs containing no array CpG, outside Illumina",
    "450K and EPIC array probes."))

## ====================================== c. agreement with conventional cis-GREML
##
## Module 02c: one cis-window GRM per VMR, GCTA unconstrained REML (FUSION's
## formulation primary), fitted to the same donors, SNPs and phenotypes as
## module 02. Agreement between estimators on shared data, not replication.
## No per-VMR h2 is reportable and no level is compared across regions
## (config/cis_greml_sensitivity.yml: interpretation), so each region has its
## own y axis. The mean per decile is the aggregate 02c is allowed to show.
## Fig. S6 carries the Fisher-scoring sensitivity and the convergence panel.
CGS_MODULE <- "02c_cis_greml_sensitivity"
ccfg <- load_config("cis_greml_sensitivity")
stopifnot(identical(ccfg$cohort, cohort),
          isFALSE(as.logical(ccfg$interpretation$cross_region_level_comparison_allowed)))
cgs_runs <- vapply(regions, function(r) {
    require_accepted_upstream(CGS_MODULE, cohort, r)$run_id
}, "")
cgs_f <- function(stem) file.path(V2_ROOT, CGS_MODULE, "_m", "combined",
                                  paste0("cis-greml-", stem, "-", cohort, ".tsv"))
cpf <- fread(cgs_f("decile-profile"))
cod <- fread(cgs_f("ordering"))
for (d in list(cpf, cod)) {
    stopifnot(all(d$per_vmr_absolute_h2_reportable %in% c(FALSE, "FALSE")),
              all(d$greml_significance_class_allowed %in% c(FALSE, "FALSE")),
              all(d$replaces_module_02_score %in% c(FALSE, "FALSE")))
    ## The combined tables must be the accepted runs' collation, region by region.
    stopifnot(setequal(paste(d$region, d$source_run_id),
                       paste(names(cgs_runs), cgs_runs)))
}
CGS_PRIMARY <- unique(cod[reml_role == "primary", reml_mode])
stopifnot(length(CGS_PRIMARY) == 1L)
score_col <- ccfg$summaries$score_column
stopifnot(identical(score_col, "local_snp_contribution_score"))
gp <- cpf[reml_mode == CGS_PRIMARY]
gr <- cod[reml_mode == CGS_PRIMARY & against == score_col]
stopifnot(nrow(gr) == length(regions))
for (d in list(gp, gr)) d[, region := as_region(region)]
gr[, lab := rho_txt(estimate)]

pG <- ggplot(gp, aes(score_decile, estimate, colour = region)) +
    score_bar() +
    geom_hline(yintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_line(linewidth = 0.45) +
    geom_pointrange(aes(ymin = ci_low, ymax = ci_high), size = 0.12,
                    linewidth = 0.35) +
    geom_text(data = gr, aes(x = 0.7, y = Inf, label = lab), hjust = 0,
              vjust = 1.4, size = 2.4, colour = "grey15", inherit.aes = FALSE) +
    facet_wrap(~ region, nrow = 1, scales = "free_y") +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_x_continuous(breaks = DECILE_BREAKS) +
    labs(x = LAB_SCORE_DECILE, y = "Mean cis-GREML estimate") +
    BASE_THEME + DECILE_AXIS_THEME + panel_heading("Agreement with cis-GREML") +
    theme(panel.spacing.x = unit(8, "pt"))
legend_note(run_dir, STEM, "c", paste(
    "Mean conventional cis-window GREML estimate (GCTA unconstrained REML, FUSION",
    "formulation; same donors, cis SNPs and covariates) by decile of relative",
    "local genetic influence, with delete-one-chromosome jackknife 95% CIs; each",
    "region on its own axis. Spearman rho between the per-VMR GREML estimate and",
    "relative local genetic influence printed per region. Fisher-scoring",
    "sensitivity and convergence in Fig. S6."))

## =================================== d. held-out prediction across the gradient
##
## The secondary endpoint, module 03's `r2_pred_oof` (AGENTS.md 7.3), and the
## axis is prediction accuracy, never variance explained. Negative values are
## RETAINED and never swapped for `cor2_oof`: median and quartiles are taken on
## the raw column, and the count of negative loci per decile ships in the
## source data, so the retention is auditable from the table.
dec_sum <- dec[, .(
    n = .N,
    n_r2_negative = sum(r2_pred_oof < 0, na.rm = TRUE),
    n_r2_missing = sum(is.na(r2_pred_oof)),
    median = median(r2_pred_oof, na.rm = TRUE),
    q25 = quantile(r2_pred_oof, 0.25, na.rm = TRUE),
    q75 = quantile(r2_pred_oof, 0.75, na.rm = TRUE)), by = .(region, decile)]
setorder(dec_sum, region, decile)

pPred <- ggplot(dec_sum, aes(as.integer(decile), median, colour = region,
                             fill = region)) +
    score_bar() +
    geom_hline(yintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.16, colour = NA) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1.2) +
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    scale_fill_manual(values = REGION_COLORS, guide = "none") +
    scale_x_continuous(breaks = DECILE_BREAKS) +
    labs(x = LAB_SCORE_DECILE, y = "Held-out R\u00b2\n(end-to-end out-of-fold)") +
    BASE_THEME + DECILE_AXIS_THEME + panel_heading("Held-out prediction") +
    theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98),
          legend.justification = c(0, 1),
          legend.key.size = unit(0.32, "cm"),
          legend.background = element_blank())
legend_note(run_dir, STEM, "d", paste(
    "Median end-to-end out-of-fold R-squared of VMR methylation from local",
    "genotypes per decile of relative local genetic influence, with",
    "interquartile bands; the locus screen and covariate adjustment were",
    "learned in training donors only, and negative values are retained."))

## ================================== e. concordance across brain regions
##
## VMR sets are called per region, so loci are matched by genomic overlap rather
## than by vmr_set_id, which is region-specific by design.
pair_concordance <- function(el, r1, r2) {
    a <- el[region == REGION_LABELS[[r1]]]
    b <- el[region == REGION_LABELS[[r2]]]
    ga <- GRanges(a$chrom, IRanges(a$start, a$end))
    gb <- GRanges(b$chrom, IRanges(b$start, b$end))
    ov <- findOverlaps(ga, gb)
    ## One VMR can overlap several in the other region; keep the widest overlap
    ## so each locus contributes once.
    w <- width(pintersect(ga[queryHits(ov)], gb[subjectHits(ov)]))
    dt <- data.table(qi = queryHits(ov), si = subjectHits(ov), w = w)
    setorder(dt, qi, -w)
    dt <- unique(dt, by = "qi")
    setorder(dt, si, -w)
    dt <- unique(dt, by = "si")
    s <- spearman_ci(a$local_snp_contribution_score[dt$qi],
                     b$local_snp_contribution_score[dt$si])
    pair <- paste(REGION_LABELS[[r1]], "vs", REGION_LABELS[[r2]])
    list(summary = data.table(pair = pair, rho = s$rho, lo = s$lo, hi = s$hi, n = s$n),
         loci = data.table(pair = pair,
                           region_x = REGION_LABELS[[r1]], region_y = REGION_LABELS[[r2]],
                           vmr_id_x = a$vmr_id[dt$qi], vmr_id_y = b$vmr_id[dt$si],
                           rank_x = a$local_snp_contribution_score[dt$qi],
                           rank_y = b$local_snp_contribution_score[dt$si]))
}
region_pairs <- function(el) {
    l <- list(pair_concordance(el, "caudate", "dlpfc"),
              pair_concordance(el, "caudate", "hippocampus"),
              pair_concordance(el, "dlpfc", "hippocampus"))
    s <- rbindlist(lapply(l, `[[`, "summary"))
    loci <- rbindlist(lapply(l, `[[`, "loci"))
    s[, pair := factor(pair, levels = pair)]
    loci[, pair := factor(pair, levels = levels(s$pair))]
    s[, lab := sprintf("%s\nn = %s", rho_txt(rho), label_comma()(n))]
    list(summary = s, loci = loci)
}
## The matched loci drawn as a 2-D density of within-region rank against
## within-region rank, one facet per pair: the concordance is the diagonal
## ridge. 20 x 20 bins, so each cell is a 5 x 5 percentile window. The fill is
## the score ramp's slate, not a warm ramp that would read as caudate rust, on
## a square-root scale: linear, the one dense top-right bin of DLPFC vs
## hippocampus washed the ridge out to the ramp's palest end.
## The score ramp's hue, deepened at both ends for contrast (PI, 2026-12-10):
## on SCORE_RAMP itself the sparse bins all but vanished into the white.
DENSITY_RAMP <- c("#D9E0E9", "#9CA3AD", "#2B2E33")
density_panel <- function(pp) {
    ggplot(pp$loci, aes(rank_x, rank_y)) +
        geom_bin2d(bins = 20) +
        geom_abline(slope = 1, intercept = 0, colour = "grey20", linewidth = 0.35,
                    linetype = "22") +
        geom_text(data = pp$summary, aes(x = 0.04, y = 0.96, label = lab),
                  hjust = 0, vjust = 1, size = 2.3, colour = "grey10",
                  lineheight = 0.95) +
        ## Two-line strip: the square facets are too narrow for "X vs Y".
        facet_wrap(~ pair, nrow = 1,
                   labeller = as_labeller(function(x) sub(" vs ", " vs\n", x))) +
        scale_fill_gradientn(colours = DENSITY_RAMP, name = "VMRs",
                             transform = "sqrt", breaks = c(10, 100, 300)) +
        scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"),
                           expand = expansion(0)) +
        scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"),
                           expand = expansion(0)) +
        coord_fixed() +
        labs(x = "Rank in first region", y = "Rank in\nsecond region") +
        BASE_THEME +
        theme(legend.position = "right", legend.key.height = unit(0.42, "cm"),
              legend.key.width = unit(0.22, "cm"), panel.spacing.x = unit(6, "pt"),
              strip.text = element_text(face = "bold", size = 8.5))
}
pairs_aa <- region_pairs(elig)
pDens <- density_panel(pairs_aa) + panel_heading("Cross-region concordance")
legend_note(run_dir, STEM, "e", paste(
    "VMRs matched across regions by widest genomic overlap, placed by their",
    "within-region rank of relative local genetic influence in each region, as",
    "a 2-D density; dashed line, identity. Spearman rho and the number of",
    "matched VMRs printed per pair."))

## ================================== f. concordance across donor groups
##
## Module 08's donor-group concordance: the ranking estimated separately in
## Black American and non-Hispanic white American donors, compared on shared
## loci, against the reliability ceiling the comparison cannot exceed. The
## region/donor figure (06_figure_region_donor_generalization.R) drew the same
## numbers as its panel d until 2026-12-14, when that copy was dropped; this is
## the only one. Module 08 is AA-keyed and spans the three regions under the
## literal region `crossregion`.
RDG <- require_accepted_upstream("08_region_donor_generalization", cohort,
                                 "crossregion")$run_id
rdg_dir <- file.path(V2_ROOT, "08_region_donor_generalization", "_m", "runs", RDG,
                     "results")
rdg_decision <- fread(file.path(rdg_dir, "region-donor-generalization-decision.tsv"))
stopifnot(rdg_decision$decision[[1]] == "PASS_REGION_DONOR_GENERALIZATION_QC")
donor_group <- fread(file.path(rdg_dir, "donor-group-concordance.tsv"))
## The interpretation constraints are guarded here, not trusted.
stopifnot(
    all(donor_group$donor_group_inference == "concordance_only"),
    !any(as.logical(donor_group$ancestry_effect_claim_allowed)),
    !any(as.logical(donor_group$pooled_rank_emitted)),
    all(as.numeric(donor_group$spearman_score) <=
            as.numeric(donor_group$reliability_ceiling) + 1e-6))
GROUP_LABELS <- unlist(config_get(load_config("region_donor_generalization"),
                                  "interpretation.group_labels"))
dg <- copy(donor_group)
dg[, region_lab := sprintf("%s\n%d / %d donors", REGION_LABELS[region],
                           n_donors_a, n_donors_b)]
dg[, region_lab := factor(region_lab, levels = rev(
    region_lab[order(match(region, names(REGION_LABELS)))]))]
dg[, region_col := as_region(region)]
DG_LO <- 0.6
stopifnot(all(dg$spearman_score > DG_LO))

pDg <- ggplot(dg, aes(y = region_lab)) +
    ## A thin guide to the ceiling, not a bar: a wide grey bar read as an
    ## interval (PI, 2026-12-10). The concordance has no interval here.
    geom_segment(aes(x = DG_LO, xend = reliability_ceiling, yend = region_lab),
                 colour = "grey70", linewidth = 0.4, lineend = "butt") +
    geom_point(aes(x = reliability_ceiling), shape = 124, size = 4.2,
               colour = PAL_CHARCOAL) +
    geom_point(aes(x = spearman_score, colour = region_col), size = 2.2) +
    geom_text(aes(x = spearman_score, label = sprintf("%.2f", spearman_score)),
              nudge_y = 0.36, size = 2.3, colour = "grey15") +
    annotate("text", x = max(dg$reliability_ceiling), y = Inf, vjust = 1.1,
             hjust = 0.5, size = 2.2, colour = PAL_CHARCOAL,
             label = "reliability\nceiling", lineheight = 0.85) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_x_continuous(limits = c(DG_LO, 1), breaks = seq(DG_LO, 1, 0.1),
                       expand = expansion(mult = c(0, 0.03))) +
    scale_y_discrete(expand = expansion(add = c(0.5, 1))) +
    labs(x = sprintf("Spearman \u03c1, %s vs\n%s donors",
                     GROUP_LABELS[["AA"]], GROUP_LABELS[["EA"]]), y = NULL) +
    BASE_THEME + panel_heading("Donor-group concordance") +
    theme(axis.text.y = element_text(size = 7.2, lineheight = 0.9),
          axis.title.x = element_text(size = 8, lineheight = 0.95))
legend_note(run_dir, STEM, "f", paste0(
    "Spearman correlation between the rankings estimated separately in ",
    GROUP_LABELS[["AA"]], " and ", GROUP_LABELS[["EA"]], " donors on shared ",
    "VMRs (dot), against the analytic reliability ceiling that the two groups' ",
    "estimation noise permits (tick; Methods, Fig. S10). Concordance only: no ",
    "ancestry effect is estimated."))

## ------------------------------------------------------------ assemble Fig 2
## No free(): a freed row puts its right-hand tag at the cell edge, away from
## the heading it should sit beside (patchwork 1.3.2). The rows only need it
## when a left panel carries long labels, which the forest that moved to
## Fig. S5 did.
row1 <- (pEx | pCov) + plot_layout(widths = c(2.05, 1))
row2 <- (pG | pPred) + plot_layout(widths = c(1.5, 1))
row3 <- (pDens | pDg) + plot_layout(widths = c(1.7, 1))
figure <- (row1 / row2 / row3) +
    plot_layout(heights = c(0.84, 1, 0.88)) +
    fig_tags() & TAG_THEME_HEADED
save_figure(figure, STEM, width = FIG_WIDTH_FULL, height = 6.8, fig_dir = fig_dir)

## ==================================================================== Fig. S5
##
## Score eligibility, the source estimate, and what the score agrees with:
##   a  VMRs scored per region, eligible and excluded (AA)
##   b  the unbounded joint estimate, AUDIT ONLY (AA)
##   c  estimators and locus geometry, both arms (Figure 2a until 2026-12-10)
##   d  genic context across the gradient, both arms (Figure 2e until then)
## Panel e, the cross-region concordance with all donors, is drawn after it as
## a figure of its own.
elig_all <- arm_all$elig
dec_all  <- add_decile(elig_all)

## a. denominators. AGENTS.md 11 requires they be reported, not that they
## occupy a main panel; the exclusions/denominator table in
## 10_manuscript_tables.R carries the same numbers.
excl <- all_rows[, .(
    Eligible = sum(local_genetic_control_eligible),
    Excluded = sum(!local_genetic_control_eligible)), by = region]
excl_long <- melt(excl, id.vars = "region", variable.name = "status",
                  value.name = "n")
reasons <- all_rows[local_genetic_control_eligible == FALSE,
                    .N, by = local_genetic_control_exclusion_reason]
setorder(reasons, -N)
pDenom <- ggplot(excl_long, aes(region, n, fill = status)) +
    geom_col(width = 0.68) +
    geom_text(data = excl_long[, .(n = sum(n),
                                   lab = paste0(label_comma()(n[status == "Eligible"]),
                                                "\n(", n[status == "Excluded"],
                                                " excluded)")), by = region],
              aes(label = lab, fill = NULL), vjust = -0.25, size = 2.3,
              lineheight = 0.9, colour = "black") +
    scale_fill_manual(values = c(Eligible = PAL_CHARCOAL, Excluded = PAL_NULL),
                      name = NULL) +
    scale_y_continuous(labels = label_number(scale_cut = cut_short_scale()),
                       expand = expansion(mult = c(0, 0.36))) +
    labs(x = NULL, y = "VMRs scored") +
    BASE_THEME + NO_TITLES +
    theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))

## b. The unbounded joint estimate is the score's basis. It is shown ONLY as a
## diagnostic: module 02 failed its absolute-PVE gate, so no value here is
## interpretable as variance explained, and nothing downstream may use it.
pAudit <- ggplot(elig, aes(pve_cis_joint_unbounded, colour = region)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35,
               linetype = "dashed") +
    geom_density(linewidth = 0.5) +
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    labs(x = "Unbounded joint estimate (audit only)", y = "Density") +
    BASE_THEME + NO_TITLES +
    theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))

## c. What the rank agrees with, and what it does not. Independent estimators
## of local genetic influence should track the rank; locus geometry should not,
## because a ranking driven by SNP count or LD would be an artifact. The two
## `*_oof` entries are module 02's own nested-CV statistics, so they are named
## for the standard they meet (AGENTS.md 4: model-level, not end-to-end).
CONCORD <- c(bslmm_pve = "BSLMM PVE",
             he_h2     = "Haseman-Elston",
             rho2_oof  = "Model-level OOF \u03c1\u00b2",
             r2_oof    = "Model-level OOF R\u00b2")
GEOMETRY <- c(num_snps  = "cis SNPs",
              p_eff     = "Effective rank",
              ld_metric = "LD")
conc_of <- function(el, coh) {
    out <- rbindlist(lapply(names(c(CONCORD, GEOMETRY)), function(v) {
        el[, {
            s <- spearman_ci(local_snp_contribution_score, get(v))
            .(variable = v, rho = s$rho, lo = s$lo, hi = s$hi, n = s$n)
        }, by = region]
    }))
    out[, arm := coh]
}
conc <- rbind(conc_of(elig, cohort), conc_of(elig_all, ALL_ARM))
conc[, group := factor(fifelse(variable %in% names(CONCORD), "Estimators",
                               "Geometry"), levels = c("Estimators", "Geometry"))]
conc[, label := factor(c(CONCORD, GEOMETRY)[variable],
                       levels = rev(c(CONCORD, GEOMETRY)))]
conc[, arm_lab := factor(ARM_LABELS[arm], levels = ARM_LABELS)]

pForest <- ggplot(conc, aes(rho, label, colour = region)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi),
               position = position_dodge(width = 0.62), linewidth = 0.42) +
    geom_point(size = 1.4, position = position_dodge(width = 0.62)) +
    facet_grid(group ~ arm_lab, scales = "free_y", space = "free_y") +
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    scale_x_continuous(limits = c(-0.05, 1), breaks = seq(0, 1, 0.25)) +
    labs(x = paste("Spearman correlation with", LAB_SCORE), y = NULL) +
    BASE_THEME + NO_TITLES + GRID_Y +
    theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0),
          strip.text.y.right = element_text(angle = -90, face = "bold"),
          panel.spacing.x = unit(10, "pt"))

## d. Genic context across the rank -- descriptive proportions only, no
## enrichment test, no threshold. Joined to the module 01 QC refresh on vmr_id:
## both modules key on the same accepted catalog, so the join is exact.
CTX_LEVELS <- c("Promoter", "5' UTR", "Exon", "Intron", "3' UTR", "Intergenic")
SHOW <- c("Promoter", "Intron", "Intergenic")
ctx_of <- function(d, coh) {
    ctx <- rbindlist(lapply(regions, function(r) {
        x <- fread(file.path(V2_ROOT, "01_vmr_catalog", "_m", "runs",
                             QC_REFRESH_RUN(coh, r), "qc",
                             "distance_to_nearest_gene.tsv"))
        x[, region := r][, .(vmr_id, region, genomic_context)]
    }))
    ctx[, region := as_region(region)]
    j <- merge(d[, .(vmr_id, region, decile)], ctx, by = c("vmr_id", "region"))
    if (nrow(j) == 0) stop("Genic context join produced no rows for ", coh, ".")
    message("[join] genic context (", coh, ") matched ", nrow(j), " of ",
            nrow(d), " scored VMRs")
    s <- j[, .N, by = .(region, decile, genomic_context)]
    s[, frac := N / sum(N), by = .(region, decile)]
    s[, arm := coh]
}
ctx_sum <- rbind(ctx_of(dec, cohort), ctx_of(dec_all, ALL_ARM))
## The rare UTR and exon classes stay in the source data rather than as near-zero
## lines nobody can read.
ctx_show <- ctx_sum[genomic_context %in% SHOW]
ctx_show[, genomic_context := factor(genomic_context, levels = SHOW)]
## The manuscript's abbreviation in the row strips: "Black American donors" is
## taller than a facet row, even on two lines.
ARM_SHORT <- c(AA = "BA donors", all_individuals = "All donors")
ctx_show[, arm_lab := factor(ARM_SHORT[arm], levels = ARM_SHORT)]
pCtx <- ggplot(ctx_show, aes(as.integer(decile), frac, colour = region)) +
    score_bar() +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1) +
    facet_grid(arm_lab ~ genomic_context) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_x_continuous(breaks = DECILE_BREAKS) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    labs(x = LAB_SCORE_DECILE, y = "VMRs") +
    BASE_THEME + NO_TITLES + DECILE_AXIS_THEME +
    theme(strip.text.y.right = element_text(angle = -90, face = "bold", size = 8))

s5_top <- (pDenom | pAudit) + plot_layout(widths = c(1, 1))
figS5 <- (free(s5_top) / pForest / free(pCtx)) +
    plot_layout(heights = c(0.85, 1.15, 1.1)) +
    fig_tags() & TAG_THEME
save_figure(figS5, S5, width = FIG_WIDTH_FULL, height = 7.4, fig_dir = fig_dir)
for (p in list(
    c("a", paste("VMRs scored per region in Black American donors, divided into",
                 "eligible and excluded VMRs; exclusion reasons in the source data.")),
    c("b", paste("Distribution of the unbounded joint estimate from which relative",
                 "local genetic influence is derived, shown as a diagnostic only. It",
                 "is not interpretable as absolute variance explained: Module 02",
                 "failed its absolute-PVE gate, and nothing downstream uses it.")),
    c("c", paste("Spearman correlations of relative local genetic influence with its",
                 "input estimators (model-level out-of-fold statistics are Module 02's",
                 "nested cross-validation, not the end-to-end endpoint of Figure 2d)",
                 "and with locus-geometry covariates, in Black American donors and in",
                 "all donors; Fisher-z 95% intervals.")),
    c("d", paste("Percentage of VMRs in promoter, intronic and intergenic context by",
                 "decile of relative local genetic influence, in both donor sets;",
                 "descriptive proportions, no enrichment test.")))) {
    legend_note(run_dir, S5, p[[1]], p[[2]])
}

## ======================= all-donor cross-region concordance, a figure of its own
##
## Figure 2e repeated with all donors (Black American and non-Hispanic white
## American), one row across the page; Fig. S5e until 2026-12-14. One panel, so
## no tag or heading: the legend title names it. The density, matching and
## Spearman are Figure 2e's own (density_panel, region_pairs), so the two
## figures differ only in the donors.
S_ALLCONC <- "figureS_crossregion_concordance_all_donors"
pairs_all <- region_pairs(elig_all)
save_figure(density_panel(pairs_all) + NO_TITLES, S_ALLCONC,
            width = FIG_WIDTH_FULL, height = 2.75, fig_dir = fig_dir)
legend_note(run_dir, S_ALLCONC, "a", paste(
    "As Figure 2e, with all donors: VMRs matched across regions by widest",
    "genomic overlap, placed by their within-region rank of relative local",
    "genetic influence in each region, as a 2-D density; dashed line, identity.",
    "Spearman rho and the number of matched VMRs printed per pair."))

## ---------------------------------------------------------- source data
## Panel names follow the RENDERED tag.
sd <- function(dt, stem, panel, runs, tbl, filt) {
    write_source_data(dt, paste0(stem, "_panel_", panel), runs, tbl, SCRIPT, filt,
                      data_dir)
}
OOF_TBL <- "03_local_snp_prediction results/oof/{vmr_id}.tsv"
sd(ex[, .(decile, vmr_id, donor_index, n_repeats, y_obs, y_pred)], STEM, "a",
   c(runs_used[[EX_REGION]], lsp_runs[[EX_REGION]]), paste(TBL_PRED, "+", OOF_TBL),
   paste(FILTER, "; DLPFC; per donor, the mean over cross-validation repeats of",
         "the out-of-fold observed and predicted values; donor key replaced by",
         "an index"))
sd(picks[, .(decile, vmr_id, score, r2_pred_oof, decile_median_r2,
             decile_median_score, n_in_decile)], STEM, "a_selection",
   c(runs_used[[EX_REGION]], lsp_runs[[EX_REGION]]), TBL_PRED,
   paste(FILTER, "; DLPFC, deciles", paste(EX_DECILES, collapse = ", "),
         "; the VMR with r2_pred_oof closest to the decile median, ties by",
         "distance to the median score"))
sd(cov_long, STEM, "b", cov_runs, "01_vmr_catalog qc/array_coverage.tsv",
   paste("array platforms", paste(PLATFORMS, collapse = ", ")))
sd(gp[, .(region, score_decile, n, estimate, se, ci_low, ci_high, n_blocks,
          reml_mode)], STEM, "c", cgs_runs,
   paste0("02c_cis_greml_sensitivity _m/combined/cis-greml-decile-profile-", cohort,
          ".tsv"), paste("reml_mode ==", CGS_PRIMARY))
sd(gr[, .(region, against, n, rho = estimate, ci_low, ci_high, n_blocks,
          reml_mode)], STEM, "c_rho", cgs_runs,
   paste0("02c_cis_greml_sensitivity _m/combined/cis-greml-ordering-", cohort, ".tsv"),
   paste("reml_mode ==", CGS_PRIMARY, "; against ==", score_col))
sd(dec_sum, STEM, "d", runs_used_pred, TBL_PRED,
   paste(FILTER, "; deciles of local_snp_contribution_score; outcome is",
         "r2_pred_oof joined on vmr_id; negative values retained"))
sd(pairs_aa$summary[, .(pair, rho, lo, hi, n)], STEM, "e", runs_used, TBL(cohort),
   paste(FILTER, "; loci matched across regions by widest genomic overlap"))
sd(pairs_aa$loci, STEM, "e_loci", runs_used, TBL(cohort),
   paste(FILTER, "; the matched loci drawn in the 2-D density, with each one's",
         "within-region percentile rank in both regions"))
sd(dg[, .(region, group_a, group_b, n_donors_a, n_donors_b, n_loci_comparable,
          spearman_score, reliability_ceiling, fraction_of_ceiling,
          donor_group_inference)], STEM, "f", RDG,
   "08_region_donor_generalization results/donor-group-concordance.tsv",
   "all rows")

runs_both <- c(runs_used, arm_all$runs)
TBL_BOTH <- paste(TBL(cohort), "+", TBL(ALL_ARM))
sd(excl_long, S5, "a", runs_used, TBL(cohort),
   "all rows; eligibility as recorded upstream")
sd(reasons, S5, "a_reasons", runs_used, TBL(cohort),
   "local_genetic_control_eligible == FALSE")
sd(elig[, .(n = .N, median = median(pve_cis_joint_unbounded),
            q25 = quantile(pve_cis_joint_unbounded, .25),
            q75 = quantile(pve_cis_joint_unbounded, .75)), by = region],
   S5, "b", runs_used, TBL(cohort),
   paste(FILTER, "; AUDIT ONLY, not interpretable as absolute PVE"))
sd(conc[, .(arm, region, group, variable, label, rho, lo, hi, n)], S5, "c",
   runs_both, TBL_BOTH, paste(FILTER, "; both arms"))
sd(ctx_sum, S5, "d", c(runs_both, vapply(regions, function(r) QC_REFRESH_RUN(cohort, r), ""),
                       vapply(regions, function(r) QC_REFRESH_RUN(ALL_ARM, r), "")),
   paste(TBL_BOTH, "+ 01_vmr_catalog qc/distance_to_nearest_gene.tsv"),
   paste(FILTER, "; both arms; joined on vmr_id; descriptive proportions, no",
         "enrichment test"))
sd(pairs_all$summary[, .(pair, rho, lo, hi, n)], S_ALLCONC, "a", arm_all$runs,
   TBL(ALL_ARM),
   paste(FILTER, "; all donors; loci matched across regions by widest overlap"))
sd(pairs_all$loci, S_ALLCONC, "a_loci", arm_all$runs, TBL(ALL_ARM),
   paste(FILTER, "; all donors; the matched loci drawn in the 2-D density"))

message("[done] Figure 2, Fig. S5 and ", S_ALLCONC, " written to ", fig_dir)

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time(); proc.time()
options(width = 120)
sessioninfo::session_info()
