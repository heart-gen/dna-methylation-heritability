#### 11 / Figure 4: cis-meQTL burden and transcription/splicing coupling ####
##
## Two owning modules: 05_cpg_meqtl_burden (AGENTS.md 7.5) and
## 07_transcription_splicing_coupling (AGENTS.md 7.6).
##
## Panels, in rendered order (Genome Research redesign, 2026-12-10)
##   a  cis-meQTL burden: fraction of tested CpGs with a significant cis meQTL
##      across deciles of relative local genetic influence, with the burden
##      slope per region and the distal-null inflation lambda printed on it
##   b  coupled VMRs across the gradient: the fraction of tested VMRs coupled to
##      a local gene (expression) or splicing event, by decile and region, with
##      n coupled / N printed; it replaces the old coupled-VMR count bars
##   c  two coupled VMRs, one per modality, drawn as donors: covariate-adjusted
##      methylation against adjusted expression or PSI. The per-donor values
##      come from 08a_figure4_coupling_examples.R, which recomputes each pair
##      with Module 07's residualisation and stops unless it reproduces Module
##      07's stored correlation
##   d  the coupling tests: modality x predictor x region
##
## WHAT THIS FIGURE MAY AND MAY NOT SAY
## Module 07's permitted claim is exactly: "genetically regulated VMRs are more
## frequently transcriptionally coupled". AGENTS.md 7.6 forbids the mediation
## reading -- nothing here says methylation mediates a genetic effect on
## expression or splicing, and no axis, label or caption may imply it. Panel c
## shows what one coupled pair looks like; it is a correlation in donors.
## Module 05 is CONVERGENT evidence, not independent replication: the meQTLs
## are mapped in the same donors as the score (AGENTS.md 7.5).
##
## Which coupling tests render is read from Module 07, not typed here. A test
## renders when Module 07 put it in the FDR family (`in_fdr_family`); anything
## else stays in source data with Module 07's own `fdr_exclusion_reason`. That
## is how expression_abc is handled: it falls under the locked min_vmrs_tested
## power floor in every region, so it is outside the family and is not a claim.
## Panel b uses the same modalities. Counts typed into a builder go stale (this
## header once described PSI coupling with a reading Module 07's identifier-join
## repair withdrew), so every count is printed from the tables, and panel b's
## totals are asserted equal to Module 07's own test denominators.
##
## Usage:
##   Rscript 08a_figure4_coupling_examples.R --cohort AA --run-id RUN   (first)
##   Rscript 08_figure4_meqtl_coupling.R --cohort AA --run-id fig-all-YYYYMMDD
##   Rscript 08_figure4_meqtl_coupling.R --cohort AA --run-id smoke \
##       --out-dir /path/to/draft

source(file.path(Sys.getenv("V2_REPO_ROOT", "."), "00_shared", "load.R"))
source(file.path(V2_ROOT, "11_integrated_manuscript_outputs", "_h",
                 "00_figure_theme.R"))

suppressPackageStartupMessages({
    library(patchwork)
    library(scales)
})

opts <- parse_v2_args(require = c("cohort", "run_id"))
cohort  <- opts$cohort
if (cohort != "AA") stop("Figure 4 is an AA figure: Modules 05 and 07 ran in that arm only.")
regions <- load_config("cohorts")$regions

module_root <- file.path(V2_ROOT, "11_integrated_manuscript_outputs")
run_dir  <- if (!is.null(opts$out_dir)) opts$out_dir else
    file.path(module_root, "_m", "runs", opts$run_id)
fig_dir  <- file.path(run_dir, "figures")
data_dir <- file.path(run_dir, "source_data")

SCRIPT <- "11_integrated_manuscript_outputs/_h/08_figure4_meqtl_coupling.R"
STEM   <- "figure4_meqtl_burden_coupling"

## ------------------------------------------------------------- upstream
CMB <- vapply(regions, function(r)
    require_accepted_upstream("05_cpg_meqtl_burden", cohort, r)$run_id, character(1))
TSC <- vapply(regions, function(r)
    require_accepted_upstream("07_transcription_splicing_coupling", cohort, r)$run_id,
    character(1))
LGV <- vapply(regions, function(r)
    require_accepted_upstream("02_local_genetic_variance", cohort, r)$run_id,
    character(1))
cmb_dir <- function(r) file.path(V2_ROOT, "05_cpg_meqtl_burden", "_m", "runs",
                                 CMB[[r]], "results")
tsc_dir <- function(r) file.path(V2_ROOT, "07_transcription_splicing_coupling",
                                 "_m", "runs", TSC[[r]], "results")

by_region <- function(fun) rbindlist(lapply(regions, function(r) {
    d <- fun(r); if (is.null(d) || nrow(d) == 0) return(NULL); d[, region := r][]
}), fill = TRUE)

burden  <- by_region(function(r) fread(file.path(cmb_dir(r), "vmr-meqtl-burden.tsv")))
bmodel  <- by_region(function(r) fread(file.path(cmb_dir(r), "burden-primary-model.tsv")))
bdec    <- by_region(function(r) fread(file.path(cmb_dir(r), "burden-decision.tsv")))
coupling <- by_region(function(r) fread(file.path(tsc_dir(r), "coupling-tests.tsv")))
cdec    <- by_region(function(r) fread(file.path(tsc_dir(r), "coupling-decision.tsv")))
cframe  <- by_region(function(r) fread(file.path(tsc_dir(r), "coupling-model-frame.tsv")))
score   <- by_region(function(r) {
    s <- fread(file.path(V2_ROOT, "02_local_genetic_variance", "_m", "runs", LGV[[r]],
                         "results", "combined",
                         sprintf("local-genetic-control-%s-%s-vmrs.tsv", cohort, r)))
    s[local_genetic_control_eligible == TRUE,
      .(vmr_id, score = local_snp_contribution_score)]
})

## -------------------------------------------------------------- guards
for (nm in c("burden", "bmodel", "coupling", "cframe")) {
    banned <- intersect(c("h2_en_calibrated", "r_squared_cv", "h2_unscaled"),
                        names(get(nm)))
    if (length(banned) > 0) {
        stop("Retired quantity in ", nm, ": ", paste(banned, collapse = ", "),
             ".")
    }
}
if (!all(bdec$decision == "PASS_CPG_MEQTL_BURDEN_QC")) {
    stop("A Module 05 run does not carry PASS_CPG_MEQTL_BURDEN_QC.")
}
## The claim is about coupling FREQUENCY, never mediation. If Module 07 ever
## emits a mediation-flavoured term this figure must stop rather than render it.
if (any(grepl("mediat", names(coupling), ignore.case = TRUE)) ||
    any(grepl("mediat", coupling$modality, ignore.case = TRUE))) {
    stop("Module 07 emitted a mediation term; that claim is not licensed.")
}

for (d in list(burden, bmodel, coupling, cframe, score)) d[, region := as_region(region)]

decile_of <- function(x) cut(x, breaks = seq(0, 1, 0.1), labels = 1:10,
                             include.lowest = TRUE)

## The region key is drawn once, in panel d, and printed text carries the
## region name everywhere else.
INSIDE_KEY <- theme(legend.position = "inside", legend.justification = c(0, 1),
                    legend.key.size = unit(0.32, "cm"),
                    legend.background = element_blank())

## ------------------------------------------------- a. cis-meQTL burden
##
## Deciles of the score, not a threshold (AGENTS.md 7.2). The y axis is the
## fraction of a VMR's TESTED CpGs with a significant cis meQTL, so the
## denominator is the tested universe and is reported with it.
burden[, decile := decile_of(local_snp_contribution_score)]
bd <- burden[!is.na(decile) & n_tested_cpgs > 0,
             .(frac = sum(n_cpgs_with_sig_meqtl) / sum(n_tested_cpgs),
               n_vmrs = .N, n_tested_cpgs = sum(n_tested_cpgs)),
             by = .(region, decile)]

bm <- bmodel[term == "local_snp_contribution_score_z"]
stopifnot(nrow(bm) == length(regions))

## Intervals are DONOR-ROBUST where one exists. The sealed per-region SE is
## VMR-level HC3, which ignores between-VMR correlation within a donor sample
## and is about 3x too narrow; the crossregion Module 05 run refits the same
## model with a donor delete-d plus chromosome jackknife for DLPFC and
## hippocampus and must reproduce the sealed estimates. Caudate has no
## donor-robust SE and keeps its HC3 interval, marked with a dagger, so the two
## kinds are never read as one.
CMB_X <- require_accepted_upstream("05_cpg_meqtl_burden", cohort, "crossregion")$run_id
spr <- fread(file.path(V2_ROOT, "05_cpg_meqtl_burden", "_m", "runs", CMB_X,
                       "results", "slope-per-region.tsv"))
spr[, region := as_region(region)]
bm <- merge(bm, spr[, .(region, est_dr = estimate, se_donor_robust)],
            by = "region", all.x = TRUE)
stopifnot(bm[!is.na(est_dr), all(abs(est_dr - estimate) < 1e-9)])
bm[, interval := fifelse(is.na(se_donor_robust), "HC3 (no donor-robust SE)",
                         "donor-robust")]
bm[, se_plot := fifelse(is.na(se_donor_robust), se, se_donor_robust)]
bm[, `:=`(lo = estimate - 1.96 * se_plot, hi = estimate + 1.96 * se_plot)]

## The slope rides in the empty upper-left of the curve panel; lambda, the QC
## for the meQTL map, in the empty lower-right (the curves saturate by decile
## 8). Both are in region colour and name the region, so the panel needs no key.
bm[, slope_lab := sprintf("%s %.2f [%.2f, %.2f]%s", as.character(region),
                          estimate, lo, hi,
                          fifelse(interval == "donor-robust", "", "\u2020"))]
bm[, lam_lab := sprintf("%s \u03bb = %.3f", as.character(region),
                        genomic_inflation_lambda)]
bm[, ypos := 1.0 - 0.085 * (as.integer(region) - 1)]
bm[, ypos_lam := 0.40 - 0.085 * (as.integer(region) - 1)]
slope_head <- data.table(x = 0.6, y = 1.0 + 0.085,
                         lab = "Log-odds per SD [95% CI]")

pA <- ggplot(bd, aes(as.integer(decile), frac, colour = region)) +
    score_bar() +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1.2) +
    geom_text(data = slope_head, aes(x = x, y = y, label = lab), inherit.aes = FALSE,
              hjust = 0, vjust = 1, size = 2.1, colour = "grey30") +
    geom_text(data = bm, aes(x = 0.6, y = ypos, label = slope_lab),
              hjust = 0, vjust = 1, size = 2.1, show.legend = FALSE) +
    geom_text(data = bm, aes(x = 10.4, y = ypos_lam, label = lam_lab),
              hjust = 1, vjust = 1, size = 2.1, show.legend = FALSE) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_x_continuous(breaks = DECILE_BREAKS) +
    scale_y_continuous(labels = percent_format(accuracy = 1),
                       limits = c(0, 1.1), breaks = seq(0, 1, 0.25)) +
    labs(x = LAB_SCORE_DECILE,
         y = "Tested CpGs with a\nsignificant cis-meQTL",
         caption = "\u2020 VMR-level HC3 interval (no donor-robust SE)") +
    BASE_THEME + DECILE_AXIS_THEME + panel_heading("cis-meQTL burden") + KEY_THEME
legend_note(run_dir, STEM, "a", paste0(
    "Fraction of tested VMR CpGs with a significant cis-meQTL (Storey q <= 0.05 ",
    "within region, +/-500 kb, primary covariate model) per decile of relative ",
    "local genetic influence. Printed: the quasibinomial burden slope per SD of ",
    "relative local genetic influence with 95% intervals. DLPFC and hippocampus ",
    "intervals are donor-robust (donor delete-d plus chromosome jackknife, ", CMB_X,
    "); the caudate interval (dagger) is VMR-level HC3, which ignores between-VMR ",
    "correlation and is narrower than a donor-robust interval would be. The ",
    "DLPFC-hippocampus difference is not significant, so no regional difference ",
    "is claimed. Lambda: genomic inflation of distal cis pairs. Internal meQTL ",
    "mapping is convergent evidence, not independent replication."))

## ------------------------------- the coupling tests Module 07 put in the family
MODALITY_LABELS <- c(expression_nearest_gene = "Expression",
                     psi                     = "Splicing (PSI)")
## The three predictors are on different scales, so each label carries its unit:
## the score is standardised (per SD), the meQTL fraction is a raw proportion
## (0 to 1), and any-meQTL is an indicator. One shared "per SD" axis label, as
## this panel had until 2026-12-10, was wrong for two of the three.
PREDICTOR_LABELS <- c(local_genetic_control = "Relative local genetic\ninfluence (per SD)",
                      meqtl_proportion      = "Fraction of CpGs with\na meQTL (0 to 1)",
                      any_meqtl_support     = "Any meQTL\n(vs none)")

## Module 07's FDR family decides what renders (AGENTS.md 7.6). A family member
## with no label here is a new modality this figure has not been taught to
## draw, which must stop the build rather than silently vanish.
coupling[, in_family := in_fdr_family %in% c(TRUE, "TRUE")]
cp <- coupling[in_family == TRUE]
unlabelled <- setdiff(unique(cp$modality), names(MODALITY_LABELS))
if (length(unlabelled)) {
    stop("Module 07 FDR-family modality with no Figure 4 label: ",
         paste(unlabelled, collapse = ", "))
}
stopifnot(setequal(unique(cp$predictor), names(PREDICTOR_LABELS)))
excluded <- unique(coupling[in_family == FALSE,
                            .(region, modality, n_vmrs_modality, n_coupled,
                              fdr_exclusion_reason)])
fam_size <- unique(coupling[in_family == TRUE, .(region, fdr_family_size)])
mod_factor <- function(m) factor(MODALITY_LABELS[m], levels = unname(MODALITY_LABELS))

## ------------------------------------------ b. coupled VMRs across the gradient
##
## Descriptive: the coupled fraction per decile, from Module 07's own model
## frame (one row per tested VMR and modality, `coupled` = at least one local
## feature at the pair-level FDR). The frame carries only the standardised
## score, so the decile comes from Module 02's score, joined by vmr_id. The
## join must lose nothing, the standardised score must be a monotone image of
## the joined one, and the totals must equal the n and n_coupled of Module 07's
## tests -- so the curves describe exactly the VMRs the tests in d were fitted on.
cf <- cframe[modality %in% unique(cp$modality)]
cf <- merge(cf, score, by = c("region", "vmr_id"), all.x = TRUE)
if (anyNA(cf$score)) {
    stop(sum(is.na(cf$score)), " Module 07 VMRs have no Module 02 score.")
}
mono <- cf[, .(rho = cor(local_snp_contribution_score_z, score, method = "spearman")),
           by = .(region, modality)]
if (any(mono$rho < 1 - 1e-9)) {
    stop("Module 07's standardised score is not a monotone image of Module 02's ",
         "score in: ", paste(mono[rho < 1 - 1e-9, paste(region, modality)],
                             collapse = ", "))
}
cf[, decile := decile_of(score)]
tot <- cf[, .(n = .N, n_coupled = sum(coupled)), by = .(region, modality)]
chk <- merge(tot, unique(cp[, .(region, modality, n_t = n, nc_t = n_coupled)]),
             by = c("region", "modality"))
if (nrow(chk) != nrow(tot) || chk[, any(n != n_t | n_coupled != nc_t)]) {
    stop("Panel b totals differ from Module 07's coupling-test denominators.")
}
cfd <- cf[, .(n = .N, n_coupled = sum(coupled)), by = .(region, modality, decile)]
cfd[, `:=`(frac = n_coupled / n, mod = mod_factor(modality))]
tot[, mod := mod_factor(modality)]
tot[, lab := sprintf("%s %s / %s", as.character(region), label_comma()(n_coupled),
                     label_comma()(n))]
tot[, vj := 1.5 + 1.3 * (as.integer(region) - 1)]

pB <- ggplot(cfd, aes(as.integer(decile), frac, colour = region)) +
    score_bar() +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1.1) +
    geom_text(data = tot, aes(x = 0.6, y = Inf, label = lab, vjust = vj),
              hjust = 0, size = 2.0, show.legend = FALSE) +
    facet_wrap(~ mod, nrow = 1, scales = "free_y") +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_x_continuous(breaks = DECILE_BREAKS) +
    scale_y_continuous(labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0.04, 0.62)),
                       limits = c(0, NA)) +
    labs(x = LAB_SCORE_DECILE, y = "Coupled VMRs\n(fraction of tested)") +
    BASE_THEME + DECILE_AXIS_THEME +
    panel_heading("Coupled VMRs across the gradient") +
    theme(panel.spacing.x = unit(8, "pt"))
legend_note(run_dir, STEM, "b", paste(
    "Fraction of tested VMRs coupled to a gene within 250 kb (expression) or to",
    "a splicing event within 250 kb (PSI) -- at least one local feature at",
    "Benjamini-Hochberg FDR < 0.05 within modality and region -- per decile of",
    "relative local genetic influence. Printed: coupled VMRs / tested VMRs.",
    "Descriptive; the tests are in d. Enhancer-gene (ABC) links are not shown:",
    "they fall below the minimum number of tested VMRs in every region."))

## ---------------------------------------------------- c. two coupled VMRs
##
## Written by 08a_figure4_coupling_examples.R into this run's tables/. 08a
## stops unless each pair reproduces Module 07's stored r, n and df, so a file
## here is a reproduced example; its absence means 08a did not run, and this
## builder stops rather than draw the figure without the panel.
ex_f  <- file.path(run_dir, "tables", "figure4-coupling-examples.tsv")
sel_f <- file.path(run_dir, "tables", "figure4-coupling-examples-selection.tsv")
if (!file.exists(ex_f) || !file.exists(sel_f)) {
    stop("No coupling examples in ", dirname(ex_f), "; run ",
         "08a_figure4_coupling_examples.R for this run first.")
}
ex  <- fread(ex_f)
sel <- fread(sel_f)
stopifnot(setequal(sel$modality, names(MODALITY_LABELS)),
          all(abs(sel$r_recomputed - sel$r) < 1e-8))
ex_region <- unique(sel$region)
stopifnot(length(ex_region) == 1L, ex_region %in% regions)
## The examples must come from the runs this figure reads.
stopifnot(all(sel$source_run_id == paste(LGV[[ex_region]], TSC[[ex_region]], sep = ";")))

EVENT_TYPES <- c(SE = "skipped exon", A3 = "alternative 3' site",
                 A5 = "alternative 5' site", RI = "retained intron",
                 AF = "alternative first exon", AL = "alternative last exon",
                 MX = "mutually exclusive exons")
if (sel[modality == "psi", anyNA(EVENT_TYPES[event_type])]) {
    stop("An example has an unlabelled splicing event type.")
}
## Strips name the gene and the modality only; the event type and coordinates
## are in the legend (a strip at this width holds about 20 characters).
sel[, strip := paste(gene_symbol, fifelse(modality == "psi", "splicing", "expression"))]
sel[, strip := factor(strip, levels = strip[match(names(MODALITY_LABELS), modality)])]
## FDR as m x 10^e with Unicode superscripts, so the label is plain text.
SUP <- c("-" = "\u207b", "0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2",
         "3" = "\u00b3", "4" = "\u2074", "5" = "\u2075", "6" = "\u2076",
         "7" = "\u2077", "8" = "\u2078", "9" = "\u2079")
fmt_fdr <- function(q) {
    if (q >= 0.001) return(sprintf("%.3f", q))
    e <- floor(log10(q))
    sprintf("%.1f \u00d7 10%s", q / 10^e,
            paste(SUP[strsplit(as.character(e), "")[[1]]], collapse = ""))
}
sel[, stat_lab := sprintf("r = %.2f\nFDR = %s", r, vapply(fdr, fmt_fdr, ""))]
ex <- merge(ex, sel[, .(modality, strip)], by = "modality")
ex_lim <- range(c(ex$methylation_resid_z, ex$feature_resid_z)) * 1.05
## Left-aligned at a data position: a negative hjust on a two-line label shifts
## each line by its own width, which indented the second line.
## Headroom above the donors for the label, so it never overprints a point.
ex_ylim <- c(ex_lim[1], ex_lim[2] + 0.2 * diff(ex_lim))
sel[, `:=`(lab_x = ex_lim[1] + 0.03 * diff(ex_lim), lab_y = ex_ylim[2])]

pC <- ggplot(ex, aes(methylation_resid_z, feature_resid_z)) +
    geom_hline(yintercept = 0, colour = PAL_NULL, linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.3) +
    geom_point(size = 0.75, alpha = 0.7, stroke = 0,
               colour = REGION_COLORS[[REGION_LABELS[[ex_region]]]]) +
    ## Least-squares line: on standardised residuals its slope is r.
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.45,
                colour = "grey20") +
    geom_text(data = sel, aes(x = lab_x, y = lab_y, label = stat_lab), hjust = 0,
              vjust = 1, size = 2.2, colour = "grey15", lineheight = 0.95) +
    facet_wrap(~ strip, nrow = 1) +
    scale_x_continuous(breaks = seq(-6, 6, 2)) +
    scale_y_continuous(breaks = seq(-6, 6, 2)) +
    coord_fixed(xlim = ex_lim, ylim = ex_ylim) +
    labs(x = "VMR methylation (adjusted, SD units)",
         y = "Expression or PSI\n(adjusted, SD units)") +
    BASE_THEME + panel_heading("Representative coupled VMRs") +
    theme(panel.spacing.x = unit(6, "pt"))
ex_coord <- function(id) {
    m <- regmatches(id, regexec("^(chr[^:]+):([0-9]+)-([0-9]+)$", id))[[1]]
    stopifnot(length(m) == 4L)
    sprintf("%s:%s\u2013%s", m[2], format(as.numeric(m[3]), big.mark = ","),
            format(as.numeric(m[4]), big.mark = ","))
}
sel[, coord := vapply(vmr_id, ex_coord, "")]
legend_note(run_dir, STEM, "c", paste0(
    "Two ", REGION_LABELS[[ex_region]], " VMRs from the top decile of relative ",
    "local genetic influence, each with its coupled feature: ",
    paste(sprintf("%s with %s (%s; %.1f kb apart; r = %.2f, FDR = %.2g)",
                  sel$coord,
                  fifelse(sel$modality == "psi",
                          paste0(fifelse(grepl("^[aeiou]", EVENT_TYPES[sel$event_type]),
                                         "an ", "a "),
                                 EVENT_TYPES[sel$event_type], " event in ", sel$gene_symbol),
                          paste("the expression of", sel$gene_symbol)),
                  sel$feature_id, sel$distance / 1000, sel$r, sel$fdr), collapse = "; "),
    ". In each modality, the pair with the median FDR among the decile's pairs ",
    "significant at FDR < 0.05 whose gene is protein-coding (",
    sel[modality == "expression_nearest_gene", sprintf("%d of %d", n_candidates, n_significant)],
    " expression and ", sel[modality == "psi", sprintf("%d of %d", n_candidates, n_significant)],
    " splicing pairs). ",
    "Each point is a donor (n = ", sel$n_donors[1], "): methylation and the ",
    "feature after removing the RNA covariates (RIN, mitochondrial mapping rate, ",
    "assigned reads, age, sex, cell proportions), scaled to unit SD; the line is ",
    "the least-squares fit, whose slope is the correlation r. Recomputed for this ",
    "figure and checked against Module 07's stored statistics. A correlation in ",
    "donors, not evidence that methylation regulates the feature."))

## ------------------------------------------------------ d. coupling tests
cp[, `:=`(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se,
          mod = mod_factor(modality),
          pred = factor(PREDICTOR_LABELS[predictor],
                        levels = rev(unname(PREDICTOR_LABELS))))]
cp[, stars := sig_stars(q)]

pD <- ggplot(cp, aes(estimate, pred, colour = region)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi),
               position = position_dodge(width = 0.68), linewidth = 0.42) +
    geom_point(size = 1.4, position = position_dodge(width = 0.68)) +
    geom_text(aes(x = hi, label = stars), position = position_dodge(width = 0.68),
              hjust = -0.25, vjust = 0.75, size = 2.4, show.legend = FALSE) +
    facet_wrap(~ mod, nrow = 1, scales = "free_x") +
    scale_colour_manual(values = REGION_COLORS, name = NULL,
                        guide = guide_legend(reverse = FALSE)) +
    ## Room past the largest upper interval for its stars.
    scale_x_continuous(expand = expansion(mult = c(0.04, 0.16))) +
    labs(x = "Log-odds of coupling", y = NULL, caption = SIG_KEY) +
    BASE_THEME + GRID_Y + KEY_THEME +
    panel_heading("Predictors of coupling") +
    theme(legend.position = "bottom", legend.margin = margin(-4, 0, 0, 0),
          legend.key.size = unit(0.32, "cm"),
          panel.spacing.x = unit(8, "pt"),
          axis.text.y = element_text(size = 7.5, lineheight = 0.9))
legend_note(run_dir, STEM, "d", paste(
    "Log-odds of a VMR being coupled to the expression of a gene within 250 kb",
    "(left) or to a splicing event within 250 kb (right), per SD of relative",
    "local genetic influence, per unit fraction of CpGs with a meQTL, and for",
    "any meQTL support, each in its own logistic model. Error bars: HC3 95%",
    "intervals. Asterisks: Benjamini-Hochberg q within each region's six-test",
    "family."))

## ------------------------------------------------------------------ assemble
## Headed rows are not freed: free() on a nested row moves the right-hand
## panel's tag off its heading under TAG_THEME_HEADED.
row1 <- (pA | pB) + plot_layout(widths = c(1, 1.25))
row2 <- (pC | pD) + plot_layout(widths = c(1.2, 1))
figure <- (row1 / row2) + plot_layout(heights = c(1, 1.05)) +
    fig_tags() & TAG_THEME_HEADED

save_figure(figure, STEM, width = FIG_WIDTH_FULL, height = 6.2, fig_dir = fig_dir)

## ---------------------------------------------------------- source data
runs_used <- c(unname(CMB), CMB_X, unname(TSC), unname(LGV))
sd <- function(dt, nm, tbl, filt) {
    write_source_data(dt, paste0(STEM, "_", nm), runs_used, tbl, SCRIPT,
                      filt, data_dir)
}
sd(bd, "panel_a", "05: results/vmr-meqtl-burden.tsv",
   "n_tested_cpgs > 0; deciles of local_snp_contribution_score; fraction is summed sig CpGs over summed TESTED CpGs")
sd(bm[, .(region, model, term, estimate, se_hc3 = se, se_donor_robust, interval,
          lo, hi, z, p, n_vmrs, dispersion, genomic_inflation_lambda)],
   "panel_a_slopes", paste0("05: results/burden-primary-model.tsv + ", CMB_X,
                     " results/slope-per-region.tsv"),
   paste0("term == 'local_snp_contribution_score_z'; lo/hi = estimate +/- 1.96 x ",
          "donor-robust SE where available, else HC3; convergent evidence, not ",
          "independent replication"))
sd(cfd[, .(region, modality, decile, n, n_coupled, frac)], "panel_b",
   "07: results/coupling-model-frame.tsv + 02: results/combined/local-genetic-control-*-vmrs.tsv",
   paste0("FDR-family modalities only; deciles of local_snp_contribution_score joined ",
          "by vmr_id; totals equal coupling-tests n / n_coupled"))
sd(ex, "panel_c", "this run: tables/figure4-coupling-examples.tsv (08a)",
   "per-donor covariate-residualised values, scaled to unit SD; donors indexed")
sd(sel, "panel_c_selection", "this run: tables/figure4-coupling-examples-selection.tsv (08a)",
   "the selection rule and Module 07's pair statistics, with the recomputed r")
sd(coupling[, .(region, modality, predictor, n, n_coupled, estimate, se, z, p, q,
                in_fdr_family, fdr_exclusion_reason, fdr_family_size, covariates)],
   "panel_d", "07: results/coupling-tests.tsv",
   paste0("all tests; rendered = in_fdr_family. Outside the family and not a claim: ",
          paste(sprintf("%s %s (%d VMRs, %d coupled; %s)", excluded$region,
                        excluded$modality, as.integer(excluded$n_vmrs_modality),
                        as.integer(excluded$n_coupled), excluded$fdr_exclusion_reason),
                collapse = "; "),
          ". FDR family size per region: ",
          paste(sprintf("%s %d", fam_size$region, as.integer(fam_size$fdr_family_size)),
                collapse = ", ")))
sd(cdec, "coupling_decision", "07: results/coupling-decision.tsv",
   "the accepted Module 07 decision row")
sd(bdec, "burden_decision", "05: results/burden-decision.tsv",
   "the accepted Module 05 decision row")

message("[done] Figure 4 written to ", fig_dir)

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time(); proc.time()
options(width = 120)
sessioninfo::session_info()
