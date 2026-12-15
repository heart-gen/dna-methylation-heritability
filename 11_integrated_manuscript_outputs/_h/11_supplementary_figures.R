#### 11 / Supplementary figures: S-LDSC, aging, environmental exposures ####
##
## Three modules whose accepted results are NULL, NOT_SUPPORTED, or exploratory
## and supplement-only. None of them is omitted on that account: a null that
## was prespecified and passed its gate is a result, and AGENTS.md 11 requires
## denominators, exclusions and the exact metric wherever a claim is made --
## including where the claim is "no effect".
##
## Figures written here
##   figureS_partitioned_heritability   Module 06, the accepted cells plus the
##                                      accepted non-gating positive control
##   figureS_aging_axis                 Module 09b; panel a shared with Figure 5a
##   figureS_environmental_axis         Module 10; shared with Figure 5b
##   figureS_schizophrenia_application  Module 09; b, c and e are the trait-level
##                                      panels (c and e moved from Figure 5,
##                                      2026-12-10); d the GWAS ancestry
##                                      sensitivity. Letters as the manuscript's
##                                      hand edit of 2026-12-15
##   figureS_scz_donor_concordance      Module 09; a the locus evidence tiers
##                                      (moved here 2026-12-15), b the WA check
##                                      of the prioritized loci, concordance only
##
## Each is written independently, so one blocked upstream does not stop the
## others.
##
## Usage:
##   Rscript 11_supplementary_figures.R --cohort AA --run-id fig-all-YYYYMMDD
##   Rscript 11_supplementary_figures.R --cohort AA --run-id smoke \
##       --out-dir /path/to/draft

source(file.path(Sys.getenv("V2_REPO_ROOT", "."), "00_shared", "load.R"))
source(file.path(V2_ROOT, "11_integrated_manuscript_outputs", "_h",
                 "00_figure_theme.R"))
source(file.path(V2_ROOT, "11_integrated_manuscript_outputs", "_h",
                 "00_nongenetic_panels.R"))
source(file.path(V2_ROOT, "11_integrated_manuscript_outputs", "_h",
                 "00_coupling_examples.R"))

suppressPackageStartupMessages({
    library(patchwork)
    library(scales)
})

opts <- parse_v2_args(require = c("cohort", "run_id"))
cohort  <- opts$cohort
regions <- load_config("cohorts")$regions

module_root <- file.path(V2_ROOT, "11_integrated_manuscript_outputs")
run_dir  <- if (!is.null(opts$out_dir)) opts$out_dir else
    file.path(module_root, "_m", "runs", opts$run_id)
fig_dir  <- file.path(run_dir, "figures")
data_dir <- file.path(run_dir, "source_data")

SCRIPT <- "11_integrated_manuscript_outputs/_h/11_supplementary_figures.R"
arm <- if (cohort == "AA") "" else paste0("_", cohort)

by_region <- function(fun) rbindlist(lapply(regions, function(r) {
    d <- fun(r); if (is.null(d) || nrow(d) == 0) return(NULL); d[, region := r][]
}), fill = TRUE)

## ===================================================== S-LDSC (Module 06)
##
## The accepted result is a NULL under the two-annotation model: tau of
## LOCAL_SNP_CONTRIBUTION_Z is estimated
## CONDITIONAL on VMR_TESTED, so it is the within-VMR gradient, and no trait
## reaches q < 0.05 in any cell.
##
## What is plotted is that tau, as a z-score. Until 2026-10-03 this panel
## plotted `enrichment`, which for a signed continuous annotation is a ratio
## over a signed sum and not a share of heritability; Module 06 marks exactly
## those rows enrichment_interpretable = FALSE. The guard below stops the build
## if an uninterpretable enrichment would be drawn.
##
## Module 06's writing rule: "no detectable enrichment, and enrichment of the
## magnitude seen for neuronal CG-DMRs is excluded", never "no enrichment".
## Panel b is the positive control that licenses the second half: the accepted
## non-gating run that puts published neuronal CG-DMRs through the same
## pipeline beside each region's VMR membership refitted alone. Until it was
## accepted (2026-10-08) the caption said there was no positive control.
SLDSC <- vapply(regions, function(r)
    require_accepted_upstream("06_partitioned_heritability", cohort, r)$run_id,
    character(1))
sldsc_dir <- function(r) file.path(V2_ROOT, "06_partitioned_heritability",
                                   "_m", "runs", SLDSC[[r]], "results")

met <- by_region(function(r) fread(file.path(sldsc_dir(r), "sldsc-metrics.tsv")))
dec <- by_region(function(r) fread(file.path(sldsc_dir(r), "partitioned-h2-decision.tsv")))

if (!all(dec$tau_conditional_on_vmr_membership %in% c(TRUE, "TRUE"))) {
    stop("A Module 06 cell is not the two-annotation model; its tau is not the ",
         "within-VMR gradient this panel describes.")
}
supports <- grep("supports", names(dec), value = TRUE)
if (length(supports) == 1 && any(dec[[supports]] %in% c(TRUE, "TRUE"))) {
    stop("A Module 06 cell now supports brain enrichment; this supplement is ",
         "written as a null. Re-read the accepted decision.")
}
met <- met[is_primary_hypothesis %in% c(TRUE, "TRUE")]
if (any(met$enrichment_interpretable %in% c(TRUE, "TRUE"))) {
    stop("A primary-hypothesis S-LDSC row is now marked enrichment-interpretable; ",
         "re-decide what this panel should show.")
}
met[, region := as_region(region)]
met[, class := factor(fifelse(trait_class == "brain", "Brain", "Non-brain control"),
                      levels = c("Brain", "Non-brain control"))]
## The facet already says "Non-brain control"; the label suffix repeating it
## pushed the panel to a sliver.
met[, trait_label := sub("\\s*--\\s*non-brain negative control$", "", trait_label)]
ord <- met[, .(m = mean(tau_z)), by = trait_label][order(-m)]
met[, trait_label := factor(trait_label, levels = ord$trait_label)]
n_traits <- uniqueN(met$trait_label)

## Brain and control traits are counted apart. A control reaching q < 0.05
## (CAD in one cell) is a reason a brain hit could not be called brain-specific,
## not evidence of brain enrichment, so one pooled count would misread it.
n_sig_brain <- met[class == "Brain", sum(tau_q < 0.05, na.rm = TRUE)]
n_brain     <- met[class == "Brain", .N]
n_sig_ctrl  <- met[class != "Brain", sum(tau_q < 0.05, na.rm = TRUE)]
n_ctrl      <- met[class != "Brain", .N]

## One legend for both panels. Panel a's regions are the VMR series of panel b,
## so both map the same five series through identical scales; panel a draws no
## key and patchwork collects panel b's above the whole figure. Two legends of
## different heights pushed panel b's axis out of line with panel a's.
SERIES <- c(cg_reg = "NeuN+ CG-DMRs, between regions",
            cg_pn  = "NeuN+ vs NeuN\u2212 CG-DMRs",
            setNames(paste0("VMRs, ", REGION_LABELS), paste0("vmr_", names(REGION_LABELS))))
SERIES_COLORS <- setNames(c(PAL_CHARCOAL, "grey55", unname(REGION_COLORS)), unname(SERIES))
SERIES_SHAPES <- setNames(c(17, 15, 16, 16, 16), unname(SERIES))
series_scales <- list(
    scale_colour_manual(values = SERIES_COLORS, limits = unname(SERIES), name = NULL),
    scale_shape_manual(values = SERIES_SHAPES, limits = unname(SERIES), name = NULL),
    ## Column-major, so the two CG-DMR keys share a column and the long labels
    ## never sit side by side; row-major ran the key off the right edge.
    guides(colour = guide_legend(nrow = 2, byrow = FALSE),
           shape = guide_legend(nrow = 2, byrow = FALSE)))
met[, series := factor(SERIES[paste0("vmr_", names(REGION_LABELS)[as.integer(region)])],
                       levels = unname(SERIES))]

pS1a <- ggplot(met, aes(tau_z, trait_label, colour = series, shape = series)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_vline(xintercept = c(-1.96, 1.96), colour = PAL_NULL, linewidth = 0.3,
               linetype = 2) +
    geom_point(size = 1.6, position = position_dodge(width = 0.6)) +
    facet_grid(class ~ ., scales = "free_y", space = "free_y") +
    series_scales + guides(colour = "none", shape = "none") +
    labs(x = "\u03c4 z, score | VMR membership", y = NULL) +
    BASE_THEME + NO_TITLES + GRID_Y +
    theme(strip.text.y = element_blank())

## ---------------------------------- b. positive control (non-gating, accepted)
##
## Resolved from the README's non-gating subsection, never from a run-ID
## template, and checked against panel a: the benchmark must have read exactly
## the cells drawn there, or its VMR rows describe a different annotation (the
## 2026-10-07 run read the liftover-inflated 2026-09-25 cells).
ext_acc <- read_accepted_nongating_runs("06_partitioned_heritability")
want_cohort <- cohort
ext_acc <- ext_acc[section == "Accepted non-gating positive control" &
                   cohort == want_cohort]
if (nrow(ext_acc) != 1L) {
    stop("Expected one accepted Module 06 positive-control run for ", cohort,
         ", found ", nrow(ext_acc), ".")
}
EXT <- ext_acc$run_id
ext_run <- file.path(V2_ROOT, "06_partitioned_heritability", "_m", "runs", EXT)
ext_man <- fread(file.path(ext_run, "manifest.tsv"), header = TRUE)
ext_mf  <- setNames(as.character(ext_man$value), ext_man$field)
if (!identical(ext_mf[["gating"]], "FALSE")) {
    stop(EXT, " does not carry gating = FALSE; this panel is drawn as non-gating.")
}
ext_up <- vapply(regions, function(r)
    ext_mf[[paste0("upstream_partitioned_heritability_", r)]], character(1))
if (!identical(unname(ext_up), unname(SLDSC))) {
    stop(EXT, " read ", paste(ext_up, collapse = ", "), " but panel a draws ",
         paste(SLDSC, collapse = ", "), ". Rerun the benchmark on the accepted cells.")
}

ext <- fread(file.path(ext_run, "results", "external-annotation-metrics.tsv"))
ext <- ext[role %in% c("positive_control_primary", "positive_control_secondary",
                       "vmr_membership_standalone")]
if (nrow(ext) != 5L * n_traits) {
    stop(EXT, ": expected ", 5L * n_traits, " annotation x trait rows, found ",
         nrow(ext), ".")
}
ext[, region := fifelse(role == "vmr_membership_standalone",
                        tolower(sub("^VMR_TESTED_", "", annotation)), NA_character_)]
ext[, series := factor(SERIES[fcase(role == "positive_control_primary", "cg_reg",
                                    role == "positive_control_secondary", "cg_pn",
                                    default = paste0("vmr_", region))],
                       levels = unname(SERIES))]
if (anyNA(ext$series)) stop(EXT, ": an annotation has no panel b series label.")
ext[, class := factor(fifelse(trait_class == "brain", "Brain", "Non-brain control"),
                      levels = levels(met$class))]
ext[, trait_label := sub("\\s*--\\s*non-brain negative control$", "", trait_label)]
if (!setequal(unique(ext$trait_label), levels(met$trait_label))) {
    stop(EXT, ": trait labels differ from panel a's.")
}
ext[, trait_label := factor(trait_label, levels = levels(met$trait_label))]


pS1b <- ggplot(ext, aes(tau_z, trait_label, colour = series, shape = series)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_vline(xintercept = c(-1.96, 1.96), colour = PAL_NULL, linewidth = 0.3,
               linetype = 2) +
    geom_point(size = 1.5, position = position_dodge(width = 0.75)) +
    facet_grid(class ~ ., scales = "free_y", space = "free_y",
               labeller = as_labeller(c(Brain = "Brain",
                                        `Non-brain control` = "Non-brain\ncontrol"))) +
    series_scales +
    labs(x = "\u03c4 z, annotation alone", y = NULL) +
    BASE_THEME + NO_TITLES + GRID_Y +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          strip.text.y = element_text(angle = -90, face = "bold", size = 7.5,
                                      lineheight = 0.9))

## The magnitude sentence is computed, and worded from the comparison it makes:
## the CG-DMR schizophrenia enrichment against each VMR row's upper 95% bound.
cg  <- ext[role == "positive_control_primary" & trait == "scz"]
vmr <- ext[role == "vmr_membership_standalone" & trait == "scz"][order(series)]
vmr[, ub := enrichment + 1.96 * enrichment_se]
smaller <- cg$prop_snps < min(ext[role == "vmr_membership_standalone", prop_snps])
excluded <- all(vmr$ub < cg$enrichment)
cap_b <- paste0(
    "b, the accepted non-gating positive control: each annotation enters alone on ",
    "the same baseline model, LD scores and GWAS files. Neuronal CG-DMRs between ",
    "regions cover ", signif(100 * cg$prop_snps, 2), "% of common SNPs",
    if (smaller) ", fewer than any VMR annotation," else ",",
    " and show ", signif(cg$enrichment, 3), "-fold schizophrenia enrichment (q ",
    signif(cg$q_bh_within_annotation, 2), "). VMR upper 95% bounds: ",
    paste(sprintf("%.1f", vmr$ub), collapse = " / "), " (",
    paste(REGION_LABELS, collapse = " / "), "), so enrichment of that magnitude is ",
    if (excluded) "excluded." else "NOT excluded.",
    " q is BH across traits within an annotation, descriptive only.")

S1 <- paste0("figureS_partitioned_heritability", arm)
legend_note(run_dir, S1, "a", paste0(
    "Prespecified ", n_traits, "-trait family, EUR LD scores, two-annotation model ",
    "(tau of the score conditional on VMR membership). ", n_sig_brain, " of ",
    n_brain, " brain-trait and ", n_sig_ctrl, " of ", n_ctrl, " non-brain control ",
    "tests reach q < 0.05. Dashed lines, |z| = 1.96 (nominal)."))
legend_note(run_dir, S1, "b", sub("^b, ", "", cap_b))

save_figure((pS1a | pS1b) + plot_layout(widths = c(1, 1), guides = "collect") +
                fig_tags(caption = "Dashed lines: |z| = 1.96",
                         theme = theme(plot.caption = element_text(
                             size = 6.5, hjust = 0, colour = "grey35"),
                             plot.caption.position = "plot")) & TAG_THEME &
                theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0),
                      legend.text = element_text(size = 7.5),
                      legend.key.width = grid::unit(8, "pt"),
                      legend.justification = "center"),
            S1, width = FIG_WIDTH_FULL, height = 4.6, fig_dir = fig_dir)
write_source_data(met[, .(region, trait_label, trait_class, annotation_name,
                          annotation_role, is_primary_hypothesis,
                          enrichment_interpretable, tau, tau_se, tau_z, tau_p,
                          tau_q, in_fdr_family, n_tests_in_family, total_h2,
                          total_h2_se, lambda_gc, intercept, ld_reference_arm)],
                  paste0(S1, "_panel_a"), unname(SLDSC),
                  "results/sldsc-metrics.tsv", SCRIPT,
                  paste0("is_primary_hypothesis (LOCAL_SNP_CONTRIBUTION_Z, tau conditional on VMR_TESTED); ",
                         n_sig_brain, " of ", n_brain, " brain and ", n_sig_ctrl, " of ",
                         n_ctrl, " control tests q < 0.05; enrichment omitted because ",
                         "enrichment_interpretable = FALSE"),
                  data_dir)
write_source_data(ext[, .(series, annotation, role, region, trait, trait_label,
                          trait_class, prop_snps, prop_h2, prop_h2_se, enrichment,
                          enrichment_se, enrichment_p,
                          enrichment_upper95 = enrichment + 1.96 * enrichment_se,
                          tau, tau_se, tau_z, tau_p_two_sided, tau_star, tau_star_se,
                          q_bh_within_annotation, total_h2, total_h2_se,
                          ld_reference_arm, gating)],
                  paste0(S1, "_panel_b"), EXT,
                  "results/external-annotation-metrics.tsv", SCRIPT,
                  paste0("roles positive_control_primary, positive_control_secondary, ",
                         "vmr_membership_standalone; gating = FALSE; accepted under ",
                         "'Accepted non-gating positive control'"),
                  data_dir)

## ===================================================== Aging (Module 09b)
##
## The design constraint, which does not depend on the result: a gating arm
## that removes the gradient is the whole reading of this module, so the
## sensitivity arms get a PANEL rather than a footnote, and the figure must
## not be readable as a clean aging result whatever the arms do.
##
## The primary-gradient panel is shared with Figure 5a (00_nongenetic_panels.R),
## which also carries the loader, its guards and the verdict tokens that used
## to sit inline here. Panel b, the gating sensitivities, is this figure's own.
age <- load_aging(cohort, regions)
AGE <- age$runs; per <- age$per; gat <- age$gat; qrt <- age$qrt
XR_TOKEN <- age$token

age_primary <- panel_aging_primary(per)
pA1 <- age_primary$plot
S2 <- paste0("figureS_aging_axis", arm)
## Decision tokens are humanized for the legend; the raw tokens stay in the
## source data, where a reader checks them.
humanize <- function(x) gsub("_", " ", tolower(x), fixed = TRUE)
legend_note(run_dir, S2, "a", age_primary$note)

## The arm that removes the gradient gets the same visual weight as the primary.
MEMBER_LABELS <- c(controls_only = "Controls only",
                   cell_music = "MuSiC cell PCs",
                   cell_scmd = "scMD cell PCs",
                   cell_composition_r2 = "VMR composition sensitivity")
gat[, mlab := factor(MEMBER_LABELS[member], levels = rev(unname(MEMBER_LABELS)))]
gat <- gat[!is.na(mlab)]

## A member that was never FITTED is not a null, and ggplot dropping it with
## "Removed 2 rows containing missing values" leaves a reader unable to tell
## the two apart. scMD PCs are fitted only where the DNAm integration gate
## passes, which is caudate alone (AGENTS.md 7.9), so the other two cells are
## named in the caption rather than silently vanishing.
not_fitted <- gat[!(fitted %in% c(TRUE, "TRUE"))]
## Module 09b's scMD-gate correction adds a `reason` column, so the reason can
## be quoted from the run instead of assumed. Before it lands there is no such
## column and the note simply says the arm was not fitted -- which is the point:
## the caption never asserts why on the run's behalf.
nf_reason <- if ("reason" %in% names(not_fitted))
    as.character(not_fitted$reason) else rep(NA_character_, nrow(not_fitted))
nf_note <- if (nrow(not_fitted) == 0) "" else paste0(
    "Not fitted, so not shown: ",
    paste(sprintf("%s in %s%s", MEMBER_LABELS[not_fitted$member],
                  as.character(not_fitted$region),
                  ifelse(is.na(nf_reason) | !nzchar(nf_reason), "",
                         paste0(" (", humanize(nf_reason), ")"))),
          collapse = "; "), ".")
gat_fit <- gat[fitted %in% c(TRUE, "TRUE")]

## ------------------------------------------- panel b caption, derived not typed
##
## Every quantity below comes out of the tables already loaded. "Every region"
## is a claim about a denominator, so the denominator is counted; which regions
## are supported is read from `region_supported`; the token is read from the
## stage-05 decision row. Nothing here changes if the verdict changes -- only
## what it prints.
failing <- gat_fit[!(survives %in% c(TRUE, "TRUE"))]
fail_note <- if (nrow(failing) == 0) {
    "No fitted gating arm removes the gradient."
} else {
    tab <- merge(failing[, .(n_fail = .N), by = member],
                 gat_fit[, .(n_fitted = .N), by = member], by = "member")
    paste0("Gradient removed by: ",
           paste(sprintf("%s (%d of %d regions fitted)",
                         MEMBER_LABELS[tab$member], tab$n_fail, tab$n_fitted),
                 collapse = "; "), ".")
}
supported <- per[region_supported %in% c(TRUE, "TRUE"), as.character(region)]
support_note <- if (length(supported) == 0)
    "No region's reading is supported." else
    paste0("Supported in: ", paste(sort(supported), collapse = ", "), ".")
## No interpretive sentence is attached to a failing arm. The one that used to
## be here -- "the age-responsive low-control VMRs are the arm-sensitive ones"
## -- is the composition qualifier the 2026-10-01 reacceptance retired: it was
## true only of the scMD-derived cell_composition_r2 arm, which Module 04's
## 2026-09-25 reacceptance replaced with a MuSiC-derived one.
## A derived caption has no fixed length, so it is wrapped to the panel rather
## than hand-broken. The hard-coded one could carry its own newlines because
## nobody expected it to change.
CAP_B <- paste(c(paste0("Gating sensitivities under strict conjunction; cross ",
                        "marks an arm that removes the gradient. Cross-region ",
                        "reading: ", humanize(XR_TOKEN), ". ", support_note),
                 fail_note, nf_note)[nzchar(c("x", fail_note, nf_note))],
               collapse = " ")
legend_note(run_dir, S2, "b", CAP_B)

pA2 <- ggplot(gat_fit, aes(estimate, mlab, colour = region,
                           shape = survives)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_point(size = 1.7, position = position_dodge(width = 0.66)) +
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 4),
                       labels = c(`TRUE` = "survives", `FALSE` = "fails"),
                       name = NULL) +
    labs(x = "Gating-sensitivity estimate", y = NULL) +
    BASE_THEME + NO_TITLES + GRID_Y +
    theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0),
          legend.text = element_text(size = 7),
          legend.key.width = grid::unit(8, "pt"))

save_figure((pA1 / pA2) + plot_layout(heights = c(0.8, 1)) + fig_tags() & TAG_THEME,
            S2, width = FIG_WIDTH_THREEQ, height = 6.0, fig_dir = fig_dir)
write_source_data(per, paste0(S2, "_panel_a"), unname(AGE),
                  "_m/combined/aging-per-region-{cohort}.tsv", SCRIPT,
                  "accepted per-region rows; cross-sectional design; causal interpretation not allowed",
                  data_dir)
## `row_filter` describes the rows, not the result. The verdict the old string
## asserted -- which arm fails where -- is carried as DATA here: `fitted` and
## `survives` per member per region, plus the region reading and the stage-05
## token the caption prints. A reader checking the caption against the table
## finds the same values, because the caption is built from them.
gat_sd <- merge(gat,
                per[, .(region, region_reading, region_supported)],
                by = "region", all.x = TRUE)
gat_sd[, `:=`(cross_region_token = XR_TOKEN, legend_note = CAP_B)]
write_source_data(gat_sd, paste0(S2, "_panel_b"), unname(AGE),
                  "results/gating-sensitivities.tsv + _m/combined/aging-cross-region-decision-{cohort}.tsv",
                  SCRIPT,
                  "all gating members under strict conjunction; not-fitted members retained and flagged, never dropped",
                  data_dir)
write_source_data(qrt, paste0(S2, "_quartiles"), unname(AGE),
                  "results/axis-quartile-summary.tsv", SCRIPT,
                  "secondary quartile contrast; the continuous model is primary",
                  data_dir)

## =============================================== Environmental (Module 10)
##
## Exploratory and gated on acceptance (AGENTS.md 6). If the acceptance rows
## are not in the Module 10 README this block is SKIPPED with a message rather
## than failing the run -- the other supplements do not depend on it. The
## panel is shared with Figure 5b (00_nongenetic_panels.R), which carries the
## loader, its guards and the derived caption.
env <- load_environmental(cohort, regions, run_dir, skip_if_unaccepted = TRUE)

if (env$ok) {
    ## One column per region (00_nongenetic_panels.R); Figure 5b keeps the
    ## dodged layout. At 140 mm the four rows read without the empty space the
    ## dodged panel left at full width.
    pE <- panel_environmental_by_region(env$eax, env$rel, env$LIM)
    S3 <- paste0("figureS_environmental_axis", arm)
    legend_note(run_dir, S3, "a", paste(
        env$cap,
        "A cell reading \"mean \u2264 0, no ratio\" marks a family whose mean",
        "exposure-explained variance is not positive in that region, so no",
        "ratio-scale gradient exists; an arrow marks an interval that continues",
        "past the axis."))
    save_figure(pE, S3, width = FIG_WIDTH_THREEQ, height = 2.7, fig_dir = fig_dir)
    write_source_data(env$eax, paste0(S3, "_panel_a"),
                      env$runs,
                      "_m/combined/environmental-axis-per-region-{cohort}.tsv",
                      SCRIPT,
                      "all stage B families; the rendered panel shows ratio-scale families only, because a `raw` family has mean(omega) <= 0 and no ratio exists",
                      data_dir)
    write_source_data(env$ever, paste0(S3, "_stage_a"),
                      env$runs,
                      "_m/combined/environmental-vmr-associations-fdr-{cohort}.tsv",
                      SCRIPT,
                      paste0("stage A FDR-surviving VMR x exposure pairs (",
                             paste(sprintf("%d %s", as.integer(table(factor(env$ever$region, levels = regions))),
                                           regions), collapse = " / "), ")"),
                      data_dir)
}

## ================================= GREML simulation benchmark (Module 02b)
##
## Recovery of ABSOLUTE local h2 by GCTA-GREML on SIMULATED phenotypes: arm 2
## on real AA cis-window genotypes at each region's design n, arm 1 the v1
## AR(1) design (out of regime). No observed methylation locus is estimated, so
## nothing here is a PVE for any VMR (AGENTS.md 3, 7.2). The panel shows what
## the ordering-vs-level distinction looks like for an estimator that is not
## the elastic net Module 02 retired.
##
## A production build requires the accepted 02b runs. A draft build
## (--out-dir) may read the -UNACCEPTED collation instead, and says so on the
## panel; it never reaches a sealed run that way.
GREML_MODULE <- "02b_greml_simulation_benchmark"
gcfg <- load_config("greml_benchmark")
greml_cells <- rbind(data.table(cohort = gcfg$arm1$run_cohort, region = gcfg$arm1$run_region),
                     data.table(cohort = gcfg$arm2$cohort, region = unlist(gcfg$arm2$regions)))
greml_ok <- all(vapply(seq_len(nrow(greml_cells)), function(i) !is.null(tryCatch(
    require_accepted_upstream(GREML_MODULE, greml_cells$cohort[i], greml_cells$region[i]),
    error = function(e) NULL)), logical(1)))
gcomb <- file.path(V2_ROOT, GREML_MODULE, "_m", "combined")
gsuffix <- if (greml_ok) "" else "-UNACCEPTED"
if (!greml_ok && is.null(opts$out_dir)) {
    stop("02b_greml_simulation_benchmark has no accepted run for every cell; ",
         "the GREML supplement cannot enter a sealed figure run.")
}
gm_f <- file.path(gcomb, paste0("greml-benchmark-recovery-metrics", gsuffix, ".tsv"))
if (file.exists(gm_f)) {
    gm <- fread(gm_f)
    gsp <- fread(file.path(gcomb, paste0("greml-benchmark-spearman", gsuffix, ".tsv")))
    stopifnot(all(gm$simulated_phenotypes_only %in% c(TRUE, "TRUE")),
              all(gm$absolute_pve_interpretation_allowed_for_observed_loci %in% c(FALSE, "FALSE")))
    PRIMARY_REML <- unique(gm[reml_role == "primary", reml_mode])
    stopifnot(length(PRIMARY_REML) == 1L)
    a2 <- gm[cell_type == "region_design_n" & reml_mode == PRIMARY_REML]
    a1 <- gm[cell_type == "simulated_n"]
    a2[, region := as_region(cell)]
    draft_note <- if (greml_ok) "" else "DRAFT: built from UNACCEPTED 02b runs. "
    ## Readable labels: facets and modes were rendered as code identifiers.
    cap1 <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))
    a2[, architecture := cap1(gsub("_", " ", architecture))]
    REML_LABELS <- c(constrained_ai = "Constrained (AI-REML)",
                     unconstrained_fisher = "Unconstrained (Fisher scoring)")
    H2_SIM <- expression("Simulated local"~italic(h)^2)

    pG1 <- ggplot(a2, aes(h2_nominal, mean_estimate, colour = region)) +
        geom_abline(slope = 1, intercept = 0, colour = PAL_NULL, linewidth = 0.35) +
        geom_line(linewidth = 0.45) + geom_point(size = 1.1) +
        facet_wrap(~ architecture, nrow = 1) +
        scale_colour_manual(values = REGION_COLORS, name = NULL) +
        labs(x = H2_SIM, y = "Mean REML estimate") +
        BASE_THEME + NO_TITLES + GRID_Y +
        theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
    pG2 <- ggplot(a2, aes(h2_nominal, coverage95, colour = region)) +
        geom_hline(yintercept = 0.95, colour = PAL_NULL, linewidth = 0.35, linetype = 2) +
        geom_line(linewidth = 0.45) + geom_point(size = 1.1) +
        facet_wrap(~ architecture, nrow = 1) +
        scale_colour_manual(values = REGION_COLORS, guide = "none") +
        scale_y_continuous(labels = percent_format(accuracy = 1)) +
        labs(x = H2_SIM, y = "95% CI coverage") +
        BASE_THEME + NO_TITLES + GRID_Y
    pG3 <- if (nrow(a1)) ggplot(a1, aes(as.numeric(cell), bias, colour = reml_mode)) +
        geom_hline(yintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
        geom_line(linewidth = 0.45) + geom_point(size = 1.1) +
        scale_x_log10() +
        scale_colour_manual(values = c(constrained_ai = PAL_CHARCOAL,
                                       unconstrained_fisher = PAL_ALT),
                            labels = REML_LABELS, name = NULL) +
        labs(x = "Simulated sample size (log scale)", y = "Mean bias") +
        BASE_THEME + NO_TITLES + GRID_Y +
        theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
    else NULL
    SG <- paste0("figureS_greml_benchmark", arm)
    legend_note(run_dir, SG, "a-b", paste0(
        "Simulated phenotypes only; no observed locus is estimated. Real AA ",
        "cis-window genotypes at each region's design n; primary REML mode ",
        REML_LABELS[[PRIMARY_REML]], ". Panel b, coverage of the 95% interval."))
    if (!is.null(pG3)) legend_note(run_dir, SG, "c", paste(
        "The v1 AR(1) design, out of regime for real cis-windows; it does not",
        "transfer to the cohort."))
    ## A draft build keeps one visible line saying so; a sealed run never has it.
    if (nzchar(draft_note)) {
        cap_theme <- theme(plot.caption = element_text(size = 6.5, hjust = 0,
                                                       colour = "grey35"))
        if (is.null(pG3)) pG2 <- pG2 + labs(caption = draft_note) + cap_theme
        else pG3 <- pG3 + labs(caption = draft_note) + cap_theme
    }
    gfig <- if (is.null(pG3)) (pG1 / pG2) else (pG1 / pG2 / pG3)
    save_figure(gfig + fig_tags() & TAG_THEME, SG, width = FIG_WIDTH_FULL,
                height = if (is.null(pG3)) 5.0 else 7.4, fig_dir = fig_dir)
    gruns <- unique(gm$source_run_id)
    write_source_data(a2, paste0(SG, "_panel_a"), gruns,
                      paste0("_m/combined/greml-benchmark-recovery-metrics", gsuffix, ".tsv"),
                      SCRIPT, paste0("arm 2 (observed_AA_cis), reml_mode == ", PRIMARY_REML,
                                     "; mean estimate vs simulated h2"), data_dir)
    write_source_data(a2, paste0(SG, "_panel_b"), gruns,
                      paste0("_m/combined/greml-benchmark-recovery-metrics", gsuffix, ".tsv"),
                      SCRIPT, paste0("arm 2, reml_mode == ", PRIMARY_REML,
                                     "; 95% CI coverage of the realized simulated h2"), data_dir)
    if (nrow(a1)) write_source_data(a1, paste0(SG, "_panel_c"), gruns,
                      paste0("_m/combined/greml-benchmark-recovery-metrics", gsuffix, ".tsv"),
                      SCRIPT, "arm 1 (ar1_out_of_regime), both REML modes; out of regime", data_dir)
    write_source_data(gsp, paste0(SG, "_spearman"), gruns,
                      paste0("_m/combined/greml-benchmark-spearman", gsuffix, ".tsv"),
                      SCRIPT, "Spearman(truth, estimate) with cluster-bootstrap CI, every cell and mode",
                      data_dir)
} else {
    message("[skip] figureS_greml_benchmark: no ", basename(gm_f))
}

## ============================== Conventional cis-GREML sensitivity (Module 02c)
##
## One cis-window GRM per VMR, GCTA unconstrained (FUSION's formulation), fitted
## to the REAL phenotypes with Module 02's window, SNP QC and covariates. It
## asks whether a conventional estimator supports the existence and ORDERING of
## local genetic control that the Module 02 score reports. Same donors, SNPs and
## phenotypes as Module 02, so agreement is between estimators on shared data,
## not replication. No per-VMR h2 is reportable and no VMR is classified by
## GREML significance (config/cis_greml_sensitivity.yml: interpretation).
## Regions sit on their own axes; no level is compared across them.
##
## Same acceptance rule as 02b: production requires accepted runs; a draft
## build may read the -UNACCEPTED collation and says so on the panel.
CGS_MODULE <- "02c_cis_greml_sensitivity"
ccfg <- load_config("cis_greml_sensitivity")
cgs_ok <- all(vapply(unlist(ccfg$regions), function(r) !is.null(tryCatch(
    require_accepted_upstream(CGS_MODULE, ccfg$cohort, r), error = function(e) NULL)),
    logical(1)))
if (!cgs_ok && is.null(opts$out_dir)) {
    stop("02c_cis_greml_sensitivity has no accepted run for every region; ",
         "the cis-GREML supplement cannot enter a sealed figure run.")
}
csuffix <- paste0("-", ccfg$cohort, if (cgs_ok) "" else "-UNACCEPTED")
ccomb <- file.path(V2_ROOT, CGS_MODULE, "_m", "combined")
cgs_f <- function(stem) file.path(ccomb, paste0("cis-greml-", stem, csuffix, ".tsv"))
if (cohort == ccfg$cohort && file.exists(cgs_f("existence"))) {
    cex <- fread(cgs_f("existence")); cod <- fread(cgs_f("ordering"))
    cpf <- fread(cgs_f("decile-profile")); csl <- fread(cgs_f("convergence-by-decile"))
    for (d in list(cex, cod, cpf, csl)) stopifnot(
        all(d$per_vmr_absolute_h2_reportable %in% c(FALSE, "FALSE")),
        all(d$greml_significance_class_allowed %in% c(FALSE, "FALSE")),
        all(d$replaces_module_02_score %in% c(FALSE, "FALSE")))
    CGS_PRIMARY <- unique(cex[reml_role == "primary", reml_mode])
    stopifnot(length(CGS_PRIMARY) == 1L)
    score_col <- ccfg$summaries$score_column
    for (d in list(cex, cod, cpf, csl)) d[, region := as_region(region)]
    ## Readable names: these rendered as code identifiers.
    ESTIMATOR_LABELS <- c(fusion_unconstrained = "REML, FUSION",
                          fisher_unconstrained = "REML, Fisher scoring",
                          he_h2 = "HE-regression h\u00b2", bslmm_pve = "BSLMM PVE")
    est_lab <- function(m) ifelse(m %in% names(ESTIMATOR_LABELS),
                                  ESTIMATOR_LABELS[m], gsub("_", " ", m))
    mode_lab <- function(m) ifelse(m == CGS_PRIMARY, paste0(est_lab(m), " (primary)"),
                                   paste0(est_lab(m), " (sensitivity)"))
    for (d in list(cpf, csl, cod)) d[, mode := mode_lab(reml_mode)]
    MODE_COLORS <- setNames(c(PAL_CHARCOAL, PAL_ALT), mode_lab(c(CGS_PRIMARY,
                                setdiff(unique(cex$reml_mode), CGS_PRIMARY))))
    cdraft <- if (cgs_ok) "" else "DRAFT: built from UNACCEPTED 02c runs. "

    pC1 <- ggplot(cpf, aes(score_decile, estimate, colour = mode)) +
        geom_hline(yintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
        geom_pointrange(aes(ymin = ci_low, ymax = ci_high), size = 0.15, linewidth = 0.35,
                        position = position_dodge(0.5)) +
        facet_wrap(~ region, nrow = 1, scales = "free_y") +
        scale_colour_manual(values = MODE_COLORS, name = NULL) +
        scale_x_continuous(breaks = c(1, 5, max(cpf$score_decile))) +
        labs(x = "Module 02 score decile (within region)",
             y = "Mean cis-GREML estimate\n(jackknife 95% CI)") +
        BASE_THEME + NO_TITLES + GRID_Y +
        theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
    ## The score is the primary comparison, so it gets the filled mark.
    feats <- setdiff(unique(cod$against), score_col)
    cod[, against_lab := factor(ifelse(against == score_col, "Module 02 score (primary)",
                                       paste0(est_lab(against), " (descriptive)")),
                                levels = c("Module 02 score (primary)",
                                           paste0(est_lab(feats), " (descriptive)")))]
    pC2 <- ggplot(cod, aes(region, estimate, colour = mode, shape = against_lab)) +
        geom_pointrange(aes(ymin = ci_low, ymax = ci_high), size = 0.25, linewidth = 0.35,
                        position = position_dodge(0.6)) +
        scale_colour_manual(values = MODE_COLORS, guide = "none") +
        scale_shape_manual(values = c(16, 1, 2)[seq_along(levels(cod$against_lab))],
                           name = NULL) +
        labs(x = NULL, y = "Spearman with cis-GREML\n(jackknife 95% CI)") +
        BASE_THEME + NO_TITLES + GRID_Y +
        theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))
    pC3 <- ggplot(csl, aes(score_decile, convergence_rate, colour = mode)) +
        geom_line(linewidth = 0.4) + geom_point(size = 0.9) +
        facet_wrap(~ region, nrow = 1) +
        scale_colour_manual(values = MODE_COLORS, guide = "none") +
        scale_x_continuous(breaks = c(1, 5, max(csl$score_decile))) +
        scale_y_continuous(labels = percent_format(accuracy = 1)) +
        labs(x = "Module 02 score decile (within region)", y = "Converged fits") +
        BASE_THEME + NO_TITLES + GRID_Y

    ex_p <- cex[reml_mode == CGS_PRIMARY]
    od_p <- cod[reml_mode == CGS_PRIMARY & against == score_col]
    CAP_C <- paste0(
        "Real VMR phenotypes with Module 02's donors, cis SNPs and covariates: ",
        "agreement between estimators on shared data, not replication. ",
        "Existence: the mean primary-mode estimate's jackknife CI excludes zero in ",
        sum(ex_p$ci_low > 0), " of ", nrow(ex_p), " regions. ",
        "Ordering: Spearman with the score ",
        paste(sprintf("%.2f", range(od_p$estimate)), collapse = "-"), " (primary). ",
        "a: decile means are conditioned on a score built from the same data and are ",
        "not absolute PVE; each region on its own axis. c: fits that did not converge ",
        "are excluded from a and b. No VMR is classified by GREML significance.")
    SC <- paste0("figureS_cis_greml_sensitivity", arm)
    legend_note(run_dir, SC, "a-c", CAP_C)
    if (nzchar(cdraft)) pC3 <- pC3 + labs(caption = cdraft) + KEY_THEME
    save_figure((pC1 / pC2 / pC3) + plot_layout(heights = c(1.1, 0.9, 0.8)) +
                    fig_tags() & TAG_THEME,
                SC, width = FIG_WIDTH_FULL, height = 7.6, fig_dir = fig_dir)
    cruns <- unique(cex$source_run_id)
    write_source_data(cpf, paste0(SC, "_panel_a"), cruns,
                      paste0("_m/combined/cis-greml-decile-profile", csuffix, ".tsv"), SCRIPT,
                      "mean cis-GREML estimate per Module 02 score decile, converged fits, both modes",
                      data_dir)
    write_source_data(cod, paste0(SC, "_panel_b"), cruns,
                      paste0("_m/combined/cis-greml-ordering", csuffix, ".tsv"), SCRIPT,
                      paste0("Spearman(cis-GREML, ", score_col, ") primary ordering; against ",
                             "Module 02 features descriptive"), data_dir)
    write_source_data(csl, paste0(SC, "_panel_c"), cruns,
                      paste0("_m/combined/cis-greml-convergence-by-decile", csuffix, ".tsv"),
                      SCRIPT, "converged fraction of Module 02-eligible VMRs per score decile",
                      data_dir)
    write_source_data(cex, paste0(SC, "_existence"), cruns,
                      paste0("_m/combined/cis-greml-existence", csuffix, ".tsv"), SCRIPT,
                      "mean cis-GREML estimate across eligible converged VMRs, jackknife CI",
                      data_dir)
} else {
    message("[skip] figureS_cis_greml_sensitivity: no ", basename(cgs_f("existence")))
}

## ============================================ Schizophrenia (Module 09)
##
## The schizophrenia locus evidence, displaced here from Figure 5. Module 09's
## decision 2 is scz_application_retention = RETAIN_MAIN_TEXT and that is
## honoured in Figure 5, where schizophrenia appears as a marked example among
## the 63 other traits. What belongs in the supplement is the locus-level
## detail, which is specific to this trait and would otherwise crowd out the
## trait-general result the main figure exists to show.
##
## The direction is a DEPLETION: SCZ-linked VMRs sit LOWER on the axis in all
## three regions. It is never rendered as an enrichment (AGENTS.md 7.8).
SCZR <- vapply(regions, function(r)
    require_accepted_upstream("09_schizophrenia_gwas_loci", cohort, r)$run_id,
    character(1))
scz_dir <- function(r) file.path(V2_ROOT, "09_schizophrenia_gwas_loci",
                                 "_m", "runs", SCZR[[r]], "results")

axt <- by_region(function(r) fread(file.path(scz_dir(r), "architecture-axis-tests.tsv")))
lev <- by_region(function(r) fread(file.path(scz_dir(r), "locus-evidence.tsv")))
## One row per locus. Loci with two index SNPs were once counted twice (A2),
## inflating every count in panel b and duplicating a locus in panel c.
dup <- lev[, .N, by = .(region, locus_id)][N > 1L]
if (nrow(dup)) stop("locus-evidence.tsv repeats ", nrow(dup), " locus x region rows; ",
                    "rerun Module 09 on the de-duplicating combine stage.")

## The result is a depletion in every region. If that ever flips, this figure's
## axis labels and caption are wrong.
prim <- axt[predictor == "local_snp_contribution_score_z" &
            model == "wilcoxon_rank_sum"]
if (!all(prim$direction == "lower_in_scz_linked")) {
    stop("Module 09's axis contrast is no longer lower_in_scz_linked in every ",
         "region; this supplement is written as a depletion.")
}
if (any(grepl("enrich", prim$contrast_label, ignore.case = TRUE) &
        !grepl("DEPLETION", prim$contrast_label))) {
    stop("Module 09 emitted an enrichment framing; it is not licensed.")
}
prim[, region := as_region(region)]
lev[, region := as_region(region)]

## The Wilcoxon mean difference has no standard error, so the panel draws the
## covariate-adjusted logistic log-odds (the estimate the README and stage 16
## report) with its 95% interval; the Wilcoxon row stays in the source data.
adj <- axt[predictor == "local_snp_contribution_score_z" & model == "logistic_adjusted"]
stopifnot(nrow(adj) == length(regions), all(adj$direction == "lower_in_scz_linked"))
adj[, region := as_region(region)]
adj[, `:=`(lo = estimate - 1.96 * std_error, hi = estimate + 1.96 * std_error)]

pZ1 <- ggplot(adj, aes(estimate, region, colour = region)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi), linewidth = 0.45) +
    geom_point(size = 2.1) +
    ## Counts only: at half width the words would not fit; the caption names
    ## the two numbers.
    geom_text(aes(label = paste0(sig_stars(qvalue), "  ",
                                 label_comma()(n_linked), " / ",
                                 label_comma()(n_background))),
              ## Anchored left, above each interval: anchored right, the
              ## label ran across the zero line.
              x = -Inf, hjust = -0.02, vjust = -1.0, size = 2.2,
              colour = "grey35") +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_y_discrete(limits = rev, expand = expansion(add = c(0.5, 0.9))) +
    scale_x_continuous(limits = c(min(adj$lo, 0) * 1.1, 0.05)) +
    labs(x = paste0("Log-odds of schizophrenia-locus proximity\n", LAB_PER_SD),
         y = NULL, caption = "linked / background VMRs") +
    BASE_THEME + NO_TITLES + GRID_Y
S4 <- paste0("figureS_schizophrenia_application", arm)
legend_note(run_dir, S4, "a", paste(
    "Covariate-adjusted log-odds that a VMR is linked to a schizophrenia-risk",
    "locus, per SD of relative local genetic influence, with 95% intervals;",
    "adjusted for VMR length, CpG count, GC content and mappability. Negative:",
    "schizophrenia-linked VMRs sit lower on the local genetic-control axis. The",
    "depletion is trait-general (Figure 5); schizophrenia is a typical example."))

## Locus evidence tiers, figureS_scz_donor_concordance a since 2026-12-15 (the
## manuscript's hand edit moved them there from this figure). Counts of loci
## carrying each independent line of support, so the reader sees how thin or
## thick each tier is. Built here, where the locus-evidence table is read, and
## drawn with the WA check below.
EV <- c(has_significant_risk_variant_cpg_meqtl = "CpG meQTL support",
        has_transcriptional_coupling          = "Transcriptional coupling",
        has_external_genetic_support          = "GTEx support",
        has_claimable_colocalization          = "Claimable colocalization")
ev <- rbindlist(lapply(names(EV), function(k) {
    lev[, .(tier = EV[[k]], n_loci = sum(get(k) %in% c(TRUE, "TRUE")),
            n_total = .N), by = region]
}))
ev[, tier := factor(tier, levels = rev(unname(EV)))]

pZ2 <- ggplot(ev, aes(n_loci, tier, fill = region)) +
    geom_col(width = 0.7, position = position_dodge(width = 0.76)) +
    geom_text(aes(label = n_loci), position = position_dodge(width = 0.76),
              hjust = -0.25, size = 2.5, colour = "black") +
    scale_fill_manual(values = REGION_COLORS, name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
    ## Wrapped: a is the narrow left column of figureS_scz_donor_concordance.
    scale_y_discrete(labels = scales::label_wrap(15)) +
    labs(x = "Schizophrenia-risk loci\nwith the evidence type", y = NULL) +
    BASE_THEME + NO_TITLES + GRID_X +
    ## On top, in the row b's group key sits in, so the key covers no bar
    ## and a's bars start level with b's rows.
    theme(legend.position = "top", legend.key.size = unit(8, "pt"),
          legend.text = element_text(size = 7.5),
          legend.background = element_blank(), legend.margin = margin(0, 0, -4, 0))
## locus-evidence.tsv has one row per tested locus, linked to a VMR or not, so
## the denominator and the linked count are stated separately.
ev_note <- paste0(
    "Counts of schizophrenia-risk loci carrying each evidence type, out of ",
    lev[, uniqueN(locus_id), by = region][, paste(V1, collapse = "/")],
    " PGC3 published genome-wide significant loci, of which ",
    lev[n_linked_vmrs > 0, uniqueN(locus_id), by = region][, paste(V1, collapse = "/")],
    " are linked to a VMR (caudate/DLPFC/hippocampus). The loci come from a ",
    "mostly European multi-ancestry GWAS with European replication; the cohort ",
    "is admixed African American. The caudate magnitude claim is not supported, ",
    "and caudate is batch-confounded.")

## The prioritized-loci evidence grid (old panel c) is no longer drawn: the
## manuscript shows those loci as a supplementary table and cropped the grid
## out of this figure, so the figure now carries the manuscript's own layout
## and needs no composite. Its rows are still written as source data.
pri <- lev[prioritized %in% c(TRUE, "TRUE")]

## The stage-17/18 tables are module-level (_m/combined/); the per-region runs
## resolved above are what certifies they were built on accepted input, and
## the unaccepted flag is checked rather than assumed (AGENTS.md 6).
comb17 <- file.path(V2_ROOT, "09_schizophrenia_gwas_loci", "_m", "combined")
stage17 <- function(f) {
    p <- file.path(comb17, f)
    if (!file.exists(p)) {
        stop("Missing ", f, ". Stages 17/18 must be re-run WITHOUT --allow-unlocked: ",
             "sbatch 09_schizophrenia_gwas_loci/_h/step_9_negative_controls.sh")
    }
    d <- fread(p)
    if ("built_with_unaccepted_runs" %in% names(d) &&
        any(d$built_with_unaccepted_runs %in% c(TRUE, "TRUE"))) {
        stop(f, " carries built_with_unaccepted_runs = TRUE and may not be cited.")
    }
    d
}
traits17 <- stage17(sprintf("scz-negative-control-traits-%s.tsv", cohort))
summ17   <- stage17(sprintf("scz-negative-control-summary-%s.tsv", cohort))
axlink18 <- stage17(sprintf("scz-locus-architecture-axis-link-%s.tsv", cohort))
arch18   <- stage17(sprintf("scz-locus-architecture-%s.tsv", cohort))

## b. psychiatric vs other traits, displaced from the main figure 2026-10-22.
psy <- panel_psychiatric_vs_other(traits17, summ17, STAGE17_PRIMARY_MODEL)
pZ3 <- psy$plot
legend_note(run_dir, S4, "b", paste(
    psy$note, "Schizophrenia's place in the full trait distribution is Figure 5d."))

## e. what a trait's estimate tracks, every annotation, both mappability arms.
## Moved from Figure 5e in the 2026-12-10 redesign; Figure 5e (5d until
## 2026-12-14) keeps accessible chromatin in the all-VMR arm as a scatter.
##
## NO trait may reach q < 0.05 for LINE/L1 ENRICHMENT, in any region or arm.
## This is the per-trait annotation test, NOT the axis-link Spearman -- that
## correlation does have nominally significant LINE/L1 rows in the all_vmrs
## arm, in inconsistent directions, which is why the high-mappability arm is
## drawn beside it.
l1 <- arch18[annotation %like% "line_l1" & !(skipped %in% c(TRUE, "TRUE"))]
if (any(l1$q < 0.05, na.rm = TRUE)) {
    stop("A trait now reaches q < 0.05 for LINE/L1 enrichment (",
         sum(l1$q < 0.05, na.rm = TRUE), " of ", nrow(l1), " tests). ",
         "Panel d is captioned on there being none; re-read stage 18.")
}
ANNOT_LABELS <- c(accessible_any = "Accessible", h3k27ac_any = "H3K27ac",
                  bivalent_any = "Bivalent", h3k27me3_any = "H3K27me3",
                  h3k9me3_any = "H3K9me3", quiescent_any = "Quiescent",
                  line_l1_any = "LINE/L1")
ARM_LABELS <- c(all_vmrs = "All VMRs", high_mappability = "High mappability")
ax <- axlink18[adjustment == "technical" & annotation %in% names(ANNOT_LABELS)]
ax[, region := as_region(region)]
ax[, alab := factor(ANNOT_LABELS[annotation], levels = rev(unname(ANNOT_LABELS)))]
ax[, armf := factor(ARM_LABELS[arm], levels = unname(ARM_LABELS))]
ax[, stars := sig_stars(q)]
## A tile matrix: the reading is a sign pattern -- active marks negative,
## repressive marks positive, LINE/L1 nowhere -- and a diverging fill shows it
## as two colour blocks. Stars carry q.
pZ4 <- ggplot(ax, aes(region, alab, fill = spearman_rho)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = stars), size = 2.6, colour = "grey15", vjust = 0.8,
              show.legend = FALSE) +
    facet_wrap(~ armf, nrow = 1) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-0.75, 0.75), oob = scales::squish,
                         name = "Spearman \u03c1", breaks = c(-0.5, 0, 0.5)) +
    scale_x_discrete(expand = expansion(0)) +
    labs(x = NULL, y = NULL, caption = SIG_KEY) +
    BASE_THEME + NO_TITLES + KEY_THEME +
    ## Upright region labels and the key underneath: angled labels and a side
    ## key took the height and width the tiles need in a half-width row.
    theme(panel.grid = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank(), legend.position = "bottom",
          legend.key.width = unit(0.7, "cm"), legend.key.height = unit(0.18, "cm"),
          legend.title = element_text(size = 7.5, vjust = 0.9),
          legend.text = element_text(size = 7), legend.margin = margin(-2, 0, 0, 0),
          axis.text.x = element_text(size = 6.8))
legend_note(run_dir, S4, "e", paste0(
    "Spearman correlation across traits between a trait's estimate (Figure 5d) ",
    "and the enrichment of its loci for each annotation, in all VMRs and under ",
    "the high-mappability restriction; stars give BH q. No trait reaches ",
    "q < 0.05 for LINE/L1 enrichment in any region or arm (0 of ", nrow(l1),
    " tests); the LINE/L1 correlation is inconsistent in sign and does not ",
    "survive the high-mappability arm. Stage 18 fits the high-mappability arm ",
    "for the repeat-associated annotations only (H3K9me3, quiescent, LINE/L1), ",
    "so its other cells are empty; a near-white tile is a correlation near ",
    "zero. Overlap only: no activity or retrotransposition claim follows."))

## c. every trait by GWAS category, moved from Figure 5c in the 2026-12-10
## redesign. Categories are ordered by their median, pooling regions, so the
## panel reads top to bottom as a gradient.
dist17 <- traits17[in_distribution == TRUE & model == STAGE17_PRIMARY_MODEL &
                   is.finite(estimate)]
dist17[, region := as_region(region)]
ord <- dist17[, .(m = median(estimate)), by = category][order(m)]
dist17[, category := factor(category, levels = rev(ord$category))]
scz17 <- summ17[model == STAGE17_PRIMARY_MODEL, .(region, scz_estimate)]
scz17[, region := as_region(region)]
pZ5 <- ggplot(dist17, aes(estimate, category)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_vline(data = scz17, aes(xintercept = scz_estimate),
               colour = PAL_CHARCOAL, linetype = "dashed", linewidth = 0.4) +
    geom_point(aes(colour = region), size = 0.9, alpha = 0.8) +
    facet_wrap(~ region, nrow = 1) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    labs(x = paste("Log-odds of proximity to trait loci", LAB_PER_SD),
         y = NULL, caption = "Dashed line, schizophrenia") +
    BASE_THEME + NO_TITLES + GRID_Y
legend_note(run_dir, S4, "c", paste0(
    "The ", uniqueN(dist17$tag), " traits of Figure 5d by GWAS category, one ",
    "point per trait; dashed line, schizophrenia under the same lead-variant ",
    "rule. GWAS loci were defined from European or European-dominated summary ",
    "statistics; the methylation cohort is admixed African American. Extended ",
    "MHC excluded for every trait."))

## d. the GWAS side's ancestry (stage 17's ancestry sensitivity), added
## 2026-12-14 so the Results' multi-ancestry sentence has a panel. The GWAS
## collection is European-dominated and the cohort admixed African American;
## no African-ancestry psychiatric GWAS yields a genome-wide significant locus,
## so the multi-ancestry PGC3 and bipolar 2024 releases, under the same
## lead-variant rule as the 63 traits, are the available PARTIAL check. Never
## an ancestry-matched test. Bipolar disorder has no European release in the
## analysis (config/gwas_negative_controls.yml: compare_to ~), so it is placed
## against the trait median only.
anc17 <- stage17(sprintf("scz-negative-control-ancestry-%s.tsv", cohort))
anc <- anc17[model == STAGE17_PRIMARY_MODEL]
stopifnot(nrow(anc) > 0, all(anc$matched_ancestry_test %in% c(FALSE, "FALSE")))
cmp_tags <- setdiff(unique(anc$compared_with), c(NA, ""))
eur <- traits17[model == STAGE17_PRIMARY_MODEL & tag %in% cmp_tags,
                .(region, tag, estimate, se, n_leads)]
## The European rows drawn must be the ones stage 17 compared against.
cmp_chk <- merge(anc[!is.na(comparator_estimate), .(region, tag = compared_with,
                                                     comparator_estimate)],
                 eur, by = c("region", "tag"))
if (nrow(cmp_chk) != anc[!is.na(comparator_estimate), .N] ||
    any(abs(cmp_chk$comparator_estimate - cmp_chk$estimate) > 1e-12)) {
    stop("Stage 17's European comparator no longer matches its trait row.")
}
af <- rbind(eur, anc[, .(region, tag, estimate, se, n_leads)])
ANC_LABELS <- c(PGC3_SCZ = "Schizophrenia, PGC3\nEuropean",
                PGC3_SCZ_multiancestry = "Schizophrenia, PGC3\nmulti-ancestry",
                BIP2024_multiancestry = "Bipolar disorder, 2024\nmulti-ancestry")
if (!setequal(af$tag, names(ANC_LABELS))) {
    stop("Stage 17's ancestry releases are now ", paste(unique(af$tag), collapse = ", "),
         "; panel f labels ", paste(names(ANC_LABELS), collapse = ", "), ".")
}
n_lead <- af[, .(n = uniqueN(n_leads)), by = tag]
stopifnot(all(n_lead$n == 1L))
af[, `:=`(region = as_region(region), lo = estimate - 1.96 * se,
          hi = estimate + 1.96 * se)]
af[, release := factor(paste0(ANC_LABELS[tag], ", ", label_comma()(n_leads), " leads"),
                       levels = unique(paste0(ANC_LABELS[names(ANC_LABELS)], ", ",
                           label_comma()(af[match(names(ANC_LABELS), tag), n_leads]),
                           " leads")))]
anc_med <- unique(anc[, .(region = as_region(region), distribution_median)])
stopifnot(!anyDuplicated(anc_med$region))
## The median drawn is the distribution of panel e.
med_chk <- merge(anc_med, dist17[, .(m = median(estimate)), by = region], by = "region")
stopifnot(nrow(med_chk) == length(regions),
          all(abs(med_chk$m - med_chk$distribution_median) < 1e-9))
pZ6 <- ggplot(af, aes(estimate, release, colour = region)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_vline(data = anc_med, aes(xintercept = distribution_median),
               colour = PAL_CHARCOAL, linetype = "dashed", linewidth = 0.4) +
    errorbar_h(aes(xmin = lo, xmax = hi), linewidth = 0.45) +
    geom_point(size = 1.8) +
    facet_wrap(~ region, nrow = 1) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_y_discrete(limits = rev) +
    labs(x = paste("Log-odds of proximity to trait loci", LAB_PER_SD), y = NULL,
         caption = paste0("Dashed line, median of the ", uniqueN(dist17$tag), " traits")) +
    BASE_THEME + NO_TITLES + GRID_Y +
    theme(axis.text.y = element_text(lineheight = 0.9))
legend_note(run_dir, S4, "d", paste0(
    "Ancestry sensitivity of the GWAS side: covariate-adjusted log-odds of ",
    "proximity to trait loci per SD of relative local genetic influence, with ",
    "95% intervals (estimate ± 1.96 SE), for the European and multi-ancestry ",
    "PGC3 schizophrenia releases and the multi-ancestry 2024 bipolar disorder ",
    "release, under the lead-variant rule of panel c; dashed line, the median ",
    "of the ", uniqueN(dist17$tag), " traits. Bipolar disorder has no European ",
    "release in the analysis. The African-ancestry samples are a small minority ",
    "of each multi-ancestry release, and no African-ancestry psychiatric GWAS ",
    "yields a genome-wide significant locus, so this is a partial check and not ",
    "an ancestry-matched test."))

## Four rows, as the manuscript's hand edit of 2026-12-15 lays them out: the
## axis depletion beside the psychiatric-vs-other contrast, the category view
## at full width, which needs it for three facets, the ancestry check, and the
## annotation matrix last, at the width it had beside the locus evidence,
## which moved to figureS_scz_donor_concordance a.
## free(): the top row would otherwise line its axes up with panel c's long
## category labels, which squeezed a and b.
save_figure((free((pZ1 | pZ3) + plot_layout(widths = c(1, 0.8))) /
             pZ5 / pZ6 /
             free((pZ4 | plot_spacer()) + plot_layout(widths = c(1.6, 1)))) +
                plot_layout(heights = c(0.95, 1.0, 0.55, 1.4)) +
                fig_tags() & TAG_THEME,
            S4, width = FIG_WIDTH_FULL, height = 9.4, fig_dir = fig_dir)

write_source_data(rbind(adj, prim, fill = TRUE), paste0(S4, "_panel_a"), unname(SCZR),
                  "results/architecture-axis-tests.tsv", SCRIPT,
                  "predictor == 'local_snp_contribution_score_z'; rendered: model == 'logistic_adjusted' (lo/hi = estimate +/- 1.96 SE); the wilcoxon_rank_sum row is the direction check. Direction lower_in_scz_linked (a depletion) in all three regions; trait-general, never schizophrenia-specific",
                  data_dir)
write_source_data(psy$wil, paste0(S4, "_panel_b"), unname(SCZR),
                  "_m/combined/scz-negative-control-summary-{cohort}.tsv", SCRIPT,
                  paste("model ==", STAGE17_PRIMARY_MODEL,
                        "; psychiatric vs all other traits, two-sided Wilcoxon rank-sum;",
                        "displaced from the main figure 2026-10-22"),
                  data_dir)
write_source_data(ax[, .(region, annotation, adjustment, arm, n_traits, spearman_rho,
                         spearman_p, q, median_annotation_estimate, interpretation)],
                  paste0(S4, "_panel_e"), unname(SCZR),
                  "_m/combined/scz-locus-architecture-axis-link-{cohort}.tsv", SCRIPT,
                  paste("adjustment == 'technical'; both arms shown. NO trait reaches",
                        "q < 0.05 for LINE/L1 enrichment in any region or arm; the",
                        "axis-link LINE/L1 correlation is inconsistent in sign and",
                        "collapses under the high-mappability restriction. Moved from",
                        "Figure 5 on 2026-12-10"),
                  data_dir)
write_source_data(dist17[, .(region, model, tag, category, role, n_leads, n_linked,
                             n_background, estimate, se, p, q)],
                  paste0(S4, "_panel_c"), unname(SCZR),
                  "_m/combined/scz-negative-control-traits-{cohort}.tsv", SCRIPT,
                  paste("in_distribution == TRUE; model ==", STAGE17_PRIMARY_MODEL,
                        "; estimate is the log-odds of trait-locus proximity per SD of",
                        "the score. Moved from Figure 5 on 2026-12-10"),
                  data_dir)
write_source_data(merge(af[, .(region, tag, release = one_line(as.character(release)),
                               n_leads, estimate, se, lo, hi)],
                        anc_med, by = "region"),
                  paste0(S4, "_panel_d"), unname(SCZR),
                  "_m/combined/scz-negative-control-ancestry-{cohort}.tsv; _m/combined/scz-negative-control-traits-{cohort}.tsv",
                  SCRIPT,
                  paste("model ==", STAGE17_PRIMARY_MODEL, "; ancestry-sensitivity",
                        "releases plus the European release stage 17 compares each",
                        "against (PGC3_SCZ; bipolar has none); lo/hi = estimate +/-",
                        "1.96 SE; matched_ancestry_test = FALSE"),
                  data_dir)
write_source_data(pri, paste0(S4, "_prioritized_loci"), unname(SCZR),
                  "results/locus-evidence.tsv", SCRIPT,
                  "prioritized == TRUE; ranked composite rule, at most five loci per region; not drawn (a supplementary table in the manuscript)",
                  data_dir)

## ====================== Prioritized risk-variant meQTLs in both donor groups
##
## Module 09's accepted non-gating check (stages 19-22): the lead risk-variant
## x CpG pair of each prioritized locus, re-tested in the white American (WA)
## donors of the pooled arm under the same covariate model (M3a, PCs
## re-estimated inside those donors). Added 2026-12-14 so the Results'
## donor-group sentence has a figure rather than only a data file.
##
## Both slopes are per ALT allele of the BA genotype file; stage 20 harmonizes
## the WA dosage to it, and excludes a variant whose allele set differs.
##
## CONCORDANCE ONLY (config/analysis_thresholds.yml: donor_group). The run
## carries concordance_only = TRUE and ancestry_effect_claim_allowed = FALSE,
## and the figure honours that: it draws each group's estimate with its own
## interval and computes no difference, ratio or heterogeneity test between
## them. A WA interval crossing zero, with 55-129 donors, is not read as a
## group-specific effect.
S4W <- paste0("figureS_scz_donor_concordance", arm)
if (cohort != "AA") {
    message("[skip] ", S4W, ": the WA check re-tests the Black American leads; ",
            "there is no ", cohort, " arm, so its locus evidence (a) is not drawn")
} else {
    M09 <- "09_schizophrenia_gwas_loci"
    ng9 <- read_accepted_nongating_runs(M09)
    ea_ids <- grep("^scz-all_individuals\\.EA-crossregion-", ng9$run_id, value = TRUE)
    run_manifest <- function(module, id) fread(
        file.path(V2_ROOT, module, "_m", "runs", id, "manifest.tsv"),
        colClasses = "character")
    man_value <- function(m, f) {
        v <- unique(m[field == f, value])
        if (length(v) != 1L) stop("manifest field ", f, " has ", length(v), " values")
        v
    }
    ## The accepted check whose targets came from the accepted BA runs drawn in
    ## figureS_schizophrenia_application. An older accepted check was made on
    ## the exploratory LD-clump loci and must not be picked up.
    on_these <- vapply(ea_ids, function(id) {
        m <- run_manifest(M09, id)
        all(vapply(regions, function(r) identical(
            unique(m[field == paste0("upstream_scz_aa_", r), value]), SCZR[[r]]),
            logical(1)))
    }, logical(1))
    if (sum(on_these) != 1L) {
        stop(sum(on_these), " accepted WA checks were made on the accepted BA runs (",
             paste(SCZR, collapse = ", "), "); expected exactly one.")
    }
    EA_RUN <- ea_ids[on_these]
    eman <- run_manifest(M09, EA_RUN)
    ba_n <- vapply(regions, function(r) as.integer(man_value(run_manifest(
        "05_cpg_meqtl_burden", man_value(eman, paste0("upstream_meqtl_aa_", r))),
        "n_donors")), integer(1))

    ea_res <- file.path(V2_ROOT, M09, "_m", "runs", EA_RUN, "results")
    pw <- fread(file.path(ea_res, "ea-pair-tests.tsv"))
    rd <- fread(file.path(ea_res, "ea-locus-reading.tsv"))
    stopifnot(all(pw$concordance_only %in% c(TRUE, "TRUE")),
              all(pw$gating %in% c(FALSE, "FALSE")),
              all(pw$ancestry_effect_claim_allowed %in% c(FALSE, "FALSE")),
              all(pw$run_id == EA_RUN))
    ld <- pw[is_lead_pair %in% c(TRUE, "TRUE")]
    if (anyDuplicated(ld[, .(region, locus_id)])) {
        stop("The WA check has more than one lead pair for a locus.")
    }
    ## Its leads are the prioritized loci this module reports for the BA runs.
    if (!setequal(paste(pri$region, pri$locus_id),
                  paste(as_region(ld$region), ld$locus_id))) {
        stop("The WA check's loci are not the prioritized loci of ",
             paste(SCZR, collapse = ", "), ".")
    }
    ld <- merge(ld, rd[, .(region, locus_id, rank, reproduces_bonferroni,
                           bonferroni_alpha)], by = c("region", "locus_id"))
    ## The Bonferroni call is stage 22's; recomputed here so the figure cannot
    ## mark a pair the reading rule did not.
    B_ALPHA <- unique(ld$bonferroni_alpha)
    n_testable <- ld[ea_status == "tested", .N]
    stopifnot(length(B_ALPHA) == 1L)
    ld[, sign_ok := sign_agrees %in% c(TRUE, "TRUE")]
    ld[, bonf := ea_status == "tested" & sign_ok & ea_pval < B_ALPHA]
    if (!identical(ld$bonf, ld$reproduces_bonferroni %in% c(TRUE, "TRUE"))) {
        stop("Stage 22's Bonferroni reading no longer matches its own p-values.")
    }
    ld[, region_f := as_region(region)]
    ld[, variant := fifelse(grepl("_rs[0-9]+$", risk_variant_id),
                            sub("^.*_(rs[0-9]+)$", "\\1", risk_variant_id),
                            sub("^(chr[^_]+)_([0-9]+)_.*$", "\\1:\\2", risk_variant_id))]
    ld[, proxy := variant != index_snp]
    setorder(ld, region_f, rank)
    ## One numeric row per pair across all facets, so the label function can
    ## look each break up whatever facet it is drawn in.
    ld[, y := -seq_len(.N)]
    ld[, row_lab := paste0(locus_id, "  ", variant, fifelse(proxy, " (proxy)", ""))]
    lab_of <- setNames(ld$row_lab, ld$y)
    ## The top-ranked locus of each region is bold: PGC3_008 in caudate and
    ## DLPFC, PGC3_276 in hippocampus, the loci the Results name.
    bold_y <- ld[rank == 1L, y]
    y_labels <- function(b) {
        s <- unname(lab_of[as.character(b)])
        s[is.na(s)] <- ""
        parse(text = ifelse(b %in% bold_y, sprintf('bold("%s")', s),
                            sprintf('plain("%s")', s)))
    }

    GROUP_LABELS <- c(BA = "BA donors", WA = "WA donors")
    GROUP_COLORS <- c(BA = PAL_CHARCOAL, WA = PAL_ALT)
    DODGE <- 0.17
    long <- rbind(
        ld[, .(region_f, locus_id, y = y + DODGE, group = "BA",
               slope = aa_slope, se = aa_slope_se, star = FALSE)],
        ld[ea_status == "tested",
           .(region_f, locus_id, y = y - DODGE, group = "WA",
             slope = ea_slope, se = ea_slope_se, star = bonf)])
    long[, `:=`(lo = slope - 1.96 * se, hi = slope + 1.96 * se)]
    untested <- ld[ea_status != "tested", .(region_f, y = y - DODGE)]
    ea_n <- ld[ea_status == "tested", .(ea_n = unique(ea_n)), by = region_f]
    stopifnot(!anyDuplicated(ea_n$region_f))
    strip_lab <- setNames(sprintf("%s   (BA n = %d, WA n = %d)", ea_n$region_f,
                                  ba_n[names(REGION_LABELS)[match(ea_n$region_f,
                                                                  REGION_LABELS)]],
                                  ea_n$ea_n),
                          as.character(ea_n$region_f))

    pW <- ggplot(long, aes(slope, y, colour = group, shape = group)) +
        geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
        errorbar_h(aes(xmin = lo, xmax = hi), linewidth = 0.45,
                   show.legend = FALSE) +
        geom_point(size = 1.7) +
        geom_text(data = long[star == TRUE], aes(x = hi, label = "*"),
                  hjust = -0.4, vjust = 0.75, size = 3.2, show.legend = FALSE) +
        geom_text(data = untested, aes(x = 0, y = y, label = "not testable in WA"),
                  inherit.aes = FALSE, hjust = -0.06, size = 2.3, colour = "grey45") +
        facet_wrap(~ region_f, ncol = 1, scales = "free_y",
                   labeller = as_labeller(strip_lab)) +
        scale_y_continuous(breaks = ld$y, labels = y_labels,
                           expand = expansion(add = 0.45)) +
        scale_colour_manual(values = GROUP_COLORS, labels = GROUP_LABELS, name = NULL) +
        scale_shape_manual(values = c(BA = 16, WA = 17), labels = GROUP_LABELS,
                           name = NULL) +
        labs(x = "Effect on CpG methylation per allele (slope, 95% CI)", y = NULL,
             caption = sprintf(paste0(
                 "* WA P < %s (0.05 / %d testable pairs) with the BA sign\n",
                 "Bold, the top-ranked locus in its region"),
                 format(signif(B_ALPHA, 2)), n_testable)) +
        BASE_THEME + NO_TITLES + GRID_Y + KEY_THEME +
        theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0),
              strip.background = element_blank(),
              strip.text = element_text(face = "bold", size = 9, hjust = 0))
    legend_note(run_dir, S4W, "a", ev_note)
    legend_note(run_dir, S4W, "b", paste0(
        "For each prioritized schizophrenia locus, the lead risk-variant x CpG ",
        "pair of the Black American (BA) analysis and the same pair re-tested in ",
        "the white American (WA) donors under the same covariate model, with ",
        "genotype and methylation PCs re-estimated within those donors. Points, ",
        "slope per allele (the BA ALT allele; WA dosage harmonized to it); bars, ",
        "slope ± 1.96 SE. ", n_testable, " of ", nrow(ld), " pairs are ",
        "testable in WA; ", ld[ea_status != "tested", paste(region_f, locus_id,
                                                            collapse = " and ")],
        " are not, because the variant is absent from the pooled genotype file. ",
        ld[ea_status == "tested", sum(sign_ok)], " of ", n_testable,
        " keep the BA sign and ", sum(ld$bonf), " reach the Bonferroni threshold ",
        "(asterisks). Variants marked proxy are in-cohort LD proxies of the index ",
        "SNP (r² ≥ 0.8 in BA donors). Concordance only: no difference ",
        "between the groups is tested, and a WA interval crossing zero, with ",
        paste(range(ea_n$ea_n), collapse = "-"), " donors, is not evidence of a ",
        "group-specific effect. Bold, the top-ranked locus in its region."))
    ## a, the evidence tiers, in a column of its own beside b (the manuscript's
    ## hand edit, 2026-12-15), and taller than the half column it had there, so
    ## its bars and counts read at print size; the spacer below it keeps b's
    ## rows at their height. S4W_A_HEIGHT is a's share of the column.
    S4W_A_HEIGHT <- 0.7
    save_figure((free(pZ2 / plot_spacer() +
                      plot_layout(heights = c(S4W_A_HEIGHT, 1 - S4W_A_HEIGHT))) |
                 pW) +
                    plot_layout(widths = c(0.75, 1)) +
                    fig_tags() & TAG_THEME,
                S4W, width = FIG_WIDTH_FULL, height = 5.0, fig_dir = fig_dir)
    write_source_data(ev, paste0(S4W, "_panel_a"), unname(SCZR),
                      "results/locus-evidence.tsv", SCRIPT,
                      "counts of SCZ-risk loci carrying each evidence type; PGC3 published loci (mostly European multi-ancestry GWAS); caudate is batch-confounded; figureS_schizophrenia_application d until 2026-12-15",
                      data_dir)
    write_source_data(
        ld[, .(region, rank, locus_id, index_snp, risk_variant_id, variant, proxy,
               ld_r2, cpg_id, vmr_id, ba_n = ba_n[region], aa_slope, aa_slope_se,
               aa_pval, ea_status, ea_n, ea_slope, ea_slope_se, ea_pval,
               sign_agrees = sign_ok, bonferroni_alpha = B_ALPHA,
               reproduces_bonferroni = bonf)],
        paste0(S4W, "_panel_b"), EA_RUN, "results/ea-pair-tests.tsv; results/ea-locus-reading.tsv",
        SCRIPT,
        paste("is_lead_pair == TRUE; one row per prioritized locus; aa_* from the",
              "BA Module 05 runs, ea_* re-tested in WA donors; concordance only,",
              "no between-group contrast"),
        data_dir)
}

## ================================ ABC target-gene enrichment (Module 07 stage 09)
##
## PI amendment 2026-10-22: the v1 pathway question for ABC enhancer target
## genes, restored in rank form (07/_h/09_abc_target_enrichment.R). Module-level,
## post-acceptance and exploratory: every row carries exploratory_supplement_only
## = TRUE and causal_claim_allowed = FALSE, and this figure says nothing a row
## does not. The provenance table must name exactly the accepted Module 07 runs
## this build resolves, or the collation was made against other runs.
S5 <- paste0("figureS_abc_target_enrichment", arm)
TSC <- vapply(regions, function(r)
    require_accepted_upstream("07_transcription_splicing_coupling", cohort, r)$run_id,
    character(1))
abc_dir <- file.path(V2_ROOT, "07_transcription_splicing_coupling", "_m", "combined")
abc_need <- function(f) {
    p <- file.path(abc_dir, f)
    if (!file.exists(p)) stop("Module 07 stage 09 output missing: ", p,
                              " (run 07/_h/09_abc_target_enrichment.R --cohort ", cohort, ")")
    fread(p)
}
abc_enr  <- abc_need(sprintf("abc-target-enrichment-%s.tsv", cohort))
abc_gene <- abc_need(sprintf("abc-target-gene-scores-%s.tsv", cohort))
abc_prov <- abc_need(sprintf("abc-target-enrichment-provenance-%s.tsv", cohort))
abc_dec  <- abc_need(sprintf("abc-target-enrichment-decision-%s.tsv", cohort))
stopifnot(all(abc_enr$citable %in% c(TRUE, "TRUE")),
          all(abc_enr$exploratory_supplement_only %in% c(TRUE, "TRUE")),
          all(abc_enr$causal_claim_allowed %in% c(FALSE, "FALSE")))
prov_runs <- strsplit(abc_prov[field == "source_07_runs", value], ";", fixed = TRUE)[[1]]
if (!setequal(prov_runs, unname(TSC))) {
    stop("Stage 09 collation reads ", paste(prov_runs, collapse = ";"),
         " but the accepted Module 07 runs are ", paste(unname(TSC), collapse = ";"))
}
ABC_ALPHA <- as.numeric(load_config("transcription_splicing")$abc_target_enrichment$fdr_threshold)

CELL_LABELS <- c(caudate = "Caudate", dlpfc = "DLPFC", hippocampus = "Hippocampus",
                 pooled = "Pooled")
abc_enr[, cellf := factor(CELL_LABELS[cell], levels = unname(CELL_LABELS))]
abc_gene[, cellf := factor(CELL_LABELS[cell], levels = unname(CELL_LABELS))]

## ------------------------------------- a. the sets separated in any cell
## Rows: every set with q < alpha in at least one cell; columns: the cells.
## A set absent from a cell (outside the 10-500 size window there) is a blank
## tile, not a null. Printed stars carry q; fill carries the signed shift.
hit_sets <- unique(abc_enr[q_bh < ABC_ALPHA, .(collection, gs_name)])
if (nrow(hit_sets) == 0) {
    hm <- abc_enr[cell == "pooled"][order(p_perm)][1:min(.N, 20), .(collection, gs_name)]
    hm_note <- "No set reaches q < alpha in any cell; the 20 lowest pooled p-values are shown."
} else {
    hm <- hit_sets
    hm_note <- sprintf("Rows are the %d sets with q < %s in at least one cell.", nrow(hm), ABC_ALPHA)
}
pretty_set <- function(x) {
    x <- sub("^(GOBP|REACTOME|KEGG)_", "", x)
    x <- tolower(gsub("_", " ", x))
    x <- sub("^dna ", "DNA ", x); x <- gsub(" dna ", " DNA ", x)
    x <- gsub("g1 s", "G1/S", x); x <- gsub("mapk", "MAPK", x)
    paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}
hmd <- merge(abc_enr, hm, by = c("collection", "gs_name"))
ord <- hmd[cell == "pooled"][order(delta_z), gs_name]
ord <- c(ord, setdiff(unique(hmd$gs_name), ord))
## GO:BP is the bulk of the rows, so only the other collections are named.
coll_sfx <- function(coll) fifelse(coll == "GO biological process", "", paste0(" (", coll, ")"))
hmd[, set_lab := factor(paste0(pretty_set(gs_name), coll_sfx(collection)),
                        levels = paste0(pretty_set(ord),
                                        coll_sfx(hm[match(ord, gs_name), collection])))]
hmd[, stars := sig_stars(q_bh)]
LIM_ABC <- max(0.3, ceiling(max(abs(hmd$delta_z), na.rm = TRUE) * 10) / 10)
pAbcA <- ggplot(hmd, aes(cellf, set_lab, fill = delta_z)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = stars), size = 2.4, colour = "grey15", vjust = 0.8) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-LIM_ABC, LIM_ABC), oob = scales::squish,
                         name = "Set mean z\nminus universe", breaks = scales::pretty_breaks(n = 4)) +
    scale_x_discrete(expand = expansion(0), drop = FALSE) +
    labs(x = NULL, y = NULL, caption = SIG_KEY) +
    BASE_THEME + NO_TITLES + KEY_THEME +
    theme(panel.grid = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank(), axis.text.y = element_text(size = 6.5),
          legend.position = "right", legend.key.height = unit(0.5, "cm"),
          legend.key.width = unit(0.25, "cm"),
          axis.text.x = element_text(angle = 35, hjust = 1))
legend_note(run_dir, S5, "a", paste(
    "ABC target genes scored by the mean standardized relative local genetic",
    "influence of the VMRs in their linked enhancers; each MSigDB set (GO biological",
    "process, Reactome, KEGG; 10-500 genes within the ABC-linked universe) is tested",
    "for where its genes fall on that gradient against a null that permutes VMR",
    "scores with the VMR-to-gene links fixed, BH within collection within cell.",
    "Fill, the set's mean gene score minus the universe mean (negative: toward",
    "weaker local genetic influence); stars, q; blank, set outside the size window",
    "in that cell.", hm_note,
    "Exploratory and supplement-only; overlap of a VMR with a called enhancer is",
    "not an activity, regulation or mediation claim."))

## ------------------------------------- b. the gene scores behind the test
## The universe size rides on the tick label, not as a text layer: at this
## panel width four "n = " labels at one height collided.
gn <- abc_gene[, .(n = .N), by = cellf][order(cellf)]
gn[, tick := paste0(as.character(cellf), "\nn = ", label_comma()(n))]
abc_gene[, cell_tick := factor(gn$tick[match(cellf, gn$cellf)], levels = gn$tick)]
## Horizontal, so the four two-line cell labels sit on the y axis instead
## of colliding along a 2.5-inch x axis.
abc_gene[, cell_tick := factor(cell_tick, levels = rev(levels(cell_tick)))]
pAbcB <- ggplot(abc_gene, aes(mean_z, cell_tick, fill = cellf)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_violin(colour = NA, alpha = 0.85, width = 0.8, scale = "width",
                orientation = "y") +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", linewidth = 0.3,
                 orientation = "y") +
    scale_fill_manual(values = c(REGION_COLORS, Pooled = PAL_CHARCOAL), guide = "none") +
    labs(y = NULL, x = "Gene score\n(mean z of linked VMRs)") +
    BASE_THEME + NO_TITLES + GRID_X +
    theme(axis.text.y = element_text(size = 7.5, lineheight = 0.9))
legend_note(run_dir, S5, "b", paste(
    "Distribution of the gene scores in each cell with the number of ABC-linked",
    "genes (the enrichment universe). Pooled: the three regions' links together,",
    "with the null permuted within region."))

## ------------------------- c. the coupling examples with the MHC kept
## PI, 2026-12-10: Figure 4c's first draft drew the median-FDR protein-coding
## pairs with the extended MHC kept (HLA-C expression, ZNF419 splicing). Figure
## 4c now excludes the MHC, and these pairs are reported here instead, each
## beside its modality's lowest-FDR pair (four examples, PI). 08a writes both
## sets; 00_coupling_examples.R reads, checks and draws them.
LGV_EX <- vapply(regions, function(r)
    require_accepted_upstream("02_local_genetic_variance", cohort, r)$run_id,
    character(1))
egs <- read_coupling_examples(run_dir, "supplement", LGV_EX, TSC)
stopifnot(!any(egs$sel$exclude_mhc),
          setequal(egs$sel$pick, c("median", "strongest")))
pAbcC <- coupling_example_plot(egs) + NO_TITLES
egs_n <- egs$sel[pick == "median"][match(names(COUPLING_MODALITIES), modality)]
legend_note(run_dir, S5, "c", paste0(
    "Four ", REGION_LABELS[[egs$region]], " coupled pairs from the top decile of ",
    "relative local genetic influence, with the extended MHC (",
    coupling_mhc_text(egs$sel), ") kept. For each modality: the median-FDR pair, ",
    "which is what Figure 4c's rule picks without the MHC exclusion, and the ",
    "lowest-FDR pair whose gene has a symbol: ",
    coupling_example_pairs_text(egs$sel), ". Among the top-decile pairs ",
    "significant at FDR < 0.05 with a protein-coding gene, ",
    sprintf("%d of %d expression and %d of %d splicing pairs",
            egs_n$n_protein_coding_mhc[1], egs_n$n_protein_coding[1],
            egs_n$n_protein_coding_mhc[2], egs_n$n_protein_coding[2]),
    " lie in the extended MHC, where RNA-seq quantification of HLA genes depends ",
    "on the donor's alleles, so Figure 4c shows the pairs chosen outside it. n = ",
    egs_n$n_donors[1], " donors. ", COUPLING_DONOR_TEXT))

## The four example facets take the full width under the heatmap and violins.
s9_top <- (pAbcA | pAbcB) + plot_layout(widths = c(1.3, 1))
s9_top_h <- max(4.2, 1.6 + 0.16 * nrow(hm))
save_figure((free(s9_top) / free(pAbcC)) + plot_layout(heights = c(s9_top_h, 2.3)) +
                fig_tags() & TAG_THEME,
            S5, width = FIG_WIDTH_FULL, height = s9_top_h + 2.3,
            fig_dir = fig_dir)

write_source_data(hmd[, .(cell, collection, gs_name, n_genes_in_set, n_genes_universe,
                          mean_z_in_set, mean_z_universe, delta_z, p_perm, q_bh,
                          fgsea_nes, fgsea_q_bh, fgsea_tie_fraction)],
                  paste0(S5, "_panel_a"), unname(TSC),
                  "07: _m/combined/abc-target-enrichment-{cohort}.tsv", SCRIPT,
                  paste0("sets with q_bh < ", ABC_ALPHA, " in any cell, all cells; ",
                         "primary = VMR-permutation test; fgsea is secondary and ",
                         "tie-affected; exploratory_supplement_only"),
                  data_dir)
write_source_data(abc_gene[, .(cell, gene_id, gene_name, n_vmrs_linked, n_regions_linked,
                               mean_z, max_z)],
                  paste0(S5, "_panel_b"), unname(TSC),
                  "07: _m/combined/abc-target-gene-scores-{cohort}.tsv", SCRIPT,
                  "all ABC-linked genes per cell", data_dir)
write_source_data(egs$ex, paste0(S5, "_panel_c"), unname(c(LGV_EX, TSC)),
                  "this run: tables/figure4-coupling-examples.tsv (08a)", SCRIPT,
                  "example_set == 'supplement' (extended MHC kept); per-donor covariate-residualised values, scaled to unit SD; donors indexed",
                  data_dir)
write_source_data(egs$sel, paste0(S5, "_panel_c_selection"), unname(c(LGV_EX, TSC)),
                  "this run: tables/figure4-coupling-examples-selection.tsv (08a)", SCRIPT,
                  "example_set == 'supplement'; the selection rule and Module 07's pair statistics, with the recomputed r",
                  data_dir)
write_source_data(abc_dec[, .(cell, collection, n_sets_tested, n_sets_q_lt_alpha,
                              n_sets_higher, n_sets_lower, min_q, n_genes_universe,
                              n_vmrs_universe, reading)],
                  paste0(S5, "_decision"), unname(TSC),
                  "07: _m/combined/abc-target-enrichment-decision-{cohort}.tsv", SCRIPT,
                  "per cell x collection counts", data_dir)

message("[done] supplementary figures written to ", fig_dir)

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time(); proc.time()
options(width = 120)
sessioninfo::session_info()
