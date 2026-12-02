#!/usr/bin/env Rscript
#### 11_integrated_manuscript_outputs -- CoRSIV exclusion supplementary figure ####
##
## Usage:
##   Rscript _h/13_figure_corsiv_exclusion.R --cohort AA \
##       --corsiv-run rra-AA-crossregion-20261202
##
## Draws the supplementary figure for the non-gating CoRSIV exclusion run of
## 04_repeat_repressive_architecture/_h/12_corsiv_exclusion.R into its own small
## figure run (fig-{cohort}-corsiv-{date}), so the accepted manuscript figure
## run fig-all-20261022-b is not rebuilt for one added figure. Theme, palette,
## region order and the supported / below-gate / set-aside encoding are
## Figure 3's (00_figure_theme.R; 07_figure3_repeat_repressive.R).
##
##   a  VMRs overlapping a published CoRSIV, by decile of the relative local
##      SNP contribution rank (solid: >= 1 bp overlap; dashed: within 10 kb).
##   b  The primary-model coefficient on all VMRs, without CoRSIV-overlapping
##      VMRs, and without VMRs within 10 kb of a CoRSIV, with 95% intervals from
##      the delete-one-chromosome jackknife.
##   c  Mean quiescent, LINE/L1 and H3K9me3 overlap by decile in the same three
##      VMR sets.
##
## Every number is read from the CoRSIV run's results/; nothing is refitted.
## The run records output checksums and finished_at and is not made read-only
## (PI direction 2026-12-02).

source(file.path(Sys.getenv("V2_REPO_ROOT", "."), "00_shared", "load.R"))
source(file.path(V2_ROOT, "11_integrated_manuscript_outputs", "_h", "00_figure_theme.R"))

suppressPackageStartupMessages({
    library(patchwork)
    library(scales)
})

opts <- parse_v2_args(require = c("cohort", "corsiv_run"))
cohort <- opts$cohort
SCRIPT <- "11_integrated_manuscript_outputs/_h/13_figure_corsiv_exclusion.R"
STEM <- paste0("figureS_corsiv_exclusion", if (cohort == "AA") "" else paste0("_", cohort))

src_dir <- file.path(V2_ROOT, "04_repeat_repressive_architecture", "_m", "runs",
                     opts$corsiv_run)
res <- file.path(src_dir, "results")
if (!dir.exists(res)) stop("No CoRSIV run at ", src_dir)
mf <- fread(file.path(src_dir, "manifest.tsv"), colClasses = "character")
field <- function(f) { v <- mf$value[mf$field == f]; if (length(v) == 1L) v else NA_character_ }
if (!identical(field("sensitivity"), "corsiv_exclusion")) stop(opts$corsiv_run, " is not a CoRSIV exclusion run")
if (is.na(field("finished_at")) || !nzchar(field("finished_at"))) stop(opts$corsiv_run, " has not finished")
if (!identical(field("cohort"), cohort)) stop("run cohort ", field("cohort"), " != ", cohort)

ccfg <- load_config("corsiv")
claim <- ccfg$reading_rule$claim_regions
set_aside <- load_config("repeat_annotations")$interpretation$technically_confounded_regions

OUTCOME_LABELS <- c(quiescent_frac = "Quiescent", line_l1_frac = "LINE/L1",
                    h3k9me3_frac = "H3K9me3", accessible_frac = "Accessible",
                    h3k27ac_frac = "H3K27ac", atac_union_frac = "ATAC (union)")
SET_LABELS <- c(all = "All VMRs",
                exclude_corsiv_overlap = "Excluding CoRSIV overlap",
                exclude_corsiv_10kb = "Excluding ±10 kb of a CoRSIV")
SET_COLORS <- setNames(c(PAL_CHARCOAL, PAL_POS, PAL_NEG), unname(SET_LABELS))
STATUS_SHAPES <- c(supported = 16, below_gate = 21, set_aside = 16)
STATUS_ALPHA  <- c(supported = 1, below_gate = 1, set_aside = 0.35)

## Figure 3's three states, from the CoRSIV config's claim regions: a region
## outside an outcome's claim is below gate, caudate LINE/L1 is set aside.
status_of <- function(outcome, region) {
    in_claim <- mapply(function(o, r) r %in% unlist(claim[[o]]), outcome, region)
    aside <- mapply(function(o, r) r %in% unlist(set_aside[[o]]), outcome, region)
    fifelse(aside, "set_aside", fifelse(in_claim, "supported", "below_gate"))
}

## ------------------------------------------------- a. CoRSIV overlap by decile
cen <- fread(file.path(res, "corsiv-census-by-decile.tsv"))
pa_dt <- rbind(
    cen[, .(region, decile, frac = frac_corsiv_overlap, flag = "Overlap (≥ 1 bp)")],
    cen[, .(region, decile, frac = frac_corsiv_within_window, flag = "Within 10 kb")])
pa_dt[, Region := as_region(region)]
pa_dt[, flag := factor(flag, levels = c("Overlap (≥ 1 bp)", "Within 10 kb"))]
pA <- ggplot(pa_dt, aes(decile, frac, colour = Region, linetype = flag)) +
    geom_line(linewidth = 0.55) +
    geom_point(data = pa_dt[flag == "Overlap (≥ 1 bp)"], size = 1.2) +
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    scale_linetype_manual(values = c("solid", "22"), name = "Published CoRSIV") +
    scale_x_continuous(breaks = 1:10) +
    scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, NA)) +
    labs(x = "Decile of relative local genetic influence", y = "VMRs near a CoRSIV") +
    BASE_THEME + GRID_Y + NO_TITLES +
    theme(legend.position = "right")

## ------------------------------------------------ b. full vs excluded estimates
assoc <- fread(file.path(res, "corsiv-exclusion-association.tsv"))
pb_dt <- assoc[analysis_set == "primary" & outcome %in% names(OUTCOME_LABELS) &
               is.finite(estimate)]
pb_dt[, `:=`(lo = estimate - 1.96 * se_jackknife, hi = estimate + 1.96 * se_jackknife)]
pb_dt[, status := status_of(outcome, region)]
pb_dt[, Region := as_region(region)]
## Reversed so the dodge puts "All VMRs" on top within each outcome.
pb_dt[, set := factor(SET_LABELS[vmr_set], levels = rev(unname(SET_LABELS)))]
pb_dt[, flab := factor(OUTCOME_LABELS[outcome], levels = rev(unname(OUTCOME_LABELS)))]
dodge <- position_dodge(width = 0.66)
pB <- ggplot(pb_dt, aes(estimate, flab, colour = set, alpha = status)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.4) +
    errorbar_h(aes(xmin = lo, xmax = hi), linewidth = 0.45, position = dodge) +
    geom_point(aes(shape = status), size = 1.4, fill = "white", stroke = 0.5,
               position = dodge) +
    facet_wrap(~ Region, nrow = 1) +
    scale_colour_manual(values = SET_COLORS, name = NULL, breaks = unname(SET_LABELS)) +
    scale_shape_manual(values = STATUS_SHAPES, guide = "none") +
    scale_alpha_manual(values = STATUS_ALPHA, guide = "none") +
    scale_x_continuous(breaks = c(-0.5, 0, 0.5)) +
    labs(x = "Log-odds of annotation overlap per SD of relative local genetic influence",
         y = NULL) +
    BASE_THEME + GRID_X + NO_TITLES +
    theme(legend.position = "bottom", legend.direction = "horizontal")

## ------------------------------------------------------- c. decile profiles
prof <- fread(file.path(res, "corsiv-decile-profile.tsv"))
pc_dt <- prof[outcome %in% c("quiescent_frac", "line_l1_frac", "h3k9me3_frac")]
pc_dt[, status := status_of(outcome, region)]
pc_dt[, Region := as_region(region)]
pc_dt[, set := factor(SET_LABELS[vmr_set], levels = unname(SET_LABELS))]
pc_dt[, flab := factor(OUTCOME_LABELS[outcome], levels = unname(OUTCOME_LABELS))]
pC <- ggplot(pc_dt, aes(decile, mean_frac, colour = set, alpha = status)) +
    geom_line(linewidth = 0.5) +
    geom_point(aes(shape = status), size = 1.0, fill = "white", stroke = 0.45) +
    facet_grid(flab ~ Region, scales = "free_y") +
    scale_colour_manual(values = SET_COLORS, guide = "none") +
    scale_shape_manual(values = STATUS_SHAPES, guide = "none") +
    scale_alpha_manual(values = STATUS_ALPHA, guide = "none") +
    scale_x_continuous(breaks = c(1, 5, 10)) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    labs(x = "Decile of relative local genetic influence", y = "Mean VMR overlap") +
    BASE_THEME + NO_TITLES

figure <- (pA / pB / pC) + plot_layout(heights = c(0.8, 1.1, 1.5)) +
    fig_tags() & TAG_THEME
## Render once to a throwaway file first: ggplot errors surface only when the
## plot is drawn, and the run directory below must not be left half-written.
local({
    tmp <- tempfile(fileext = ".pdf")
    ggsave(tmp, figure, width = FIG_WIDTH_FULL, height = 8.6,
           device = if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else grDevices::pdf)
    unlink(tmp)
})

## ------------------------------------------------------------------ the run
run <- new_run(module = "fig", cohort = cohort, region = "corsiv",
               module_root = file.path(V2_ROOT, "11_integrated_manuscript_outputs"),
               upstream = list(corsiv_exclusion = opts$corsiv_run),
               extra = list(figure = STEM, gating = "FALSE"))
fig_dir <- file.path(run$dir, "figures")
data_dir <- file.path(run$dir, "source_data")
code_dir <- file.path(run$dir, "code")
dir.create(code_dir, showWarnings = FALSE)
invisible(file.copy(file.path(V2_ROOT, SCRIPT), code_dir))

write_source_data(pa_dt[, .(region, decile, flag, frac)], paste0(STEM, "_a"),
                  opts$corsiv_run, "results/corsiv-census-by-decile.tsv", SCRIPT,
                  "frac_corsiv_overlap and frac_corsiv_within_window by decile", data_dir)
write_source_data(pb_dt[, .(region, outcome, vmr_set, n, estimate, se_jackknife,
                            p_jackknife, lo, hi, status)], paste0(STEM, "_b"),
                  opts$corsiv_run, "results/corsiv-exclusion-association.tsv", SCRIPT,
                  "analysis_set == primary; 95% interval = estimate +/- 1.96 jackknife SE",
                  data_dir)
write_source_data(pc_dt[, .(region, outcome, vmr_set, decile, mean_frac, n, status)],
                  paste0(STEM, "_c"), opts$corsiv_run, "results/corsiv-decile-profile.tsv",
                  SCRIPT, "quiescent, LINE/L1, H3K9me3", data_dir)

save_figure(figure, STEM, width = FIG_WIDTH_FULL, height = 8.6, fig_dir = fig_dir)
writeLines(capture.output(sessionInfo()), file.path(run$dir, "session-info.txt"))

outs <- setdiff(list.files(run$dir, recursive = TRUE, full.names = TRUE, all.files = TRUE),
                file.path(run$dir, c("manifest.tsv", "output_checksums.tsv")))
sums <- data.table(file = sub(paste0("^", run$dir, "/"), "", outs),
                   sha256 = vapply(outs, file_sha256, character(1)),
                   bytes = vapply(outs, function(f) as.character(file.info(f)$size), character(1)))
write_atomic(sums, file.path(run$dir, "output_checksums.tsv"))
append_manifest(run, list(finished_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                          n_output_files = nrow(sums), sealed = "FALSE"))
cat(run$run_id, "\n", sep = "")
