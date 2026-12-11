#### 11 / Figure 3: repeat-rich and repressive chromatin architecture ####
##
## AGENTS.md 11 assigns Figure 3 "LINE/L1, H3K9me3, quiescent chromatin,
## mappability, and cell sensitivities". Module 04 is the owning analysis
## (AGENTS.md 7.4); its accepted run IDs are resolved at build time.
##
## Panels, in rendered order (2026-12-10 redesign for Genome Research; rows
## rearranged 2026-12-11 for the LINE/L1 subfamily panel)
##   row 1
##   a  opposing chromatin associations: the primary family (quiescent,
##      H3K9me3, LINE/L1), the active-chromatin contrasts (accessible, the
##      BrainScope ATAC union, H3K27ac), the H3K27me3 control and the
##      descriptive bivalent state, on ONE axis, each role in its own facet
##   row 2
##   b  quiescent and active chromatin by decile of the rank, one y scale
##   c  H3K9me3 and LINE/L1 by decile, beside b
##   row 3
##   d  LINE/L1 by evolutionary age (older L1M, younger L1HS/L1PA) and
##      structure (fragmented, full-length), DLPFC and hippocampus, from the
##      non-gating Module 04 stage 10 run
##   e  CoRSIV overlap by decile (the non-gating Module 04 stage 12 run)
##   f  share of each claimed association retained without CoRSIVs
## Fig. S-L1 is written here as figureS_l1_subfamily: the whole stage 10 run
## (every class and region, every analysis set, the VMR counts behind each
## fit, and the three prespecified contrasts).
## Fig. S7 is written here as figureS_chromatin_sensitivity:
##   a  the matrix of every sensitivity analysis (panel c of the accepted
##      figure, with the two CoRSIV rows)
##   b  the CoRSIV exclusion forest, formerly panel b of figureS_corsiv_exclusion
##      (stage 13, run fig-AA-corsiv-20261202-b), drawn unchanged from the same
##      CoRSIV run so S7 needs no pdfLaTeX composite. That figure's census panel
##      is now Figure 3e; its decile panel is still Fig. S8.
##
## WHAT THIS FIGURE MAY AND MAY NOT SAY
## The permitted claim per outcome is read from the run's
## interpretation-claims.tsv at build time and asserted below; this header
## does not restate the counts, because a header that did went stale when
## Module 04 was reaccepted. Three properties the guards enforce:
##   * H3K9me3 is below the shared gate and is never drawn as shared;
##   * quiescent chromatin is shared across all regions it is required in;
##   * LINE/L1 in caudate is SET ASIDE as technically confounded -- not a
##     null, not a failure to replicate, outside the claim denominator -- and
##     renders faded with an explicit mark in panels a and c and in the
##     sensitivity matrix;
##   * a region that fails its sensitivity analyses is drawn open and
##     unstarred in panels a and c, whatever its primary q.
## The seven BrainScope per-cell-type ATAC tracks are a breakdown, not a
## cell-type identification (AGENTS.md 2.3): they are carried in source data,
## outside every FDR family, and not rendered.
## Caudate is batch-confounded throughout (AGENTS.md 8.1), so no caudate-vs-
## other-region difference anywhere in this figure is attributable to region.
## Overlap is overlap: no activity, expression or retrotransposition claim
## follows from any panel here (AGENTS.md 2.3, 7.4).
##
## `outcome_role` is carried, never flattened. The BH family is three outcomes;
## accessible/H3K27ac are complementary contrasts, H3K27me3 is a specificity
## control and bivalent is descriptive. They do not share an error rate and
## must not share a panel with the BH family as if they did.
##
## Usage:
##   Rscript 07_figure3_repeat_repressive.R --cohort AA --run-id fig-all-YYYYMMDD
##   Rscript 07_figure3_repeat_repressive.R --cohort AA --run-id smoke \
##       --out-dir /path/to/draft
## The CoRSIV run is resolved from Module 04's "Accepted non-gating" table;
## --corsiv-run, if given, must name that same run.

source(file.path(Sys.getenv("V2_REPO_ROOT", "."), "00_shared", "load.R"))
source(file.path(V2_ROOT, "11_integrated_manuscript_outputs", "_h",
                 "00_figure_theme.R"))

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

SCRIPT <- "11_integrated_manuscript_outputs/_h/07_figure3_repeat_repressive.R"
PREDICTOR <- "local_snp_contribution_score_z"

## ------------------------------------------------------------- upstream
RRA <- vapply(regions, function(r)
    require_accepted_upstream("04_repeat_repressive_architecture", cohort, r)$run_id,
    character(1))
rra_dir <- function(r) file.path(V2_ROOT, "04_repeat_repressive_architecture",
                                 "_m", "runs", RRA[[r]], "results")

## The claim table and the cross-region association table live on the GATE HOST
## (the caudate run), not on each region's own run. Reading them per region
## would silently give three copies of the caudate view.
GATE_HOST <- "caudate"
claims <- fread(file.path(rra_dir(GATE_HOST), "interpretation-claims.tsv"))
assoc  <- fread(file.path(rra_dir(GATE_HOST), "association-results-all-regions.tsv"))

## -------------------------------------------------------------- guards
##
## A figure must not be able to assert more than the accepted decision allows,
## so the contract is checked here rather than trusted to the panel code.
banned <- intersect(c("h2_en_calibrated", "r_squared_cv", "h2_unscaled"),
                    names(assoc))
if (length(banned) > 0) {
    stop("Retired quantity in the Module 04 contract: ",
         paste(banned, collapse = ", "), ".")
}
if (!setequal(unique(assoc$region), regions)) {
    stop("association-results-all-regions.tsv covers ",
         paste(unique(assoc$region), collapse = "/"), ", not all three regions.")
}

## Ordered strongest-claim-first, and this order is used in EVERY panel: a's
## y-axis, c's facets and d's facets. Panels that rank the same three outcomes
## differently make a reader re-learn the figure at each row.
BH_FAMILY <- c("quiescent_frac", "h3k9me3_frac", "line_l1_frac")
stopifnot(setequal(claims$outcome, BH_FAMILY))
stopifnot(setequal(
    unique(assoc[outcome %in% BH_FAMILY, outcome_role]), "bh_family"))

## LINE/L1 in caudate is SET ASIDE, not null. If that ever stops being true the
## panel's encoding is wrong and the figure must stop rather than quietly
## promote caudate into the claim.
l1 <- claims[outcome == "line_l1_frac"]
SET_ASIDE <- trimws(strsplit(l1$regions_excluded, ",")[[1]])
SET_ASIDE <- SET_ASIDE[nzchar(SET_ASIDE)]
if (!identical(SET_ASIDE, "caudate")) {
    stop("Module 04 no longer sets caudate aside for LINE/L1 (regions_excluded = '",
         l1$regions_excluded, "'). Figure 3 encodes that exclusion explicitly; ",
         "re-read the accepted claim before rebuilding.")
}
stopifnot(l1$regions_eligible == 2L, l1$regions_surviving == 2L)

## H3K9me3 is below the shared gate. Never rendered as a 3/3 result.
h9 <- claims[outcome == "h3k9me3_frac"]
stopifnot(h9$regions_surviving < h9$regions_required)
qu <- claims[outcome == "quiescent_frac"]
stopifnot(qu$regions_surviving == qu$regions_required)

message("[guard] claims as accepted: quiescent ", qu$regions_surviving, "/",
        qu$regions_required, "; h3k9me3 ", h9$regions_surviving, "/",
        h9$regions_required, " (below gate); line_l1 ", l1$regions_surviving,
        "/", l1$regions_eligible, ", caudate set aside")

## ------------------------------------------------------------- labelling
OUTCOME_LABELS <- c(
    quiescent_frac  = "Quiescent",
    h3k9me3_frac    = "H3K9me3",
    line_l1_frac    = "LINE/L1",
    accessible_frac = "Accessible",
    atac_union_frac = "ATAC (union)",
    h3k27ac_frac    = "H3K27ac",
    h3k27me3_frac   = "H3K27me3",
    bivalent_frac   = "Bivalent")

## Kept short for the same reason as OUTCOME_LABELS: patchwork sizes the whole
## column's left margin from the longest axis label in it. The full analysis-set
## names are in the source data.
SET_LABELS <- c(
    primary                 = "Primary",
    high_mappability        = "High mappability",
    exclude_segdups         = "No segdups",
    adjust_cell_composition = "MuSiC adjusted",
    adjust_cell_composition_scmd = "scMD adjusted",
    low_cell_composition    = "Low cell content",
    exclude_corsiv_overlap  = "No CoRSIVs",
    exclude_corsiv_10kb     = "No CoRSIVs \u00b110 kb")
CORSIV_SETS <- c("exclude_corsiv_overlap", "exclude_corsiv_10kb")

prep <- function(dt) {
    d <- copy(dt)
    d[, region := as_region(region)]
    ## `label` orders a DISCRETE Y AXIS, where the first level sits at the
    ## bottom, so it is reversed. `flab` orders FACETS left to right, so it is
    ## not. Both come from the same OUTCOME_LABELS order.
    d[, label := factor(OUTCOME_LABELS[outcome],
                        levels = rev(unname(OUTCOME_LABELS)))]
    d[, flab := factor(OUTCOME_LABELS[outcome], levels = unname(OUTCOME_LABELS))]
    d[, `:=`(lo = estimate - 1.96 * se, hi = estimate + 1.96 * se)]
    d[]
}

## ------------------------------------------- per-region gate status
##
## The claim table carries one logical column per region: did this outcome
## survive every sensitivity analysis there. A primary-model q below 0.05 is
## not that, and a region that fails its sensitivities must not be drawn as if
## it had passed -- caudate H3K9me3 has primary q 0.042 and fails high
## mappability and both composition arms. Three states for the primary
## outcomes, one encoding in every panel that draws them by region:
##   supported   filled point, significance stars;
##   below_gate  open point, no stars -- estimated, not counted;
##   set_aside   faded, with a cross -- outside the claim denominator.
## Outcomes outside the primary family carry `other` and are drawn filled.
## Panel a stars the active-chromatin contrasts from a q computed in this
## builder (see there); the control and descriptive rows are never starred.
stopifnot(all(regions %in% names(claims)))
region_status <- function(outcome, region_key) {
    sup <- mapply(function(o, r) isTRUE(as.logical(claims[outcome == o][[r]])),
                  outcome, region_key, USE.NAMES = FALSE)
    fifelse(!(outcome %in% BH_FAMILY), "other",
    fifelse(outcome == "line_l1_frac" & region_key %in% SET_ASIDE, "set_aside",
            fifelse(sup, "supported", "below_gate")))
}
STATUS_SHAPES <- c(supported = 16, below_gate = 21, set_aside = 16, other = 16)
STATUS_ALPHA  <- c(supported = 1, below_gate = 1, set_aside = 0.35, other = 1)
STATUS_LINES  <- c(supported = "solid", below_gate = "22", set_aside = "22",
                   other = "solid")

FIG3 <- paste0("figure3_repeat_repressive_architecture",
               if (cohort == "AA") "" else paste0("_", cohort))
FIGS_SENS <- paste0("figureS_chromatin_sensitivity",
                    if (cohort == "AA") "" else paste0("_", cohort))
FIGS_L1 <- paste0("figureS_l1_subfamily",
                  if (cohort == "AA") "" else paste0("_", cohort))
FIGS_SHARED <- paste0("figureS_shared_unique",
                      if (cohort == "AA") "" else paste0("_", cohort))

## ------------------------ a. opposing chromatin associations, one common axis
##
## 2026-12-10 redesign: the primary outcomes and the active-chromatin
## contrasts were two forests on two axes, which hid the result the figure is
## about -- the same rank runs one way for quiescent and repeat-rich chromatin
## and the other way for active chromatin. They now share one axis. Role is
## still carried, never flattened: each role is its own facet, and each
## starred family is adjusted on its own. The outcomes do not share an error
## rate and the panel does not imply that they do.
OTHER <- c("accessible_frac", "atac_union_frac", "h3k27ac_frac", "h3k27me3_frac",
           "bivalent_frac")
fa <- assoc[analysis_set == "primary" & predictor == PREDICTOR &
            outcome %in% c(BH_FAMILY, OTHER)]
fa[, status := region_status(outcome, region)]
fa <- prep(fa)
## Active-chromatin stars (PI, 2026-12-10). Module 04 adjusts only the
## primary family, by BH within each region over its three outcomes, and keeps
## a nominal HC3 p for every other outcome. The three active-chromatin
## contrasts are adjusted here the same way, as a family of their own, and the
## procedure must first reproduce the primary family's stored q. Their stars
## do not depend on that choice: a Bonferroni over all 24 fits in the panel
## gives the same stars, and the build stops if it ever does not. The H3K27me3
## control and the descriptive bivalent state stay unstarred.
ACTIVE <- c("accessible_frac", "atac_union_frac", "h3k27ac_frac")
stopifnot(all(ACTIVE %in% OTHER), all(is.na(fa[outcome %in% ACTIVE, q])))
q_chk <- fa[outcome %in% BH_FAMILY, .(q, q_fig = p.adjust(p, "BH")), by = region]
if (!q_chk[, all(abs(q_fig - q) <= 1e-9 * q)]) {
    stop("BH within region no longer reproduces Module 04's primary-family q; ",
         "the active-chromatin q would not be computed the same way.")
}
fa[outcome %in% ACTIVE, q := p.adjust(p, "BH"), by = region]
fa[, q_source := fifelse(outcome %in% BH_FAMILY, "module_04",
                 fifelse(outcome %in% ACTIVE, "figure_bh_active_family",
                         NA_character_))]
fa[, stars := fifelse(status == "supported" | outcome %in% ACTIVE,
                      sig_stars(q), "")]
stopifnot(fa[outcome %in% ACTIVE, all(stars == sig_stars(pmin(1, p * nrow(fa))))])
fa[, mark := fifelse(status == "set_aside", "\u2715", "")]
## Strips name the biology, not the testing family (PI, 2026-12-10). The
## H3K27me3 control and the descriptive bivalent state keep facets of their
## own, so the families stay visibly separate, but carry no strip text; the
## legend names them. Their labels are distinct blanks so they stay two facets.
ROLE_LABELS <- c(bh_family = "Quiescent and\nrepeat-associated",
                 complementary_contrast = "Active\nchromatin",
                 complementary_contrast_independent_assay = "Active\nchromatin",
                 specificity_control = " ",
                 descriptive = "  ")
fa[, role := factor(ROLE_LABELS[outcome_role], levels = unique(unname(ROLE_LABELS)))]
if (anyNA(fa$role)) stop("Unlabelled Module 04 outcome_role in panel a: ",
                         paste(unique(fa[is.na(role), outcome_role]), collapse = ", "))
stopifnot(nrow(fa) == 3L * length(c(BH_FAMILY, OTHER)))
## The figure may not star a primary outcome the claim table does not support.
stopifnot(fa[stars != "", all(status == "supported" | outcome %in% ACTIVE)])
stopifnot(identical(fa[status == "set_aside", as.character(region)],
                    unname(REGION_LABELS[SET_ASIDE])))

## Every dodged layer is grouped by region alone. The marks are text over the
## FULL table, blank where they do not apply, so they ride the same dodge as
## their point; a layer drawn from a one-row subset is dodged on its own and
## lands on the centre row -- which once put the caudate cross on DLPFC.
DODGE <- position_dodge(width = 0.66)
XA <- max(abs(c(fa$lo, fa$hi)), na.rm = TRUE)
pA <- ggplot(fa, aes(estimate, label, colour = region, group = region,
                     alpha = status)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi), position = DODGE, linewidth = 0.42) +
    geom_point(aes(shape = status), size = 1.6, fill = "white", stroke = 0.6,
               position = DODGE) +
    ## Stars sit past the upper interval end, never on the interval line.
    geom_text(aes(x = hi, label = stars), position = DODGE,
              hjust = -0.25, vjust = 0.75, size = 2.8, show.legend = FALSE) +
    geom_text(aes(label = mark), position = DODGE, colour = PAL_CHARCOAL,
              alpha = 1, size = 3.0, show.legend = FALSE) +
    ## Strips switched to the left and left HORIZONTAL: a one-row facet has
    ## less height than a rotated two-word strip needs.
    facet_grid(role ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    scale_shape_manual(values = STATUS_SHAPES, guide = "none") +
    scale_alpha_manual(values = STATUS_ALPHA, guide = "none") +
    ## The direction is printed on the top axis so the two halves of the panel
    ## read as opposite associations before the reader finds the zero line.
    scale_x_continuous(limits = c(-XA, XA) * 1.08,
                       breaks = scales::pretty_breaks(n = 5),
                       sec.axis = dup_axis(name = NULL,
                                           breaks = c(-0.5, 0.5) * XA,
                                           labels = c("\u2190 less overlap",
                                                      "more overlap \u2192"))) +
    ## Heading and key as the PI edited the 2026-12-10 draft by hand: the star
    ## key is spelled out in the legend, not under the panel.
    labs(x = paste("Log-odds of overlap", LAB_PER_SD), y = NULL,
         caption = paste0("\u25cb not robust in every sensitivity analysis   ",
                          "\u2715 caudate LINE/L1, not interpreted")) +
    BASE_THEME + GRID_Y + KEY_THEME +
    panel_heading("Chromatin and repeat associations") +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0),
          strip.placement = "outside",
          strip.text.y.left = element_text(angle = 0, face = "bold", size = 8,
                                           hjust = 1),
          axis.ticks.x.top = element_blank(), axis.line.x.top = element_blank(),
          axis.text.x.top = element_text(colour = "grey35", size = 7.5))
legend_note(run_dir, FIG3, "a", paste0(
    "Log-odds of overlap per SD of relative local genetic influence, primary ",
    "model, HC3 95% CIs, on one axis for every annotation. Stars give the ",
    "primary-model q of the three primary outcomes and are shown only where the ",
    "estimate held in every sensitivity analysis in that region. Open circle: ",
    "caudate H3K9me3, not robust to the high-mappability and cell-composition ",
    "analyses. Faded with a cross: caudate LINE/L1, not interpreted because ",
    "GC-dependent coverage in the caudate batch is related to the score; not a ",
    "null result. The active-chromatin contrasts are a separate family: their ",
    "stars give q from BH adjustment within each region over the three ",
    "active-chromatin annotations, the procedure used for the primary family. ",
    "The H3K27me3 (Polycomb) specificity control and the descriptive bivalent ",
    "state are outside both families, each in its own block, and are not ",
    "starred; these two blocks carry no label in the artwork."))

## --------------------------------------------- decile profiles, panels b and c
##
## Deciles of the rank, not a threshold: local genetic influence is continuous,
## and the deciles are a descriptive view of the same quantity panel a models.
## The value is the MEAN FRACTION OF VMR LENGTH overlapping the annotation (the
## *_frac outcome panel a models), not the share of VMRs with any overlap.
feat <- rbindlist(lapply(regions, function(r) {
    d <- fread(file.path(rra_dir(r), "vmr-features.tsv"))
    d[, region := r][]
}), fill = TRUE)
feat[, region_key := region]
feat[, region := as_region(region)]
feat[, decile := cut(local_snp_contribution_score, breaks = seq(0, 1, 0.1),
                     labels = 1:10, include.lowest = TRUE)]

decile_profile <- function(outcomes) {
    g <- melt(feat[!is.na(decile)],
              id.vars = c("region", "region_key", "decile"),
              measure.vars = outcomes, variable.name = "outcome", value.name = "frac")
    g <- g[is.finite(frac), .(mean_frac = mean(frac), n = .N),
           by = .(region, region_key, decile, outcome)]
    g[, outcome := as.character(outcome)]
    g[, flab := factor(OUTCOME_LABELS[outcome], levels = unname(OUTCOME_LABELS[outcomes]))]
    ## Drawn at full weight, caudate LINE/L1 -- set aside, primary estimate
    ## +0.016 -- was the steepest line in the panel and read as the strongest
    ## LINE/L1 result in the figure; the profiles carry panel a's status.
    g[, status := region_status(outcome, region_key)]
    g[, region_key := NULL]
    g[order(region, outcome, decile)]
}
PROFILE_B <- c("quiescent_frac", "accessible_frac", "h3k27ac_frac")
PROFILE_C <- c("h3k9me3_frac", "line_l1_frac")
grad_b <- decile_profile(PROFILE_B)
grad_c <- decile_profile(PROFILE_C)
## The Roadmap/epigenome tracks (quiescent, accessible, H3K27ac, H3K9me3) are
## missing for the same ~1% of VMRs, which the reference epigenome does not
## cover; LINE/L1 is defined for every VMR. Within each group a decile must hold
## the same VMRs in every profile, so panel b's shared scale compares like with
## like. A difference would mean one annotation dropped VMRs of its own.
EPIGENOME <- c("quiescent_frac", "accessible_frac", "h3k27ac_frac", "h3k9me3_frac")
n_chk <- rbind(grad_b, grad_c)[, .(n_distinct = uniqueN(n)),
                               by = .(region, decile, epi = outcome %in% EPIGENOME)]
stopifnot(all(n_chk$n_distinct == 1L))

decile_lines <- function(g) {
    ggplot(g, aes(as.integer(decile), mean_frac, colour = region,
                  group = region, alpha = status)) +
        score_bar() +
        geom_line(aes(linetype = status), linewidth = 0.5) +
        geom_point(aes(shape = status), size = 1.1, fill = "white", stroke = 0.5) +
        scale_colour_manual(values = REGION_COLORS, guide = "none") +
        scale_shape_manual(values = STATUS_SHAPES, guide = "none") +
        scale_alpha_manual(values = STATUS_ALPHA, guide = "none") +
        scale_linetype_manual(values = STATUS_LINES, guide = "none") +
        scale_x_continuous(breaks = DECILE_BREAKS) +
        scale_y_continuous(labels = percent_format(accuracy = 1)) +
        labs(x = LAB_SCORE_DECILE, y = "Mean fraction of\nVMR length") +
        BASE_THEME + DECILE_AXIS_THEME
}

## b. One shared y axis, so the quiescent rise and the active-chromatin fall
## are read against each other on the same scale.
pB <- decile_lines(grad_b) +
    facet_wrap(~ flab, nrow = 1) +
    expand_limits(y = 0) +
    panel_heading("Chromatin overlap")
legend_note(run_dir, FIG3, "b", paste0(
    "Mean fraction of VMR length overlapping each annotation by decile of ",
    "relative local genetic influence; descriptive, no test. Accessible is the ",
    "Roadmap 15-state union of TssA, TssAFlnk, EnhG and Enh."))

## c. Repeat-rich and heterochromatin marks, each on its own scale. Drawn
## beside b since 2026-12-11, so b's y title serves both.
pC <- decile_lines(grad_c) +
    facet_wrap(~ flab, nrow = 1, scales = "free_y") +
    labs(y = NULL) +
    panel_heading("Repeats and heterochromatin")
legend_note(run_dir, FIG3, "c", paste0(
    "As in b, encoded as in a. Dashed with open points: caudate H3K9me3. Dashed ",
    "and faded: caudate LINE/L1, not interpreted."))

## ----------------------------------------- d. LINE/L1 age and structure
##
## The non-gating Module 04 stage 10 run splits line_l1_frac by RepeatMasker
## subfamily age and by completeness, with the classes and contrasts fixed in
## config/l1_subfamilies.yml (PI-locked) before anything was fitted. It is
## resolved like the CoRSIV run below, from the README's "Accepted non-gating"
## table by its `sensitivity` field, and must have been fitted on exactly the
## accepted cells read above. Every row is outside the BH family
## (gating = FALSE), so nothing here is starred.
##
## Intervals are estimate +/- 1.96 delete-one-chromosome jackknife SE, the
## inference the stage reports and the supplementary table's p uses, not the
## HC3 interval of panel a.
ng1 <- read_accepted_nongating_runs("04_repeat_repressive_architecture")
ng1 <- ng1[sensitivity == "line_l1_subfamily_resolution"]
if (nrow(ng1) != 1L) {
    stop("Expected one accepted non-gating line_l1_subfamily_resolution run in ",
         "Module 04, found ", nrow(ng1), ".")
}
l1_run <- ng1$run_id
ldir <- file.path(V2_ROOT, "04_repeat_repressive_architecture", "_m", "runs", l1_run)
lmf <- fread(file.path(ldir, "manifest.tsv"), colClasses = "character")
lfield <- function(f) { v <- lmf$value[lmf$field == f]; if (length(v) == 1L) v else NA_character_ }
if (!identical(lfield("sensitivity"), "line_l1_subfamily_resolution")) {
    stop(l1_run, " is not a LINE/L1 subfamily run")
}
if (is.na(lfield("finished_at")) || !nzchar(lfield("finished_at"))) stop(l1_run, " has not finished")
if (!identical(lfield("cohort"), cohort)) stop(l1_run, " is cohort ", lfield("cohort"), ", not ", cohort)
if (!identical(lfield("gating"), "FALSE")) stop(l1_run, " is not recorded as non-gating")
for (r in regions) {
    if (!identical(lfield(paste0("upstream_repeat_architecture_", r)), RRA[[r]])) {
        stop(l1_run, " was fitted on ", lfield(paste0("upstream_repeat_architecture_", r)),
             " in ", r, ", not on the accepted cell ", RRA[[r]])
    }
}
## Run outputs are not in git; a checkout without them stops here rather than
## drawing an empty panel.
lres <- function(f) {
    p <- file.path(ldir, "results", f)
    if (!file.exists(p)) {
        stop("Missing ", p, ". Copy ", l1_run, "/results from the project root ",
             "on Quest before building Figure 3.")
    }
    fread(p)
}
l1a <- lres("l1-subfamily-association.tsv")
l1c <- lres("l1-subfamily-contrasts.tsv")
l1r <- lres("l1-subfamily-reading.tsv")
stopifnot(all(l1a$gating %in% c(FALSE, "FALSE")),
          all(l1a$predictor == PREDICTOR),
          setequal(paste(l1a$region, l1a$source_run_id), paste(names(RRA), unname(RRA))))

l1cfg <- load_config("l1_subfamilies")
L1_CLASS <- c(
    l1_old_frac               = "Older L1M",
    l1_intermediate_frac      = "Intermediate L1P/L1PB",
    l1_young_frac             = "Younger L1HS/L1PA",
    l1_fragment_frac          = "Fragmented",
    l1_full_length_frac       = "Full-length",
    l1_retains_5prime_frac    = "Retains 5′ end",
    l1_young_fragment_frac    = "Fragmented",
    l1_young_full_length_frac = "Full-length")
L1_GROUP <- c(
    l1_old_frac = "Age", l1_intermediate_frac = "Age", l1_young_frac = "Age",
    l1_fragment_frac = "Structure", l1_full_length_frac = "Structure",
    l1_retains_5prime_frac = "Structure",
    l1_young_fragment_frac = "Younger\nL1 only",
    l1_young_full_length_frac = "Younger\nL1 only")
stopifnot(setequal(names(L1_CLASS), names(l1cfg$outcomes)),
          setequal(unique(l1a$outcome), names(L1_CLASS)))
## The y axis is discrete and reads bottom-up, so the order is reversed. The
## factor is on the outcome code, because "Fragmented" and "Full-length" each
## name two outcomes (all L1, and younger L1 only) in different facets;
## l1_axis prints the label.
l1_prep <- function(d) {
    d <- copy(d)
    d[, region_key := region]
    d[, Region := as_region(region)]
    d[, `:=`(lo = estimate - 1.96 * se_jackknife, hi = estimate + 1.96 * se_jackknife)]
    d[, cls := factor(outcome, levels = rev(names(L1_CLASS)))]
    d[, grp := factor(L1_GROUP[outcome], levels = unique(unname(L1_GROUP)))]
    d[, status := fifelse(region_key %in% SET_ASIDE, "set_aside", "supported")]
    d[, mark := fifelse(status == "set_aside" & is.finite(estimate), "✕", "")]
    d[]
}
l1_axis <- scale_y_discrete(labels = function(x) unname(L1_CLASS[x]))

## Caudate is set aside here exactly as it is for line_l1_frac; the stage
## carries that flag per row, and the two must agree.
aside_l1 <- unique(l1a[set_aside_from_claim %in% c(TRUE, "TRUE"), region])
if (!identical(sort(aside_l1), sort(SET_ASIDE))) {
    stop(l1_run, " sets aside ", paste(aside_l1, collapse = ", "),
         "; Module 04's claim sets aside ", paste(SET_ASIDE, collapse = ", "))
}
## Panel d and the Results sentence say the classes do not differ. The
## prespecified reading rule decides that; if any contrast is ever read
## "consistent", the panel's message is wrong and the build stops.
stopifnot(setequal(l1r$contrast, names(l1cfg$contrasts)))
if (!all(l1r$reading == "not_consistent")) {
    stop("A LINE/L1 subfamily contrast now reads consistent (",
         paste(l1r[reading != "not_consistent", contrast], collapse = ", "),
         "); re-read panel d and its Results sentence before rebuilding.")
}

L1_MAIN <- c("l1_old_frac", "l1_young_frac", "l1_fragment_frac", "l1_full_length_frac")
d1 <- l1_prep(l1a[analysis_set == "primary" & outcome %in% L1_MAIN &
                  !(region %in% SET_ASIDE)])
stopifnot(nrow(d1) == 2L * length(L1_MAIN),
          d1[, all(is.finite(estimate) & is.finite(se_jackknife))])
L1_DODGE <- position_dodge(width = 0.6)
pD <- ggplot(d1, aes(estimate, cls, colour = Region, group = Region)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi), position = L1_DODGE, linewidth = 0.42) +
    geom_point(size = 1.6, position = L1_DODGE) +
    ## Group strips above each block, not beside it: in a third of the page
    ## width, left-hand strips left the intervals under an inch.
    facet_wrap(~ grp, ncol = 1, scales = "free_y") +
    l1_axis +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_x_continuous(breaks = c(0, 0.3, 0.6)) +
    labs(x = "Log-odds of overlap per SD", y = NULL) +
    BASE_THEME + GRID_Y + panel_heading("LINE/L1 age and structure") +
    theme(strip.text = element_text(face = "bold", size = 8, hjust = 0),
          axis.title.x = element_text(hjust = 1))
legend_note(run_dir, FIG3, "d", paste0(
    "LINE/L1 overlap split by RepeatMasker subfamily age (older, mammalian-wide ",
    "L1M; younger, primate-specific L1HS/L1PA) and by structure (full-length: ",
    "the alignment covers at least 90% of a consensus of at least 5.5 kb; ",
    "otherwise fragmented), in DLPFC and hippocampus. Log-odds of overlap per SD ",
    "of relative local genetic influence, primary model, with 95% intervals from ",
    "the delete-one-chromosome jackknife. Overlapping intervals are not a test ",
    "of a difference; the prespecified contrasts are in the supplement, with ",
    "caudate, the intermediate class and the sensitivity analyses (", l1_run, ")."))

## -------------------------- supplementary: the whole LINE/L1 subfamily run
##
## a every class in every region, primary model; b the three prespecified
## contrasts; c every analysis set; d the VMRs behind each fit. Caudate is
## drawn faded with a cross throughout, as in Figure 3a.
L1_SETS <- c("primary", "high_mappability", "exclude_segdups", "adjust_cell_composition")
stopifnot(setequal(unlist(l1cfg$analysis_sets), L1_SETS),
          setequal(unique(l1a$analysis_set), L1_SETS))
L1_SET_COLORS <- setNames(c(PAL_CHARCOAL, PAL_POS, PAL_NEG, "#C51B7D"),
                          unname(SET_LABELS[L1_SETS]))
L1_SET_SHAPES <- setNames(c(16, 17, 15, 18), unname(SET_LABELS[L1_SETS]))
MIN_L1 <- as.integer(l1cfg$min_vmrs_overlapping)
L1_ALPHA <- c(supported = 1, set_aside = 0.35)
L1_STRIP <- theme(strip.placement = "outside",
                  strip.text.y.left = element_text(angle = 0, face = "bold",
                                                   size = 8, hjust = 1))
LAB_L1_X <- paste("Log-odds of overlap", LAB_PER_SD)

## a. Primary model, every class, three regions.
sa <- l1_prep(l1a[analysis_set == "primary"])
stopifnot(nrow(sa) == 3L * length(L1_CLASS), sa[, all(is.finite(estimate))])
SA_DODGE <- position_dodge(width = 0.7)
pL1a <- ggplot(sa, aes(estimate, cls, colour = Region, group = Region, alpha = status)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi), position = SA_DODGE, linewidth = 0.42) +
    geom_point(size = 1.5, position = SA_DODGE) +
    geom_text(aes(label = mark), position = SA_DODGE, colour = PAL_CHARCOAL,
              alpha = 1, size = 2.6, show.legend = FALSE) +
    facet_grid(grp ~ ., scales = "free_y", space = "free_y", switch = "y") +
    l1_axis +
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    scale_alpha_manual(values = L1_ALPHA, guide = "none") +
    labs(x = LAB_L1_X, y = NULL,
         caption = "✕ caudate, not interpreted") +
    BASE_THEME + GRID_Y + KEY_THEME + NO_TITLES + L1_STRIP +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))
legend_note(run_dir, FIGS_L1, "a", paste0(
    "Every LINE/L1 class in every region, primary model: log-odds of overlap per ",
    "SD of relative local genetic influence with 95% intervals from the ",
    "delete-one-chromosome jackknife. Intermediate is every other L1 subfamily ",
    "(L1P1-5, L1PB, L1PREC2). Retains 5' end: the alignment starts within the ",
    "first 100 bp of the consensus (descriptive). Younger L1 only: the younger ",
    "class split by structure, which separates structure from age because most ",
    "full-length elements are young. Faded with a cross: caudate, not ",
    "interpreted, because GC-dependent coverage in the caudate sequencing batch ",
    "is related to the score; there younger (negative) and older (positive) L1 ",
    "slopes cancel in the all-L1 estimate (", l1_run, ")."))

## b. The three prespecified contrasts, joint jackknife.
CON_LABELS <- c(young_minus_old = "Younger − older",
                full_length_minus_fragment = "Full-length − fragmented",
                young_full_length_minus_young_fragment = "Younger L1: full-length\n− fragmented")
stopifnot(setequal(unique(l1c$contrast), names(CON_LABELS)))
sb <- copy(l1c[analysis_set == "primary"])
stopifnot(nrow(sb) == 3L * length(CON_LABELS), sb[, all(is.finite(difference))])
sb[, region_key := region]
sb[, Region := as_region(region)]
sb[, `:=`(lo = difference - 1.96 * se_joint_jackknife,
          hi = difference + 1.96 * se_joint_jackknife)]
sb[, con := factor(CON_LABELS[contrast], levels = rev(unname(CON_LABELS)))]
sb[, status := fifelse(region_key %in% SET_ASIDE, "set_aside", "supported")]
sb[, mark := fifelse(status == "set_aside", "✕", "")]
pL1b <- ggplot(sb, aes(difference, con, colour = Region, group = Region, alpha = status)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi), position = SA_DODGE, linewidth = 0.42) +
    geom_point(size = 1.5, position = SA_DODGE) +
    geom_text(aes(label = mark), position = SA_DODGE, colour = PAL_CHARCOAL,
              alpha = 1, size = 2.6, show.legend = FALSE) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_alpha_manual(values = L1_ALPHA, guide = "none") +
    labs(x = "Difference in log-odds per SD", y = NULL) +
    BASE_THEME + GRID_Y + NO_TITLES
legend_note(run_dir, FIGS_L1, "b", paste0(
    "The three prespecified contrasts, each a difference of slopes on the same ",
    "VMRs, primary model, with 95% intervals from the joint delete-one-chromosome ",
    "jackknife. By the reading rule fixed before fitting (p < 0.05 with the same ",
    "sign in DLPFC and hippocampus, and the sign kept under high mappability), ",
    "none is consistent. Caudate, faded with a cross, is not interpreted (",
    l1_run, ")."))

## c. Every analysis set. A class with fewer than MIN_L1 overlapping VMRs in a
## set was not fitted and is not drawn; panel d shows which.
sc <- l1_prep(l1a)
sc[, set := factor(SET_LABELS[analysis_set], levels = unname(SET_LABELS[L1_SETS]))]
sc[, fitted := is.finite(estimate)]
stopifnot(sc[fitted == FALSE, all(note == "insufficient_overlap")],
          sc[fitted == FALSE, all(n_vmrs_overlapping < MIN_L1)])
SC_DODGE <- position_dodge(width = 0.75)
pL1c <- ggplot(sc[fitted == TRUE], aes(estimate, cls, colour = set, shape = set,
                                       group = set, alpha = status)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi), position = SC_DODGE, linewidth = 0.4) +
    geom_point(size = 1.3, position = SC_DODGE) +
    facet_grid(grp ~ Region, scales = "free_y", space = "free_y", switch = "y") +
    l1_axis +
    scale_colour_manual(values = L1_SET_COLORS, name = NULL, drop = FALSE) +
    scale_shape_manual(values = L1_SET_SHAPES, name = NULL, drop = FALSE) +
    scale_alpha_manual(values = L1_ALPHA, guide = "none") +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 4)) +
    labs(x = LAB_L1_X, y = NULL) +
    BASE_THEME + GRID_Y + NO_TITLES + L1_STRIP +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0),
          strip.text.x = element_text(face = "bold", size = 9),
          panel.spacing.x = unit(0.5, "cm"))
legend_note(run_dir, FIGS_L1, "c", paste0(
    "Each class under each analysis set: the primary model; VMRs with mean ",
    "mappability at least ",
    load_config("repeat_annotations")$sensitivities$high_mappability$min_mappability,
    " (high mappability); VMRs not overlapping a segmental duplication; and the ",
    "primary model adjusted for MuSiC cell composition. 95% jackknife intervals. ",
    "A class overlapping fewer than ", MIN_L1, " VMRs in a set was not fitted ",
    "and is not drawn (d); under high mappability that leaves only the older and ",
    "fragmented classes. Caudate faded (", l1_run, ")."))

## d. The VMRs behind each fit.
sd_n <- copy(sc)
sd_n[, n_lab := format(n_vmrs_overlapping, big.mark = ",", trim = TRUE)]
pL1d <- ggplot(sd_n, aes(set, cls)) +
    geom_tile(aes(fill = fitted), colour = "white", linewidth = 0.6) +
    geom_text(aes(label = n_lab, colour = fitted,
                  fontface = fifelse(fitted, "plain", "italic")),
              size = 2.3, show.legend = FALSE) +
    facet_grid(grp ~ Region, scales = "free_y", space = "free_y", switch = "y") +
    l1_axis +
    scale_fill_manual(values = c(`TRUE` = "grey90", `FALSE` = "white"),
                      labels = c(`TRUE` = "Fitted",
                                 `FALSE` = paste0("Not fitted (< ", MIN_L1, " VMRs)")),
                      breaks = c("TRUE", "FALSE"), name = NULL) +
    scale_colour_manual(values = c(`TRUE` = "grey10", `FALSE` = "grey55"), guide = "none") +
    scale_x_discrete(expand = expansion(0)) +
    labs(x = NULL, y = NULL) +
    BASE_THEME + NO_TITLES + L1_STRIP +
    theme(legend.position = "bottom", legend.key = element_rect(colour = "grey70"),
          panel.grid = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1, size = 7.5),
          strip.text.x = element_text(face = "bold", size = 9),
          panel.spacing.x = unit(0.5, "cm"))
legend_note(run_dir, FIGS_L1, "d", paste0(
    "Number of VMRs overlapping each class in each analysis set and region; ",
    "grey tiles were fitted, open tiles in italics fell under the ", MIN_L1,
    "-VMR floor and were not (", l1_run, ")."))

## ------------- supplementary: shared and non-shared VMRs (s-shared-unique table)
##
## The non-gating Module 04 split run refits the primary model on the VMRs a
## region shares with BOTH other regions (>= 1 bp overlap with a VMR in each)
## and on the rest, and tests not-shared minus shared with the joint
## delete-one-chromosome jackknife. Resolved like the runs above.
##
## Drawn: the two primary outcomes the PI asked to contrast (quiescent,
## accessible) beside the two repeat-associated ones (H3K9me3, LINE/L1).
## The run also fits ATAC (union) and H3K27ac in both subsets; by PI decision
## (2026-12-11) those stay in the supplementary table only. Panel b shows the
## difference for every drawn outcome, not only H3K9me3 and LINE/L1: the
## quiescent and accessible differences are also nonzero, and leaving them out
## would read as if only the repeat-associated outcomes differed. What sets
## the two pairs apart is panel a: only H3K9me3 and LINE/L1 are near zero in
## shared VMRs.
ng2 <- read_accepted_nongating_runs("04_repeat_repressive_architecture")
ng2 <- ng2[sensitivity == "shared_vs_region_unique_vmrs"]
if (nrow(ng2) != 1L) {
    stop("Expected one accepted non-gating shared_vs_region_unique_vmrs run in ",
         "Module 04, found ", nrow(ng2), ".")
}
split_run <- ng2$run_id
sdir <- file.path(V2_ROOT, "04_repeat_repressive_architecture", "_m", "runs", split_run)
smf <- fread(file.path(sdir, "manifest.tsv"), colClasses = "character")
sfield <- function(f) { v <- smf$value[smf$field == f]; if (length(v) == 1L) v else NA_character_ }
if (!identical(sfield("sensitivity"), "shared_vs_region_unique_vmrs")) {
    stop(split_run, " is not the shared/region-unique split")
}
if (is.na(sfield("finished_at")) || !nzchar(sfield("finished_at"))) stop(split_run, " has not finished")
if (!identical(sfield("cohort"), cohort)) stop(split_run, " is cohort ", sfield("cohort"), ", not ", cohort)
if (!identical(sfield("gating"), "FALSE")) stop(split_run, " is not recorded as non-gating")
for (r in regions) {
    if (!identical(sfield(paste0("upstream_repeat_architecture_", r)), RRA[[r]])) {
        stop(split_run, " was fitted on ", sfield(paste0("upstream_repeat_architecture_", r)),
             " in ", r, ", not on the accepted cell ", RRA[[r]])
    }
}
sres <- function(f) {
    p <- file.path(sdir, "results", f)
    if (!file.exists(p)) {
        stop("Missing ", p, ". Copy ", split_run, "/results from the project root ",
             "on Quest before building Figure 3.")
    }
    fread(p)
}
spa <- sres("split-association.tsv")
spd <- sres("split-difference.tsv")

SPLIT_OUT <- c(quiescent_frac = "Quiescent", accessible_frac = "Accessible",
               h3k9me3_frac = "H3K9me3", line_l1_frac = "LINE/L1")
SPLIT_GRP <- c(quiescent_frac = "chromatin", accessible_frac = "chromatin",
               h3k9me3_frac = "repeat", line_l1_frac = "repeat")
SUBSETS <- c(shared_with_both = "Shared by all three regions",
             region_unique    = "Not shared by all three")
stopifnot(all(names(SPLIT_OUT) %in% spa$outcome),
          setequal(unique(spa$vmr_group), c("all", names(SUBSETS))))

## The whole-set fit of the split run must be the primary fit Figure 3a draws.
rep_chk <- merge(spa[vmr_group == "all" & outcome %in% names(SPLIT_OUT),
                     .(region, outcome, est_s = estimate, se_s = se_hc3)],
                 assoc[analysis_set == "primary" & predictor == PREDICTOR &
                       outcome %in% names(SPLIT_OUT), .(region, outcome, estimate, se)],
                 by = c("region", "outcome"))
stopifnot(nrow(rep_chk) == 3L * length(SPLIT_OUT))
if (rep_chk[, max(abs(est_s - estimate), abs(se_s - se))] > 1e-6) {
    stop(split_run, " does not reproduce the accepted primary estimates")
}
## Caudate LINE/L1 is set aside here as everywhere else.
aside_s <- unique(spa[set_aside_from_claim %in% c(TRUE, "TRUE"), paste(region, outcome)])
if (!setequal(aside_s, paste(SET_ASIDE, "line_l1_frac"))) {
    stop(split_run, " sets aside ", paste(aside_s, collapse = ", "),
         "; Figure 3 sets aside caudate LINE/L1 only")
}

split_prep <- function(d) {
    d[, region_key := region]
    d[, Region := as_region(region)]
    d[, olab := factor(SPLIT_OUT[outcome], levels = rev(unname(SPLIT_OUT)))]
    d[, grp := factor(SPLIT_GRP[outcome], levels = unique(unname(SPLIT_GRP)))]
    d[, status := fifelse(outcome == "line_l1_frac" & region_key %in% SET_ASIDE,
                          "set_aside", "supported")]
    d[, mark := fifelse(status == "set_aside", "✕", "")]
    d[]
}
ssa <- split_prep(copy(spa[vmr_group %in% names(SUBSETS) & outcome %in% names(SPLIT_OUT)]))
stopifnot(nrow(ssa) == 3L * 2L * length(SPLIT_OUT), ssa[, all(is.finite(estimate))])
ssa[, `:=`(lo = estimate - 1.96 * se_jackknife, hi = estimate + 1.96 * se_jackknife)]
ssa[, subset := factor(SUBSETS[vmr_group], levels = rev(unname(SUBSETS)))]

## The difference table must be the two subset estimates it names.
ssd <- split_prep(copy(spd[outcome %in% names(SPLIT_OUT)]))
stopifnot(nrow(ssd) == 3L * length(SPLIT_OUT))
dchk <- merge(ssd[, .(region, outcome, estimate_region_unique, estimate_shared,
                      difference_unique_minus_shared)],
              dcast(ssa, region + outcome ~ vmr_group, value.var = "estimate"),
              by = c("region", "outcome"))
if (dchk[, max(abs(estimate_region_unique - region_unique),
               abs(estimate_shared - shared_with_both),
               abs(difference_unique_minus_shared - (region_unique - shared_with_both)))] > 1e-9) {
    stop("split-difference.tsv does not match split-association.tsv in ", split_run)
}
ssd[, `:=`(lo = difference_unique_minus_shared - 1.96 * se_joint_jackknife,
           hi = difference_unique_minus_shared + 1.96 * se_joint_jackknife)]
## Panel b's legend note says every interpreted difference excludes zero and is
## positive in magnitude (stronger when not shared); stop if that changes.
if (!ssd[status == "supported", all((lo > 0 | hi < 0) &
        sign(difference_unique_minus_shared) == sign(estimate_region_unique))]) {
    stop("A not-shared minus shared difference in ", split_run, " no longer ",
         "excludes zero in the direction of the association; re-read panel b's note")
}

## Column strips carry each region's two subset sizes.
n_sub <- dcast(unique(spa[vmr_group %in% names(SUBSETS), .(region, vmr_group, n)]),
               region ~ vmr_group, value.var = "n")
strip_lab <- setNames(
    sprintf("%s\n%s shared / %s not", unname(REGION_LABELS[n_sub$region]),
            format(n_sub$shared_with_both, big.mark = ","),
            format(n_sub$region_unique, big.mark = ",")),
    unname(REGION_LABELS[n_sub$region]))
SPLIT_COLORS <- setNames(c(PAL_POS, PAL_NEG), unname(SUBSETS))
SPLIT_SHAPES <- setNames(c(16, 17), unname(SUBSETS))
SPLIT_THEME <- theme(strip.text.y = element_blank(),
                     strip.text.x = element_text(face = "bold", size = 8.5),
                     panel.spacing.x = unit(0.45, "cm"),
                     panel.spacing.y = unit(0.25, "cm"))
SPLIT_DODGE <- position_dodge(width = 0.6)

pSUa <- ggplot(ssa, aes(estimate, olab, colour = subset, shape = subset,
                        group = subset, alpha = status)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi), position = SPLIT_DODGE, linewidth = 0.42) +
    geom_point(size = 1.5, position = SPLIT_DODGE) +
    geom_text(aes(label = mark), position = SPLIT_DODGE, colour = PAL_CHARCOAL,
              alpha = 1, size = 2.8, show.legend = FALSE) +
    facet_grid(grp ~ Region, scales = "free_y", space = "free_y",
               labeller = labeller(Region = strip_lab)) +
    scale_colour_manual(values = SPLIT_COLORS, name = NULL,
                        breaks = unname(SUBSETS)) +
    scale_shape_manual(values = SPLIT_SHAPES, name = NULL, breaks = unname(SUBSETS)) +
    scale_alpha_manual(values = L1_ALPHA, guide = "none") +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 4)) +
    labs(x = LAB_L1_X, y = NULL) +
    BASE_THEME + GRID_Y + NO_TITLES + SPLIT_THEME +
    theme(legend.position = "top", legend.margin = margin(0, 0, -2, 0))
legend_note(run_dir, FIGS_SHARED, "a", paste0(
    "Primary-model log-odds of overlap per SD of relative local genetic influence, ",
    "fitted separately in VMRs that overlap (>= 1 bp) a VMR in each of the other ",
    "two regions (shared) and in the remaining VMRs (not shared), with 95% ",
    "intervals from the delete-one-chromosome jackknife. Column headers give the ",
    "subset sizes. Faded with a cross: caudate LINE/L1, not interpreted. ATAC ",
    "(union) and H3K27ac are in the supplementary table (", split_run, ")."))

pSUb <- ggplot(ssd, aes(difference_unique_minus_shared, olab, alpha = status)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi), colour = PAL_CHARCOAL, linewidth = 0.42) +
    geom_point(size = 1.5, colour = PAL_CHARCOAL) +
    geom_text(aes(label = mark), colour = PAL_CHARCOAL, alpha = 1, size = 2.8,
              show.legend = FALSE) +
    facet_grid(grp ~ Region, scales = "free_y", space = "free_y") +
    scale_alpha_manual(values = L1_ALPHA, guide = "none") +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 4)) +
    labs(x = "Difference in log-odds per SD, not shared − shared", y = NULL) +
    BASE_THEME + GRID_Y + NO_TITLES + SPLIT_THEME +
    theme(strip.text.x = element_blank())
legend_note(run_dir, FIGS_SHARED, "b", paste0(
    "Not-shared minus shared estimate from a, with 95% intervals from the joint ",
    "delete-one-chromosome jackknife (chromosome k removed from both subsets at ",
    "once). Apart from caudate LINE/L1, every interval excludes zero: each ",
    "association is stronger in VMRs not shared by all three regions. Quiescent ",
    "and accessible chromatin ",
    "keep their sign in shared VMRs (a); H3K9me3 and LINE/L1 do not. Caudate ",
    "LINE/L1 faded, not interpreted (", split_run, ")."))

## ------------------------------------------------------------- e and f. CoRSIVs
##
## The non-gating Module 04 stage 12 run refits the primary model without VMRs
## overlapping, or within 10 kb of, a published CoRSIV. It is resolved from the
## README's "Accepted non-gating" table by its `sensitivity` field, never typed
## here, and it must have been fitted on exactly the accepted cells read above
## and reproduce their primary estimates.
ng <- read_accepted_nongating_runs("04_repeat_repressive_architecture")
ng <- ng[sensitivity == "corsiv_exclusion"]
if (nrow(ng) != 1L) {
    stop("Expected one accepted non-gating corsiv_exclusion run in Module 04, found ",
         nrow(ng), ".")
}
corsiv_run <- ng$run_id
if (!is.null(opts$corsiv_run) && !identical(opts$corsiv_run, corsiv_run)) {
    stop("--corsiv-run ", opts$corsiv_run, " is not the accepted CoRSIV run ", corsiv_run)
}
cdir <- file.path(V2_ROOT, "04_repeat_repressive_architecture", "_m", "runs", corsiv_run)
cmf <- fread(file.path(cdir, "manifest.tsv"), colClasses = "character")
cfield <- function(f) { v <- cmf$value[cmf$field == f]; if (length(v) == 1L) v else NA_character_ }
if (!identical(cfield("sensitivity"), "corsiv_exclusion")) stop(corsiv_run, " is not a CoRSIV exclusion run")
if (is.na(cfield("finished_at")) || !nzchar(cfield("finished_at"))) stop(corsiv_run, " has not finished")
if (!identical(cfield("cohort"), cohort)) stop(corsiv_run, " is cohort ", cfield("cohort"), ", not ", cohort)
cres <- function(f) fread(file.path(cdir, "results", f))

cas <- cres("corsiv-exclusion-association.tsv")[analysis_set == "primary"]
src <- unique(cas[, .(region, source_run_id)])
if (!setequal(paste(src$region, src$source_run_id), paste(names(RRA), unname(RRA)))) {
    stop(corsiv_run, " was fitted on ", paste(src$source_run_id, collapse = ", "),
         ", not on the accepted cells ", paste(RRA, collapse = ", "))
}
chk <- merge(cas[vmr_set == "all" & outcome %in% BH_FAMILY,
                 .(region, outcome, est_c = estimate, se_c = se_hc3)],
             assoc[analysis_set == "primary" & predictor == PREDICTOR & outcome %in% BH_FAMILY,
                   .(region, outcome, estimate, se)], by = c("region", "outcome"))
stopifnot(nrow(chk) == 9L)
if (chk[, max(abs(est_c - estimate), abs(se_c - se))] > 1e-6) {
    stop(corsiv_run, " does not reproduce the accepted primary estimates")
}

## e. CoRSIV overlap across the gradient.
census <- cres("corsiv-census-by-decile.tsv")
census[, region_key := region]
census[, region := as_region(region)]
## Same VMRs in the same deciles as panels b and c (all VMRs, as LINE/L1).
cn <- merge(census[, .(region, decile = as.integer(decile), n_census = n_vmrs)],
            grad_c[outcome == "line_l1_frac", .(region, decile = as.integer(decile), n)],
            by = c("region", "decile"), all = TRUE)
if (anyNA(cn) || any(cn$n_census != cn$n)) {
    stop("CoRSIV census deciles do not hold the VMRs of panels b and c")
}
pE <- ggplot(census, aes(decile, frac_corsiv_overlap, colour = region)) +
    score_bar() +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1.1) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_x_continuous(breaks = DECILE_BREAKS) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    expand_limits(y = 0) +
    labs(x = LAB_SCORE_DECILE, y = "VMRs overlapping\na CoRSIV") +
    BASE_THEME + DECILE_AXIS_THEME + panel_heading("CoRSIV overlap")
legend_note(run_dir, FIG3, "e", paste0(
    "Share of VMRs overlapping a published CoRSIV (Gunasekara et al.) by decile ",
    "of relative local genetic influence (", corsiv_run, ")."))

## f. How much of each association remains once CoRSIVs are removed, in the
## regions where the association is claimed (the CoRSIV reading rule's
## claim_regions: caudate LINE/L1 is set aside and caudate H3K9me3 is below the
## gate, so neither is drawn).
reading <- cres("corsiv-reading.tsv")
retn <- cres("corsiv-exclusion-difference.tsv")[analysis_set == "primary" &
                                                 vmr_set %in% CORSIV_SETS]
claim_of <- unique(reading[, .(outcome, claim_regions)])
stopifnot(!anyDuplicated(claim_of$outcome))
retn <- merge(retn, claim_of, by = "outcome")
retn <- retn[mapply(function(r, cr) r %in% strsplit(cr, ";", fixed = TRUE)[[1]],
                    region, claim_regions)]
## The panel must show exactly the minimum retention the reading reports.
mr <- merge(retn[, .(min_r = min(retention)), by = .(outcome, vmr_set)],
            reading[, .(outcome, vmr_set, min_retention, reading)],
            by = c("outcome", "vmr_set"), all = TRUE)
if (anyNA(mr$min_r) || mr[, max(abs(min_r - min_retention))] > 1e-9) {
    stop("Retention drawn in panel f does not reproduce corsiv-reading.tsv")
}
if (!all(mr$reading == "persists")) {
    stop("A CoRSIV reading is no longer 'persists'; panel f and the Results ",
         "sentence it supports must be re-read: ",
         paste(mr[reading != "persists", paste(outcome, vmr_set)], collapse = ", "))
}
retn[, region := as_region(region)]
retn[, label := factor(OUTCOME_LABELS[outcome], levels = rev(unname(OUTCOME_LABELS)))]
retn <- retn[!is.na(label)]
EXCL_LABELS <- c(exclude_corsiv_overlap = "Overlapping CoRSIVs removed",
                 exclude_corsiv_10kb    = "Within 10 kb removed")
retn[, excl := factor(EXCL_LABELS[vmr_set], levels = unname(EXCL_LABELS))]
## The flank is read from the config the CoRSIV stage used, never typed.
CORSIV_KB <- as.numeric(load_config("corsiv")$vmr_sets$exclude_corsiv_10kb$window_bp) / 1000
stopifnot(length(CORSIV_KB) == 1L, is.finite(CORSIV_KB))
pF <- ggplot(retn, aes(retention, label, colour = region, shape = excl)) +
    geom_vline(xintercept = 1, colour = PAL_NULL, linewidth = 0.35) +
    geom_point(size = 1.5, stroke = 0.6,
               position = position_dodge(width = 0.6)) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_shape_manual(values = c(16, 2), guide = "none") +
    ## Read as a share of the original estimate, so a value above 100 reads
    ## at once as a stronger association after exclusion.
    scale_x_continuous(labels = function(x) format(round(x * 100), trim = TRUE),
                       breaks = c(1, 1.25)) +
    ## The shape key is two short lines under the axis: a legend box took a
    ## third of the panel's height.
    ## One line, as the PI edited the 2026-12-10 draft.
    labs(x = "Original effect estimate (%)", y = NULL,
         caption = paste0("\u25cf overlapping CoRSIVs removed\n\u25b3 within ",
                          CORSIV_KB, " kb removed")) +
    BASE_THEME + GRID_Y + KEY_THEME + panel_heading("CoRSIV exclusion") +
    ## Right-aligned to the panel and the key started at the plot edge, so
    ## the one-line title fits the narrow last column without clipping.
    theme(axis.title.x = element_text(hjust = 1),
          plot.caption.position = "plot")
legend_note(run_dir, FIG3, "f", paste0(
    "Primary-model estimate after excluding VMRs that overlap (filled) or lie ",
    "within ", CORSIV_KB, " kb of (open) a published CoRSIV, as a share of the estimate in ",
    "all VMRs, in the regions where each association is claimed. Every ",
    "association keeps its sign and significance (", corsiv_run, ")."))

## -------------------- supplementary: every sensitivity analysis as a matrix
##
## Panel c of the accepted figure. It moves to the supplement in the redesign
## (PI decision 2026-12-10); the main panels keep each estimate's status, so no
## finding loses its caveat. The two CoRSIV rows refit the primary model on two
## VMR subsets, with the same HC3 standard error the other rows use.
corsiv_rows <- cas[vmr_set %in% CORSIV_SETS & outcome %in% BH_FAMILY,
                   .(outcome, outcome_role, region, analysis_set = vmr_set,
                     predictor = PREDICTOR, n, n_fitted, estimate, se = se_hc3,
                     z = estimate / se_hc3, p = p_hc3, q = NA_real_, arm_fitted = TRUE)]
stopifnot(nrow(corsiv_rows) == 18L)
sens <- prep(rbind(assoc[predictor == PREDICTOR & outcome %in% BH_FAMILY],
                   corsiv_rows, fill = TRUE))
sens[, set := factor(SET_LABELS[analysis_set], levels = unname(SET_LABELS))]
sens <- sens[!is.na(set)]
## An arm Module 04 did not fit in a region (scMD: its integration gate passes
## in caudate only) is not a null and is not drawn; it is named in the legend
## note, read from `arm_fitted`, so its absence cannot be mistaken for a result.
sens[, fitted := !(arm_fitted %in% c(FALSE, "FALSE")) & n_fitted > 0]
nf <- unique(sens[fitted == FALSE, .(set, region)])
nf_cap <- if (nrow(nf) == 0) NULL else paste0(
    "Not fitted, so not shown: ",
    paste(vapply(split(as.character(nf$region), as.character(nf$set)),
                 paste, character(1), collapse = ", "),
          names(split(as.character(nf$region), as.character(nf$set))),
          sep = " \u2014 ", collapse = "; "), ".")
sens <- sens[fitted == TRUE]
sens[, set_aside := outcome == "line_l1_frac" & as.character(region) ==
         REGION_LABELS[[SET_ASIDE]]]
sens[, est_lab := sprintf("%.2f", estimate)]
sens[, excl0 := is.finite(lo) & is.finite(hi) & (lo > 0 | hi < 0)]
LIM3 <- max(0.3, ceiling(max(abs(sens$estimate), na.rm = TRUE) * 10) / 10)
pS <- ggplot(sens, aes(region, set, fill = estimate, alpha = !set_aside)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = est_lab, fontface = fifelse(excl0, "bold", "plain")),
              size = 2.3, colour = "grey15", show.legend = FALSE) +
    facet_wrap(~ flab, nrow = 1) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-LIM3, LIM3), oob = scales::squish,
                         name = "Log-odds\nper SD", breaks = scales::pretty_breaks(n = 4)) +
    scale_alpha_manual(values = c(`FALSE` = 0.35, `TRUE` = 1), guide = "none") +
    scale_y_discrete(limits = rev) +
    scale_x_discrete(expand = expansion(0)) +
    labs(x = NULL, y = NULL) +
    BASE_THEME + NO_TITLES +
    theme(legend.position = "right", legend.key.height = unit(0.45, "cm"),
          legend.key.width = unit(0.25, "cm"), panel.grid = element_blank(),
          axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 35, hjust = 1))
legend_note(run_dir, FIGS_SENS, "a", paste(
    "The three primary outcomes under every sensitivity analysis, as log-odds of",
    "overlap per SD of relative local genetic influence (tile fill and printed",
    "value; bold, 95% interval excludes zero); faded, caudate LINE/L1. The two",
    "CoRSIV rows refit the primary model without VMRs overlapping, or within 10 kb",
    "of, a published CoRSIV (", corsiv_run, ").",
    if (is.null(nf_cap)) "" else nf_cap))

## ------------------------------- Fig. S7b. the CoRSIV exclusion forest
## Panel b of stage 13's figure, moved here with its encoding unchanged: six
## outcomes, the three VMR sets, 95% intervals from the delete-one-chromosome
## jackknife, and the status of each outcome-region from the CoRSIV config's
## claim regions (a region outside an outcome's claim is open; caudate LINE/L1
## is faded).
ccfg <- load_config("corsiv")
c_aside <- load_config("repeat_annotations")$interpretation$technically_confounded_regions
F_OUTCOMES <- c(quiescent_frac = "Quiescent", line_l1_frac = "LINE/L1",
                h3k9me3_frac = "H3K9me3", accessible_frac = "Accessible",
                h3k27ac_frac = "H3K27ac", atac_union_frac = "ATAC (union)")
F_SETS <- c(all = "All VMRs", exclude_corsiv_overlap = "Excluding CoRSIV overlap",
            exclude_corsiv_10kb = paste0("Excluding \u00b1", CORSIV_KB, " kb of a CoRSIV"))
F_COLORS <- setNames(c(PAL_CHARCOAL, PAL_POS, PAL_NEG), unname(F_SETS))
F_SHAPES <- c(supported = 16, below_gate = 21, set_aside = 16)
F_ALPHA  <- c(supported = 1, below_gate = 1, set_aside = 0.35)
f_status <- function(outcome, region) {
    in_claim <- mapply(function(o, r) r %in% unlist(ccfg$reading_rule$claim_regions[[o]]),
                       outcome, region)
    aside <- mapply(function(o, r) r %in% unlist(c_aside[[o]]), outcome, region)
    fifelse(aside, "set_aside", fifelse(in_claim, "supported", "below_gate"))
}
fb <- cas[outcome %in% names(F_OUTCOMES) & is.finite(estimate)]
stopifnot(setequal(fb$vmr_set, names(F_SETS)), nrow(fb) == 54L)
fb[, `:=`(lo = estimate - 1.96 * se_jackknife, hi = estimate + 1.96 * se_jackknife)]
fb[, status := f_status(outcome, region)]
fb[, Region := as_region(region)]
## Reversed so the dodge puts "All VMRs" on top within each outcome.
fb[, set := factor(F_SETS[vmr_set], levels = rev(unname(F_SETS)))]
fb[, flab := factor(F_OUTCOMES[outcome], levels = rev(unname(F_OUTCOMES)))]
f_dodge <- position_dodge(width = 0.66)
pSF <- ggplot(fb, aes(estimate, flab, colour = set, alpha = status)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.4) +
    errorbar_h(aes(xmin = lo, xmax = hi), linewidth = 0.45, position = f_dodge) +
    geom_point(aes(shape = status), size = 1.4, fill = "white", stroke = 0.5,
               position = f_dodge) +
    facet_wrap(~ Region, nrow = 1) +
    scale_colour_manual(values = F_COLORS, name = NULL, breaks = unname(F_SETS)) +
    scale_shape_manual(values = F_SHAPES, guide = "none") +
    scale_alpha_manual(values = F_ALPHA, guide = "none") +
    scale_x_continuous(breaks = c(-0.5, 0, 0.5)) +
    labs(x = "Log-odds of annotation overlap per SD of relative local genetic influence",
         y = NULL) +
    BASE_THEME + GRID_X + NO_TITLES +
    theme(legend.position = "bottom", legend.direction = "horizontal")
legend_note(run_dir, FIGS_SENS, "b", paste0(
    "The primary-model coefficient on all VMRs, without VMRs overlapping a ",
    "published CoRSIV, and without VMRs within ", CORSIV_KB, " kb of one, with ",
    "95% intervals from the delete-one-chromosome jackknife; open, a region ",
    "outside the outcome's claim; faded, caudate LINE/L1 (", corsiv_run, ")."))

## ------------------------------------------------------------------ assemble
STEM <- FIG3
## free(): panel a's left-hand role strips otherwise set the axis column for
## every panel and leave b-f with a wide empty margin. Rows since 2026-12-11
## (PI): a; b beside c; the LINE/L1 panel d beside the two CoRSIV panels.
## b and c share one x title (collected); c has no y title of its own.
row2 <- (pB | pC) + plot_layout(widths = c(2.7, 2.3), axis_titles = "collect_x")
## free(pD): d's strips and class labels would otherwise set the left axis
## column for b as well and push b's panels right.
row3 <- (free(pD) | pE | pF) + plot_layout(widths = c(1.25, 1, 1.15))
figure <- (free(pA) / row2 / row3) +
    plot_layout(heights = c(1.55, 0.95, 1)) +
    fig_tags() & TAG_THEME_HEADED
save_figure(figure, STEM, width = FIG_WIDTH_FULL, height = 8.2, fig_dir = fig_dir)
save_figure((pS / pSF) + plot_layout(heights = c(1, 1.15)) + fig_tags() & TAG_THEME,
            FIGS_SENS, width = FIG_WIDTH_FULL, height = 6.6, fig_dir = fig_dir)
l1_top <- (pL1a | pL1b) + plot_layout(widths = c(1.55, 1))
save_figure((l1_top / pL1c / pL1d) + plot_layout(heights = c(1.05, 1.3, 0.9)) +
                fig_tags() & TAG_THEME,
            FIGS_L1, width = FIG_WIDTH_FULL, height = 8.2, fig_dir = fig_dir)
save_figure((pSUa / pSUb) + plot_layout(heights = c(1.25, 1)) + fig_tags() & TAG_THEME,
            FIGS_SHARED, width = FIG_WIDTH_FULL, height = 4.6, fig_dir = fig_dir)

## ---------------------------------------------------------- source data
runs_used <- unname(RRA)
TBL <- "results/association-results-all-regions.tsv"
sd <- function(dt, nm, tbl, filt, runs = runs_used, stem = STEM) {
    write_source_data(dt, paste0(stem, "_", nm), runs, tbl, SCRIPT,
                      filt, data_dir)
}
KEEP <- c("outcome", "outcome_role", "region", "analysis_set", "predictor",
          "n", "n_fitted", "estimate", "se", "z", "p", "q")

sd(fa[, c(KEEP, "q_source", "status"), with = FALSE], "panel_a", TBL,
   paste0("analysis_set == 'primary'; predictor == '", PREDICTOR,
          "'; the primary family (quiescent_frac, h3k9me3_frac, line_l1_frac) ",
          "and the outcomes outside it (complementary contrasts, specificity ",
          "control, descriptive), on one axis. status is read from ",
          "results/interpretation-claims.tsv per region for the primary family: ",
          "supported (starred), below_gate (not robust to every sensitivity ",
          "analysis in that region; not starred, not counted), set_aside (caudate ",
          "LINE/L1, technically confounded and excluded from the claim ",
          "denominator, NOT a null result); other = outside the primary family. ",
          "q_source names where q comes from: module_04 for the primary family; ",
          "figure_bh_active_family for accessible_frac, atac_union_frac and ",
          "h3k27ac_frac, BH within region over those three, computed by this ",
          "script from Module 04's p (starred); none for the specificity control ",
          "and the descriptive state (never starred)."))
sd(grad_b, "panel_b", "results/vmr-features.tsv",
   paste0("all VMRs with a finite overlap fraction; deciles of ",
          "local_snp_contribution_score; mean fraction of VMR length overlapping ",
          "quiescent, accessible and H3K27ac; descriptive, no test"))
sd(grad_c, "panel_c", "results/vmr-features.tsv",
   paste0("as panel_b, for H3K9me3 and LINE/L1; status carried from panel a"))
L1_TBL <- "results/l1-subfamily-association.tsv"
L1_KEEP <- c("region", "analysis_set", "outcome", "n", "n_vmrs_overlapping",
             "n_fitted", "estimate", "se_hc3", "p_hc3", "se_jackknife",
             "p_jackknife", "lo", "hi", "note", "set_aside_from_claim")
sd(d1[, L1_KEEP, with = FALSE], "panel_d", L1_TBL,
   paste0("analysis_set == 'primary'; outcome in (", paste(L1_MAIN, collapse = ", "),
          "); DLPFC and hippocampus (caudate set aside); lo/hi = estimate +/- ",
          "1.96 se_jackknife; non-gating, outside the BH family"),
   runs = l1_run)
sd(sa[, L1_KEEP, with = FALSE], "panel_a", L1_TBL,
   paste0("analysis_set == 'primary'; every class; lo/hi = estimate +/- 1.96 ",
          "se_jackknife; caudate set_aside_from_claim = TRUE (drawn faded)"),
   runs = l1_run, stem = FIGS_L1)
sd(sb[, .(region, analysis_set, contrast, outcome_a, outcome_b, estimate_a,
          estimate_b, difference, se_joint_jackknife, z, p, lo, hi,
          set_aside_from_claim)],
   "panel_b", "results/l1-subfamily-contrasts.tsv",
   paste0("analysis_set == 'primary'; the three prespecified contrasts; lo/hi = ",
          "difference +/- 1.96 se_joint_jackknife; reading per ",
          "results/l1-subfamily-reading.tsv: every contrast not_consistent"),
   runs = l1_run, stem = FIGS_L1)
sd(sc[, c(L1_KEEP, "fitted"), with = FALSE], "panel_c", L1_TBL,
   paste0("every analysis set; rows with fitted == FALSE (fewer than ", MIN_L1,
          " overlapping VMRs, note insufficient_overlap) are not drawn"),
   runs = l1_run, stem = FIGS_L1)
sd(sd_n[, .(region, analysis_set, outcome, n_vmrs_overlapping, fitted)],
   "panel_d", L1_TBL,
   paste0("every analysis set; VMRs overlapping each class; fitted == FALSE ",
          "below the ", MIN_L1, "-VMR floor"),
   runs = l1_run, stem = FIGS_L1)
sd(ssa[, .(region, outcome, vmr_group, n, n_fitted, estimate, se_hc3, p_hc3,
           se_jackknife, p_jackknife, lo, hi, set_aside_from_claim)],
   "panel_a", "results/split-association.tsv",
   paste0("vmr_group in (shared_with_both, region_unique); outcome in (",
          paste(names(SPLIT_OUT), collapse = ", "), "); lo/hi = estimate +/- ",
          "1.96 se_jackknife; ATAC union and H3K27ac fitted but not drawn"),
   runs = split_run, stem = FIGS_SHARED)
sd(ssd[, .(region, outcome, estimate_region_unique, estimate_shared,
           difference_unique_minus_shared, se_joint_jackknife, z, p,
           se_if_independent_hc3, lo, hi, set_aside_from_claim)],
   "panel_b", "results/split-difference.tsv",
   paste0("outcome in (", paste(names(SPLIT_OUT), collapse = ", "),
          "); lo/hi = difference +/- 1.96 se_joint_jackknife (the test); ",
          "se_if_independent_hc3 is a reference only"),
   runs = split_run, stem = FIGS_SHARED)
sd(census[, .(region, decile, n_vmrs, n_corsiv_overlap, frac_corsiv_overlap)],
   "panel_e", "results/corsiv-census-by-decile.tsv",
   "all VMRs; share overlapping a published CoRSIV, by decile",
   runs = corsiv_run)
sd(retn[, .(outcome, region, vmr_set, estimate_all, estimate_excluded, retention,
            claim_regions)],
   "panel_f", "results/corsiv-exclusion-difference.tsv; results/corsiv-reading.tsv",
   paste0("analysis_set == 'primary'; vmr_set in (exclude_corsiv_overlap, ",
          "exclude_corsiv_10kb); regions restricted to each outcome's ",
          "claim_regions in corsiv-reading.tsv; retention = estimate_excluded / ",
          "estimate_all; its minimum per outcome and set equals min_retention"),
   runs = corsiv_run)
ct <- prep(assoc[analysis_set == "primary" & predictor == PREDICTOR &
                 outcome_role == "celltype_breakdown_secondary"])
sd(ct[, KEEP, with = FALSE], "celltype_breakdown", TBL,
   paste0("analysis_set == 'primary'; outcome_role == 'celltype_breakdown_secondary'; ",
          "BrainScope per-cell-type ATAC tracks, outside every FDR family and NOT ",
          "rendered: a breakdown of the union contrast, not a cell-type ",
          "identification"))
sd(claims, "claims", "results/interpretation-claims.tsv",
   "the accepted permitted-claim table, on the caudate gate host")
sd(sens[, c(KEEP, "set_aside"), with = FALSE], "panel_a",
   paste0(TBL, "; ", corsiv_run, "/results/corsiv-exclusion-association.tsv"),
   paste0("predictor == '", PREDICTOR, "'; primary family across every ",
          "sensitivity analysis; plus analysis_set exclude_corsiv_overlap and ",
          "exclude_corsiv_10kb from ", corsiv_run, " (its vmr_set; analysis_set == ",
          "'primary'; se = se_hc3, p = p_hc3, q not defined: non-gating)"),
   runs = c(runs_used, corsiv_run), stem = FIGS_SENS)
sd(fb[, .(region, outcome, vmr_set, n, estimate, se_jackknife, p_jackknife, lo, hi,
          status)], "panel_b", "results/corsiv-exclusion-association.tsv",
   paste0("analysis_set == 'primary'; six outcomes; 95% interval = estimate +/- ",
          "1.96 jackknife SE; status from the corsiv config's claim regions ",
          "(as stage 13's panel b)"),
   runs = corsiv_run, stem = FIGS_SENS)

message("[done] Figure 3, ", FIGS_SENS, ", ", FIGS_L1, " and ", FIGS_SHARED,
        " written to ", fig_dir)

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time(); proc.time()
options(width = 120)
sessioninfo::session_info()
