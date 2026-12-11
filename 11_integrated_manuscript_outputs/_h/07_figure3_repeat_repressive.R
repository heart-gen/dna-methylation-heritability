#### 11 / Figure 3: repeat-rich and repressive chromatin architecture ####
##
## AGENTS.md 11 assigns Figure 3 "LINE/L1, H3K9me3, quiescent chromatin,
## mappability, and cell sensitivities". Module 04 is the owning analysis
## (AGENTS.md 7.4); its accepted run IDs are resolved at build time.
##
## Panels, in rendered order (2026-12-10 redesign for Genome Research)
##   a  opposing chromatin associations: the primary family (quiescent,
##      H3K9me3, LINE/L1), the active-chromatin contrasts (accessible, the
##      BrainScope ATAC union, H3K27ac), the H3K27me3 control and the
##      descriptive bivalent state, on ONE axis, each role in its own facet
##   b  quiescent and active chromatin by decile of the rank, one y scale
##   c  H3K9me3 and LINE/L1 by decile
##   d  CoRSIV overlap by decile (the non-gating Module 04 stage 12 run)
##   e  share of each claimed association retained without CoRSIVs
## Fig. S7 is written here as figureS_chromatin_sensitivity:
##   a  the matrix of every sensitivity analysis (panel c of the accepted
##      figure, with the two CoRSIV rows)
##   b  the CoRSIV exclusion forest, formerly panel b of figureS_corsiv_exclusion
##      (stage 13, run fig-AA-corsiv-20261202-b), drawn unchanged from the same
##      CoRSIV run so S7 needs no pdfLaTeX composite. That figure's census panel
##      is now Figure 3d; its decile panel is still Fig. S8.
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
    labs(x = paste("Log-odds of overlap", LAB_PER_SD), y = NULL,
         caption = paste0("\u25cb not robust in every sensitivity analysis   ",
                          "\u2715 caudate LINE/L1, not interpreted   ",
                          SIG_KEY)) +
    BASE_THEME + GRID_Y + KEY_THEME + panel_heading("Chromatin associations") +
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

## c. Repeat-rich and heterochromatin marks, each on its own scale.
pC <- decile_lines(grad_c) +
    facet_wrap(~ flab, nrow = 1, scales = "free_y") +
    panel_heading("Repeats and heterochromatin")
legend_note(run_dir, FIG3, "c", paste0(
    "As in b, encoded as in a. Dashed with open points: caudate H3K9me3. Dashed ",
    "and faded: caudate LINE/L1, not interpreted."))

## ------------------------------------------------------------- d and e. CoRSIVs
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

## d. CoRSIV overlap across the gradient.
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
pD <- ggplot(census, aes(decile, frac_corsiv_overlap, colour = region)) +
    score_bar() +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1.1) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_x_continuous(breaks = DECILE_BREAKS) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    expand_limits(y = 0) +
    labs(x = LAB_SCORE_DECILE, y = "VMRs overlapping\na CoRSIV") +
    BASE_THEME + DECILE_AXIS_THEME + panel_heading("CoRSIV overlap")
legend_note(run_dir, FIG3, "d", paste0(
    "Share of VMRs overlapping a published CoRSIV (Gunasekara et al.) by decile ",
    "of relative local genetic influence (", corsiv_run, ")."))

## e. How much of each association remains once CoRSIVs are removed, in the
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
    stop("Retention drawn in panel e does not reproduce corsiv-reading.tsv")
}
if (!all(mr$reading == "persists")) {
    stop("A CoRSIV reading is no longer 'persists'; panel e and the Results ",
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
pE <- ggplot(retn, aes(retention, label, colour = region, shape = excl)) +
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
    labs(x = "Original effect\nestimate (%)", y = NULL,
         caption = paste0("\u25cf overlapping CoRSIVs removed\n\u25b3 within ",
                          CORSIV_KB, " kb removed")) +
    BASE_THEME + GRID_Y + KEY_THEME + panel_heading("CoRSIV exclusion")
legend_note(run_dir, FIG3, "e", paste0(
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
pF <- ggplot(fb, aes(estimate, flab, colour = set, alpha = status)) +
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
## every panel and leave b-e with a wide empty margin.
row3 <- (pC | pD | pE) + plot_layout(widths = c(2, 1.05, 1.25))
figure <- (free(pA) / pB / row3) +
    plot_layout(heights = c(1.55, 0.95, 1)) +
    fig_tags() & TAG_THEME_HEADED
save_figure(figure, STEM, width = FIG_WIDTH_FULL, height = 8.2, fig_dir = fig_dir)
save_figure((pS / pF) + plot_layout(heights = c(1, 1.15)) + fig_tags() & TAG_THEME,
            FIGS_SENS, width = FIG_WIDTH_FULL, height = 6.6, fig_dir = fig_dir)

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
sd(census[, .(region, decile, n_vmrs, n_corsiv_overlap, frac_corsiv_overlap)],
   "panel_d", "results/corsiv-census-by-decile.tsv",
   "all VMRs; share overlapping a published CoRSIV, by decile",
   runs = corsiv_run)
sd(retn[, .(outcome, region, vmr_set, estimate_all, estimate_excluded, retention,
            claim_regions)],
   "panel_e", "results/corsiv-exclusion-difference.tsv; results/corsiv-reading.tsv",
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

message("[done] Figure 3 and ", FIGS_SENS, " written to ", fig_dir)

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time(); proc.time()
options(width = 120)
sessioninfo::session_info()
