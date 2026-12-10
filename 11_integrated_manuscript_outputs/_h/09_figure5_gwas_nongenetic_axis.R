#### 11 / Figure 5: the low end of the axis -- age, exposures, GWAS loci ####
##
## Figure 5 reads the LOW end of the local genetic-control axis. Three
## analyses that are run separately agree on where their signal sits: VMRs
## with weaker local genetic control carry larger age-associated methylation
## differences (Module 09b), larger exposure-explained variance (Module 10,
## exploratory), and more of the VMRs near complex-trait GWAS loci (Module 09
## stages 17/18). Until 2026-10-22 this was Figure 5, GWAS only, and the age
## and exposure gradients had no main-text panel while their Results sections
## did; the two gradients now open the figure and the psychiatric-vs-other
## contrast moved to figureS_schizophrenia_application d. The code called it
## Figure 6 (stem figure6_) until 2026-12-10, when the stem was renamed to
## the manuscript's numbering.
##
## The axis depletion is TRAIT-GENERAL. Module 09 stage 17 ran the identical
## locus -> VMR -> axis contrast over the harmonized GWAS collection under one
## lead-SNP rule. Schizophrenia sits in the middle of that distribution in every
## region, and psychiatric traits are indistinguishable from the rest as a
## category. The percentile and Wilcoxon ranges are read from stage 17's summary
## table under the PRIMARY model and printed into the source data below; they
## are not restated here, because a header that quoted them mixed the two
## models' ranges (16th vs 17th percentile) and drifted from AGENTS.md 7.8.
##
## So the GWAS panels show the DISTRIBUTION, not schizophrenia. AGENTS.md 7.8
## rule 1 and 11 both require the depletion be written as a property of
## trait-associated loci with schizophrenia as a typical example, and a figure
## that gave SCZ its own panels would contradict the text it illustrates. The
## schizophrenia locus evidence -- prioritized loci, meQTL support, coupling,
## colocalization -- is figureS_schizophrenia_application.
##
## Module 09's decision 2 is scz_application_retention = RETAIN_MAIN_TEXT, and
## that is honoured: schizophrenia appears in panels c and d as a marked
## example among the other traits, never as a privileged encoding.
##
## Panels, in rendered order
##   a  the age gradient per region (shared with figureS_aging_axis a, whose
##      panel b keeps the gating sensitivities)
##   b  the exposure gradients, every eligible family (shared with
##      figureS_environmental_axis)
##   c  every trait's axis estimate, grouped by GWAS category, three regions,
##      with schizophrenia marked in place
##   d  schizophrenia against the null distribution it belongs to
##   e  the mechanism: what a trait's depletion actually tracks
##
## WHAT THIS FIGURE MAY NOT SAY
##  - the age panel is cross-sectional: age-associated differences, never
##    change with age; where the magnitude gate withholds a proportional
##    reading the panel says "signed test only" (AGENTS.md 7.11);
##  - the exposure panel is exploratory and signed-only: no family passes the
##    relative-magnitude gate, so no percentage may be attached, and whether
##    low-control VMRs respond more to non-genetic influence cannot be told
##    apart from their larger residual variance;
##  - never "schizophrenia-specific" (AGENTS.md 7.8 rule 1);
##  - never a repeat result. NO trait reaches q < 0.05 for LINE/L1 enrichment
##    in any region or arm; the LINE/L1 axis-link correlation is inconsistent
##    in sign across regions and collapses under the high-mappability
##    restriction, so panel e shows BOTH arms rather than the headline one;
##  - the GWAS collection is European or European-dominated while the cohort is
##    admixed African American. The limitation attaches to the LOCUS
##    DEFINITION, not to the axis, which is a within-cohort rank;
##  - stages 17/18 QUALIFY Module 09; they never validate it;
##  - the extended MHC is excluded for every trait, which removes the immune
##    category's strongest locus;
##  - caudate is batch-confounded (AGENTS.md 8.1).
##
## Usage:
##   Rscript 09_figure5_gwas_nongenetic_axis.R --cohort AA --run-id fig-all-YYYYMMDD
##   Rscript 09_figure5_gwas_nongenetic_axis.R --cohort AA --run-id smoke \
##       --out-dir /path/to/draft

source(file.path(Sys.getenv("V2_REPO_ROOT", "."), "00_shared", "load.R"))
source(file.path(V2_ROOT, "11_integrated_manuscript_outputs", "_h",
                 "00_figure_theme.R"))
source(file.path(V2_ROOT, "11_integrated_manuscript_outputs", "_h",
                 "00_nongenetic_panels.R"))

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

SCRIPT <- "11_integrated_manuscript_outputs/_h/09_figure5_gwas_nongenetic_axis.R"

## ------------------------------------------------------------- upstream
##
## Stages 17 and 18 are module-level: they read the accepted per-region runs
## and write _m/combined/. Resolving the per-region runs through the gate is
## still what certifies the tables were built on accepted input.
SCZ <- vapply(regions, function(r)
    require_accepted_upstream("09_schizophrenia_gwas_loci", cohort, r)$run_id,
    character(1))
comb <- file.path(V2_ROOT, "09_schizophrenia_gwas_loci", "_m", "combined")

need <- function(f) {
    p <- file.path(comb, f)
    if (!file.exists(p)) {
        stop("Missing ", f, ". Stages 17/18 must be re-run WITHOUT ",
             "--allow-unlocked so their output is citable: ",
             "sbatch 09_schizophrenia_gwas_loci/_h/step_9_negative_controls.sh")
    }
    fread(p)
}
traits  <- need(sprintf("scz-negative-control-traits-%s.tsv", cohort))
summ    <- need(sprintf("scz-negative-control-summary-%s.tsv", cohort))
bycat   <- need(sprintf("scz-negative-control-by-category-%s.tsv", cohort))
axlink  <- need(sprintf("scz-locus-architecture-axis-link-%s.tsv", cohort))
arch    <- need(sprintf("scz-locus-architecture-%s.tsv", cohort))

## The age and exposure panels resolve their own upstreams and carry their own
## guards (00_nongenetic_panels.R). A main figure cannot be assembled without
## them, so the exposure loader is not asked to skip.
age <- load_aging(cohort, regions)
env <- load_environmental(cohort, regions, run_dir, skip_if_unaccepted = FALSE)

## -------------------------------------------------------------- guards
##
## An -UNACCEPTED file may never reach a figure (AGENTS.md 6), and the files
## above are the unsuffixed ones by construction -- but the flag is checked
## rather than assumed.
for (nm in c("traits", "summ", "axlink", "arch")) {
    d <- get(nm)
    if ("built_with_unaccepted_runs" %in% names(d) &&
        any(d$built_with_unaccepted_runs %in% c(TRUE, "TRUE"))) {
        stop(nm, " carries built_with_unaccepted_runs = TRUE and may not be ",
             "cited.")
    }
}

## The headline is trait-GENERAL. If schizophrenia ever stopped being typical,
## this figure's whole framing would be wrong, so the claim is checked.
## Guards read every model (a separation under either model would break the
## framing); the quoted ranges are the PRIMARY model's, as AGENTS.md 7.8 quotes.
PCT <- summ[, range(scz_percentile_in_distribution, na.rm = TRUE)]
WIL <- summ[, min(psychiatric_vs_other_wilcoxon_p, na.rm = TRUE)]
PRIMARY_MODEL_ID <- STAGE17_PRIMARY_MODEL
sp <- summ[model == PRIMARY_MODEL_ID]
if (nrow(sp) != length(regions)) stop("stage 17 summary lacks the primary model in every region")
fmt_range <- function(x, f) paste(f(min(x)), f(max(x)), sep = "-")
PCT_TXT <- fmt_range(100 * sp$scz_percentile_in_distribution, function(v) sprintf("%.0f", v))
WIL_TXT <- fmt_range(sp$psychiatric_vs_other_wilcoxon_p, function(v) sprintf("%.2f", v))
CTX_TXT <- fmt_range(100 * abs(sp$scz_context_attenuation), function(v) sprintf("%.1f", v))
N_TRAITS <- unique(sp$n_traits_in_distribution)
if (WIL < 0.05) {
    stop("Psychiatric traits now separate from the rest (min Wilcoxon p = ",
         signif(WIL, 3), "). Figure 5 is built on their being ",
         "indistinguishable; re-read stage 17 before rebuilding.")
}
if (PCT[1] < 0.02) {
    stop("Schizophrenia is now extreme in the trait distribution (percentile ",
         signif(PCT[1], 3), "), so presenting it as a typical example would ",
         "misstate the result.")
}

## NO trait may reach q < 0.05 for LINE/L1 ENRICHMENT, in any region or arm.
## This is the per-trait annotation test, NOT the axis-link Spearman -- the
## axis-link correlation does have nominally significant LINE/L1 rows in the
## all_vmrs arm, in inconsistent directions, which is exactly why panel e shows
## the high-mappability arm beside it.
l1 <- arch[annotation %like% "line_l1" & !(skipped %in% c(TRUE, "TRUE"))]
if (any(l1$q < 0.05, na.rm = TRUE)) {
    stop("A trait now reaches q < 0.05 for LINE/L1 enrichment (",
         sum(l1$q < 0.05, na.rm = TRUE), " of ", nrow(l1), " tests). ",
         "Panel e is captioned on there being none; re-read stage 18.")
}
message("[guard] SCZ percentile ", paste(round(PCT, 3), collapse = "-"),
        "; psychiatric-vs-other Wilcoxon p >= ", signif(WIL, 2),
        "; LINE/L1 enrichment 0/", nrow(l1), " tests at q < 0.05")

PRIMARY_MODEL <- PRIMARY_MODEL_ID
MODEL_LABELS <- c(A_technical = "Technical covariates",
                  B_technical_context = "+ genomic context")

FIG5 <- paste0("figure5_gwas_nongenetic_axis",
               if (cohort == "AA") "" else paste0("_", cohort))

## ------------------------------------------------- a. the age gradient
age_panel <- panel_aging_primary(age$per)
pAge <- age_panel$plot
legend_note(run_dir, FIG5, "a", paste(
    age_panel$note, "Gating sensitivities are in figureS_aging_axis b."))

## ------------------------------------------- b. the exposure gradients
pEnv <- panel_environmental(env$rel, env$LIM, legend = FALSE)
legend_note(run_dir, FIG5, "b", env$cap)

## ------------------------------- c. every trait, grouped by GWAS category
dist <- traits[in_distribution == TRUE & model == PRIMARY_MODEL &
               is.finite(estimate)]
dist[, region := as_region(region)]
## Categories ordered by how depleted they are, pooling regions, so the reader
## reads the panel top-to-bottom as a gradient.
ord <- dist[, .(m = median(estimate)), by = category][order(m)]
dist[, category := factor(category, levels = rev(ord$category))]

scz <- summ[model == PRIMARY_MODEL, .(region, scz_estimate, distribution_median,
                                      distribution_q25, distribution_q75,
                                      scz_percentile_in_distribution,
                                      n_traits_in_distribution, scz_p)]
scz[, region := as_region(region)]

pA <- ggplot(dist, aes(estimate, category)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_vline(data = scz, aes(xintercept = scz_estimate),
               colour = PAL_CHARCOAL, linetype = "dashed", linewidth = 0.4) +
    geom_point(aes(colour = region), size = 0.85, alpha = 0.75) +
    facet_wrap(~ region, nrow = 1) +
    ## This panel carries the figure's one region key (see assembly), drawn at
    ## a readable size rather than the 0.85 pt of its own points.
    scale_colour_manual(values = REGION_COLORS, name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 1.8, alpha = 1))) +
    labs(x = "Axis estimate: trait-linked VMRs vs background (score SD)",
         y = NULL, caption = "Dashed line, schizophrenia") +
    BASE_THEME + NO_TITLES + GRID_Y + KEY_THEME
legend_note(run_dir, FIG5, "c", paste0(
    "One point per trait (n = ", scz$n_traits_in_distribution[1], " traits with ",
    "10 or more lead variants), grouped by GWAS category; dashed line, ",
    "schizophrenia. GWAS loci were defined from European or European-dominated ",
    "summary statistics; the methylation cohort is admixed African American. ",
    "Extended MHC excluded for every trait."))

## ----------------------------- d. schizophrenia against its own distribution
pB <- ggplot(scz, aes(y = region)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = distribution_q25, xmax = distribution_q75),
               colour = PAL_NULL, linewidth = 1.8, alpha = 0.8) +
    geom_point(aes(x = distribution_median), shape = 124, size = 2.6,
               colour = PAL_CHARCOAL) +
    geom_point(aes(x = scz_estimate, colour = region), size = 2.1) +
    ## Anchored to the panel's right edge, not to the point: at the left end of
    ## the scale the label ran off the panel entirely.
    geom_text(aes(label = paste0(percent(scz_percentile_in_distribution,
                                         accuracy = 1), " of traits lower")),
              x = Inf, hjust = 1.05, vjust = -1.1, size = 2.2,
              colour = "grey35") +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_y_discrete(limits = rev, expand = expansion(add = c(0.5, 0.8))) +
    labs(x = "Axis estimate (score SD)", y = NULL) +
    BASE_THEME + NO_TITLES + GRID_Y
legend_note(run_dir, FIG5, "d", paste(
    "Grey bar, interquartile range of the trait distribution; tick, its median;",
    "point, schizophrenia, with the share of traits whose estimate is lower.",
    "Psychiatric and other traits are contrasted in",
    "figureS_schizophrenia_application d."))

## ------------------------------------- e. what a trait's depletion tracks
ANNOT_LABELS <- c(accessible_any = "Accessible", h3k27ac_any = "H3K27ac",
                  bivalent_any = "Bivalent", h3k27me3_any = "H3K27me3",
                  h3k9me3_any = "H3K9me3", quiescent_any = "Quiescent",
                  line_l1_any = "LINE/L1")
ARM_LABELS <- c(all_vmrs = "All VMRs", high_mappability = "High mappability")

ax <- axlink[adjustment == "technical" & annotation %in% names(ANNOT_LABELS)]
ax[, region := as_region(region)]
ax[, alab := factor(ANNOT_LABELS[annotation], levels = rev(unname(ANNOT_LABELS)))]
ax[, armf := factor(ARM_LABELS[arm], levels = unname(ARM_LABELS))]
ax[, stars := sig_stars(q)]

## 2026-10-22: a tile matrix (annotation x region, one facet per arm) rather
## than a dodged dot plot. The reading is a sign pattern -- active marks
## negative, repressive marks positive, LINE/L1 nowhere -- and a diverging
## fill shows that pattern as two colour blocks; the dots needed the reader
## to sort fifteen points per facet by colour first. Stars carry q.
pD <- ggplot(ax, aes(region, alab, fill = spearman_rho)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = stars), size = 2.6, colour = "grey15", vjust = 0.8,
              show.legend = FALSE) +
    facet_wrap(~ armf, nrow = 1) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-0.75, 0.75), oob = scales::squish,
                         name = "Spearman ρ", breaks = c(-0.5, 0, 0.5)) +
    scale_x_discrete(expand = expansion(0)) +
    labs(x = NULL, y = NULL, caption = SIG_KEY) +
    BASE_THEME + NO_TITLES + KEY_THEME +
    theme(panel.grid = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank(), legend.key.width = unit(0.9, "cm"),
          legend.key.height = unit(0.25, "cm"),
          axis.text.x = element_text(angle = 35, hjust = 1))
legend_note(run_dir, FIG5, "e", paste0(
    "Spearman correlation across traits between a trait's axis depletion and the ",
    "enrichment of its loci for each annotation, in all VMRs and under the ",
    "high-mappability restriction. No trait reaches q < 0.05 for LINE/L1 ",
    "enrichment in any region or arm (0 of ", nrow(l1), " tests); the LINE/L1 ",
    "correlation is inconsistent in sign and does not survive the ",
    "high-mappability arm. Overlap only: no activity or retrotransposition claim ",
    "follows."))

## ------------------------------------------------------------------ assemble
##
## One region legend for the whole figure. patchwork lifts a collected guide
## to the figure top only from a direct child of the top-level layout, and the
## half-width rows have to stay nested to keep their widths, so the key is
## carried by panel c (its own row); b and e are built without one, and a and
## d encode region on their own axes.
STEM <- FIG5

figure <- (
    ((pAge | pEnv) + plot_layout(widths = c(0.8, 1.2))) /
    pA /
    ((pB | pD) + plot_layout(widths = c(0.7, 1.3)))
) + plot_layout(heights = c(0.9, 1.25, 0.95), guides = "collect") +
    fig_tags() & TAG_THEME &
    theme(legend.position = "top", legend.margin = margin(0, 0, -4, 0))

save_figure(figure, STEM, width = FIG_WIDTH_FULL, height = 9.4,
            fig_dir = fig_dir)

## ---------------------------------------------------------- source data
runs_used <- unname(SCZ)
sd <- function(dt, nm, tbl, filt) {
    write_source_data(dt, paste0(STEM, "_", nm), runs_used, tbl, SCRIPT,
                      filt, data_dir)
}
ANC <- paste("GWAS loci defined from European or European-dominated summary",
             "statistics; the methylation cohort is admixed African American.",
             "The limitation attaches to the locus definition, not to the axis,",
             "which is a within-cohort rank. Extended MHC excluded for every trait.")

write_source_data(age$per, paste0(STEM, "_panel_a"), age$runs,
                  "_m/combined/aging-per-region-{cohort}.tsv", SCRIPT,
                  paste("accepted per-region rows; cross-sectional design; causal",
                        "interpretation not allowed; the gating sensitivities are",
                        "figureS_aging_axis b"),
                  data_dir)
write_source_data(env$eax, paste0(STEM, "_panel_b"), env$runs,
                  "_m/combined/environmental-axis-per-region-{cohort}.tsv", SCRIPT,
                  paste("all stage B families; the rendered panel shows ratio-scale",
                        "families only, because a `raw` family has mean(omega) <= 0",
                        "and no ratio exists; exploratory, signed gradients only"),
                  data_dir)
sd(dist[, .(region, model, tag, category, role, n_leads, n_linked, n_background,
            estimate, se, p, q)],
   "panel_c", "_m/combined/scz-negative-control-traits-{cohort}.tsv",
   paste("in_distribution == TRUE; model ==", PRIMARY_MODEL, ".", ANC))
sd(scz, "panel_d", "_m/combined/scz-negative-control-summary-{cohort}.tsv",
   paste("model ==", PRIMARY_MODEL,
         "; schizophrenia read against the trait distribution it belongs to.",
         "Trait-general: SCZ is a typical example, never schizophrenia-specific."))
sd(ax[, .(region, annotation, adjustment, arm, n_traits, spearman_rho,
          spearman_p, q, median_annotation_estimate, interpretation)],
   "panel_e", "_m/combined/scz-locus-architecture-axis-link-{cohort}.tsv",
   paste("adjustment == 'technical'; both arms shown.",
         "NO trait reaches q < 0.05 for LINE/L1 enrichment in any region or arm;",
         "the axis-link LINE/L1 correlation is inconsistent in sign and collapses",
         "under the high-mappability restriction."))
sd(bycat, "category_medians",
   "_m/combined/scz-negative-control-by-category-{cohort}.tsv",
   paste0("category medians for both models; broad genomic context moves the ",
          "schizophrenia estimate ", CTX_TXT, "% (scz_context_attenuation, by region)"))
sd(summ, "trait_distribution_summary",
   "_m/combined/scz-negative-control-summary-{cohort}.tsv",
   paste0("both models; under the primary model schizophrenia sits at the ", PCT_TXT,
          " percentile of ", paste(N_TRAITS, collapse = "/"), " traits by region and ",
          "psychiatric-vs-other Wilcoxon p is ", WIL_TXT, "; stages 17/18 QUALIFY ",
          "Module 09 and change neither of its decisions"))

message("[done] Figure 5 written to ", fig_dir)

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time(); proc.time()
options(width = 120)
sessioninfo::session_info()
