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
## Its estimate there is stage 17's uniform-rule one (PGC3 under the same
## lead-variant rule as every other trait), not Module 09's published-locus
## headline, so it is compared inside one distribution.
##
## Panels, in rendered order (Genome Research redesign, 2026-12-10)
##   a  the age gradient per region (shared with figureS_aging_axis a, whose
##      panel b keeps the gating sensitivities)
##   b  the nicotine gradients, the only exposure families that pass FDR (every
##      eligible family is figureS_environmental_axis)
##   c  every trait's estimate on one axis per region, with the interquartile
##      range, the median and schizophrenia marked in place
##   d  what a trait's estimate tracks: accessible-chromatin enrichment of its
##      loci, one point per trait
## The category view and the annotation-by-arm correlation matrix moved to
## figureS_schizophrenia_application e and d.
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
##    restriction, so figureS_schizophrenia_application d shows BOTH arms;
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
## the high-mappability arm beside it in figureS_schizophrenia_application d.
l1 <- arch[annotation %like% "line_l1" & !(skipped %in% c(TRUE, "TRUE"))]
if (any(l1$q < 0.05, na.rm = TRUE)) {
    stop("A trait now reaches q < 0.05 for LINE/L1 enrichment (",
         sum(l1$q < 0.05, na.rm = TRUE), " of ", nrow(l1), " tests). ",
         "Panel d is captioned on there being none; re-read stage 18.")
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
pAge <- age_panel$plot + panel_heading("Age-associated differences")
legend_note(run_dir, FIG5, "a", paste(
    age_panel$note, "Gating sensitivities are in figureS_aging_axis b."))

## ------------------------------------------------ b. nicotine, the FDR result
##
## 2026-12-10 redesign: the panel shows the nicotine families only, the
## exposure the Results text reports, because every family passing FDR is a
## nicotine family. That is a guard, not an assumption: if any other family
## ever passes, the panel would hide a result and the build stops. Every
## eligible family stays in figureS_environmental_axis.
fdr_hit <- env$eax[primary_fdr < 0.05]
if (nrow(fdr_hit) == 0L || any(fdr_hit$exposure != "nicotine")) {
    stop("The FDR-passing exposure families are no longer all nicotine (",
         paste(unique(fdr_hit$exposure), collapse = ", "), "). Panel b shows ",
         "nicotine only; re-read Module 10 before rebuilding.")
}
nic <- copy(env$rel[exposure == "nicotine"])
STRATUM_SHORT <- c(all = "All donors", schizophrenia = "Schizophrenia\ncases")
stopifnot(all(nic$stratum %in% names(STRATUM_SHORT)))
nic[, fam := factor(STRATUM_SHORT[stratum], levels = rev(unname(STRATUM_SHORT)))]
## The window is the data's own, so nothing is clipped and no estimate is
## printed off-scale; the shared window of the supplement is for 9 families.
LIM_B <- range(c(0, nic$primary_ci_lower, nic$primary_ci_upper))
LIM_B <- LIM_B + c(-0.04, 0.16) * diff(LIM_B)
nic[, offscale := FALSE]
pEnv <- panel_environmental(nic, LIM_B, legend = TRUE) +
    panel_heading("Nicotine exposure")
n_raw_nic <- env$eax[exposure == "nicotine" & primary_scale == "raw", .N]
legend_note(run_dir, FIG5, "b", paste0(
    "Exploratory gradient in nicotine-explained methylation variance per SD of ",
    "relative local genetic influence, on the ratio scale, with 95% intervals. ",
    "Stars give the FDR call within region. Open circle, no stars: the DLPFC ",
    "call in schizophrenia cases, which is undetermined across bootstrap seeds. ",
    "Nicotine families are the only ones that pass FDR (",
    nrow(fdr_hit), " of ", nrow(env$eax), " exposure families). ",
    n_raw_nic, " nicotine family has no positive mean exposure-explained ",
    "variance, so no ratio exists and it is not drawn (caudate, schizophrenia ",
    "cases). Every eligible family is in figureS_environmental_axis. Signed ",
    "gradients only: no percentage may be attached to any estimate."))

## ------------------------------- c. every trait, schizophrenia marked in place
##
## 2026-12-10 redesign: the category view and schizophrenia's place in the
## distribution were two panels; they are now one. The 63 traits are drawn on
## one shared axis per region, with the interquartile range, the median and
## schizophrenia under the SAME lead-variant rule (stage 17's uniform rule),
## so the comparison stays inside one distribution. The category view moved
## to figureS_schizophrenia_application e.
##
## The estimate is a logistic coefficient: the log-odds that a VMR lies
## within the flank of a trait's lead variant, per SD of the score. The old
## label "axis estimate (score SD)" misstated it as a score difference.
dist <- traits[in_distribution == TRUE & model == PRIMARY_MODEL &
               is.finite(estimate)]
dist[, region := as_region(region)]
dist[, sig := fifelse(q < 0.05, "q < 0.05", "q \u2265 0.05")]
scz <- summ[model == PRIMARY_MODEL, .(region, scz_estimate, distribution_median,
                                      distribution_q25, distribution_q75,
                                      scz_percentile_in_distribution,
                                      n_traits_in_distribution, scz_p)]
scz[, region := as_region(region)]
## The summary's reference values must be the distribution the panel draws.
ref_chk <- merge(dist[, .(m = median(estimate), n = .N), by = region], scz,
                 by = "region")
ref_chk[, pct := vapply(seq_len(.N), function(i)
    dist[region == ref_chk$region[i], mean(estimate < ref_chk$scz_estimate[i])],
    numeric(1))]
if (ref_chk[, any(abs(m - distribution_median) > 1e-9 | n != n_traits_in_distribution |
                  abs(pct - scz_percentile_in_distribution) > 1e-9)]) {
    stop("Stage 17's median, n or schizophrenia percentile no longer matches ",
         "the traits panel c draws.")
}
scz[, pct_lab := paste0(percent(scz_percentile_in_distribution, accuracy = 1),
                        " of traits lower")]

## The strongest association in each region (PI, 2026-12-10), labelled in c
## and carried into d: the trait with the largest absolute estimate there.
## It is a different trait in each region. The direction is read from the
## estimate, so the legend says depletion only where it is one. Display names
## come from the GWAS collection's own metadata, never typed here.
meta <- fread(load_config("gwas_negative_controls")$collection$metadata,
              sep = "\t", quote = "")
trait_label <- function(tags) vapply(tags, function(t) {
    l <- meta[Tag == t, new_Phenotype]
    if (length(l) != 1L || !nzchar(l)) stop("No new_Phenotype for ", t, " in the collection metadata.")
    l <- gsub("_", " ", sub("_UKBS?$", "", l))
    paste0(toupper(substr(l, 1, 1)), tolower(substring(l, 2)))
}, character(1), USE.NAMES = FALSE)
dist[, rank_in_region := frank(estimate, ties.method = "min"), by = region]
top_c <- dist[, .SD[which.max(abs(estimate))], by = region]
stopifnot(nrow(top_c) == length(regions))
top_c[, `:=`(top_lab = trait_label(tag),
             direction = fifelse(estimate < 0, "depletion", "enrichment"))]
dist[, highlighted := FALSE]
dist[top_c, highlighted := TRUE, on = .(region, tag)]
TOP_TXT <- top_c[order(region), paste0(tolower(region), " ", top_lab, " (", sprintf("%.2f", estimate),
                                       ", ", direction, ")")]
message("[label] strongest association per region: ", paste(TOP_TXT, collapse = "; "))

pC <- ggplot(dist, aes(estimate, region)) +
    geom_tile(data = scz, aes(x = (distribution_q25 + distribution_q75) / 2,
                              y = region,
                              width = distribution_q75 - distribution_q25),
              height = 0.62, fill = "grey90", inherit.aes = FALSE) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_point(data = dist[highlighted == FALSE],
               aes(colour = region, shape = sig), size = 1.1, stroke = 0.45,
               position = position_jitter(width = 0, height = 0.2, seed = 11)) +
    ## The labelled trait sits on the row's centre line, unjittered, so its
    ## label can point at it.
    geom_point(data = top_c, aes(fill = region), shape = 21, size = 2.3,
               colour = "black", stroke = 0.55) +
    geom_text(data = top_c, aes(label = top_lab), vjust = -1.25, size = 2.3,
              colour = "black") +
    geom_point(data = scz, aes(x = distribution_median), shape = 124,
               size = 4.2, colour = PAL_CHARCOAL) +
    geom_point(data = scz, aes(x = scz_estimate, fill = region), shape = 23,
               size = 2.6, colour = "black", stroke = 0.55) +
    ## Named once, on the top row; the caption key covers the other two.
    geom_text(data = scz[region == levels(region)[1]],
              aes(x = scz_estimate, label = "Schizophrenia"),
              vjust = -1.25, size = 2.3, colour = "black") +
    geom_text(data = scz, aes(label = pct_lab), x = Inf, hjust = 1.02,
              vjust = -1.4, size = 2.2, colour = "grey35") +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_fill_manual(values = REGION_COLORS, guide = "none") +
    scale_shape_manual(values = setNames(c(16, 1), c("q < 0.05", "q \u2265 0.05")),
                       guide = "none") +
    scale_y_discrete(limits = rev, expand = expansion(add = c(0.5, 0.75))) +
    labs(x = paste("Log-odds of proximity to trait loci", LAB_PER_SD), y = NULL,
         caption = paste0("\u25cf trait with q < 0.05   \u25cb q \u2265 0.05   ",
                          "\u25c6 schizophrenia   outlined, strongest association   ",
                          "grey bar, IQR; tick, median")) +
    BASE_THEME + GRID_Y + panel_heading("Complex-trait loci")
legend_note(run_dir, FIG5, "c", paste0(
    "Covariate-adjusted log-odds that a VMR lies within 500 kb of a trait's ",
    "lead variant, per SD of relative local genetic influence, for each of ",
    unique(scz$n_traits_in_distribution), " GWAS traits with 10 or more lead ",
    "variants (filled, q < 0.05). Grey bar, interquartile range; tick, median. ",
    "Diamond, schizophrenia (PGC3) under the same lead-variant rule, with the ",
    "share of traits whose estimate is lower. Outlined circle, the trait with ",
    "the strongest association in each region (largest absolute estimate): ",
    paste(TOP_TXT, collapse = "; "), "; each is also marked in d. ",
    "Psychiatric and other traits, and ",
    "the traits by GWAS category, are in figureS_schizophrenia_application c ",
    "and e. GWAS loci were defined from European or European-dominated summary ",
    "statistics; the methylation cohort is admixed African American. Extended ",
    "MHC excluded for every trait."))

## ---------------------- d. what a trait's estimate tracks: accessible chromatin
##
## One trait per point: the enrichment of its loci for accessible chromatin
## (stage 18, log odds ratio of a VMR near a trait lead carrying the
## annotation) against its panel-c estimate. The Spearman rho printed is
## stage 18's axis-link value, and the build stops unless the points
## reproduce it. Every annotation, in both mappability arms, is
## figureS_schizophrenia_application d.
SC_ANNOT <- "accessible_any"
sc_all <- arch[annotation == SC_ANNOT & adjustment == "technical" &
               arm == "all_vmrs" & !(skipped %in% c(TRUE, "TRUE"))]
sc <- sc_all[in_distribution %in% c(TRUE, "TRUE") & is.finite(estimate) &
             is.finite(axis_estimate)]
sc_scz <- sc_all[tag == "PGC3_SCZ"]
stopifnot(nrow(sc_scz) == length(regions))

## The y value must be the very estimate panel c draws.
y_chk <- merge(sc[, .(tag, region = as_region(region), axis_estimate)],
               dist[, .(tag, region, estimate)], by = c("tag", "region"))
if (nrow(y_chk) != nrow(sc) || y_chk[, max(abs(axis_estimate - estimate))] > 1e-12) {
    stop("Stage 18's axis_estimate no longer equals the stage 17 estimate of ",
         "panel c for every trait.")
}
rho_sc <- axlink[annotation == SC_ANNOT & adjustment == "technical" &
                 arm == "all_vmrs", .(region, spearman_rho, q, n_traits)]
rho_chk <- merge(sc[, .(rho = cor(estimate, axis_estimate, method = "spearman"),
                        n = .N), by = region], rho_sc, by = "region")
if (nrow(rho_chk) != length(regions) ||
    rho_chk[, any(abs(rho - spearman_rho) > 1e-9 | n != n_traits)]) {
    stop("The scatter no longer reproduces stage 18's axis-link Spearman rho.")
}
for (d in c("sc", "sc_scz", "rho_sc")) {
    x <- get(d); x[, region := as_region(region)]; assign(d, x)
}
## The traits labelled in c, region by region.
sc_top <- merge(sc, top_c[, .(region, tag, top_lab)], by = c("region", "tag"))
if (nrow(sc_top) != length(regions)) {
    stop("A trait labelled in c has no stage-18 point in its region.")
}
sc[, rlab := ""]
sc[sc_top, rlab := i.top_lab, on = .(region, tag)]
rho_sc[, `:=`(lab_rho = sprintf("rho == '%s'", sprintf("%.2f", spearman_rho)),
              lab_q = sprintf("italic(q) == '%s' %%*%% 10^%d",
                              sprintf("%.1f", q / 10^floor(log10(q))),
                              as.integer(floor(log10(q)))))]
rho_sc[, lab_rho := sub("'-", "'\u2212", lab_rho)]

pD <- ggplot(sc, aes(estimate, axis_estimate, colour = region)) +
    geom_hline(yintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_point(size = 1.1, alpha = 0.8) +
    geom_point(data = sc_scz, aes(fill = region), shape = 23, size = 2.4,
               colour = "black", stroke = 0.55) +
    geom_point(data = sc_top, aes(fill = region), shape = 21, size = 2.3,
               colour = "black", stroke = 0.55) +
    ## Repelled against every point of the facet, labelled or not: a label
    ## given only its own point lands on its neighbours.
    ggrepel::geom_text_repel(data = sc, aes(label = rlab),
                             size = 2.3, colour = "black", box.padding = 0.4,
                             point.padding = 0.15, segment.size = 0.3,
                             min.segment.length = 0, max.overlaps = Inf,
                             seed = 3) +
    geom_text(data = rho_sc, aes(label = lab_rho), x = Inf, y = Inf,
              hjust = 1.08, vjust = 1.5, size = 2.4, parse = TRUE,
              colour = "black") +
    geom_text(data = rho_sc, aes(label = lab_q), x = Inf, y = Inf,
              hjust = 1.06, vjust = 2.9, size = 2.4, parse = TRUE,
              colour = "black") +
    facet_wrap(~ region, nrow = 1) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_fill_manual(values = REGION_COLORS, guide = "none") +
    labs(x = "Accessible-chromatin enrichment at trait loci (log-odds)",
         y = "Log-odds of proximity\nper SD (as in c)",
         caption = "\u25c6 schizophrenia   outlined, strongest association in c") +
    BASE_THEME + GRID_Y + panel_heading("Accessible chromatin at trait loci")
legend_note(run_dir, FIG5, "d", paste0(
    "One point per trait (n = ", paste(rho_sc$n_traits, collapse = "/"),
    " with a stage-18 fit, caudate/DLPFC/hippocampus): the enrichment of its ",
    "loci for accessible chromatin (log odds ratio, technical covariates) ",
    "against its estimate in c. Spearman rho and its BH q across traits; ",
    "diamond, schizophrenia under the same rule, not part of rho; outlined ",
    "circle, the region's strongest association, as in c. Every ",
    "annotation, in all VMRs and under the high-mappability restriction, is in ",
    "figureS_schizophrenia_application d; no trait reaches q < 0.05 for LINE/L1 ",
    "enrichment (0 of ", nrow(l1), " tests). Overlap only: no activity claim ",
    "follows."))

## ------------------------------------------------------------------ assemble
STEM <- FIG5
figure <- (
    ((pAge | pEnv) + plot_layout(widths = c(0.85, 1.15))) /
    pC / pD
) + plot_layout(heights = c(0.85, 1.0, 0.95)) +
    fig_tags() & TAG_THEME_HEADED

save_figure(figure, STEM, width = FIG_WIDTH_FULL, height = 7.6,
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
write_source_data(nic[, !c("fam", "offscale", "off_lab")], paste0(STEM, "_panel_b"),
                  env$runs,
                  "_m/combined/environmental-axis-per-region-{cohort}.tsv", SCRIPT,
                  paste("exposure == 'nicotine' and primary_scale != 'raw' (a raw",
                        "family has mean(omega) <= 0 and no ratio exists); every",
                        "FDR-passing family is a nicotine family; all eligible",
                        "families are figureS_environmental_axis; exploratory, signed",
                        "gradients only"),
                  data_dir)
sd(dist[, .(region, model, tag, category, role, n_leads, n_linked, n_background,
            estimate, se, p, q, rank_in_region, highlighted)],
   "panel_c", "_m/combined/scz-negative-control-traits-{cohort}.tsv",
   paste("in_distribution == TRUE; model ==", PRIMARY_MODEL, "; estimate is the",
         "log-odds of trait-locus proximity per SD of the score. The schizophrenia",
         "diamond, median, IQR and percentile are trait_distribution_summary",
         "(model ==", PRIMARY_MODEL, "). highlighted marks, in each region, the",
         "trait with the largest absolute estimate, labelled with new_Phenotype",
         "from the collection metadata.", ANC))
sd(merge(sc[, .(region, tag, category, annotation, adjustment, arm,
                accessible_estimate = estimate, axis_estimate, rlab)],
         rho_sc[, .(region, spearman_rho, q, n_traits)], by = "region")[,
         highlighted := rlab != ""][],
   "panel_d", "_m/combined/scz-locus-architecture-{cohort}.tsv + scz-locus-architecture-axis-link-{cohort}.tsv",
   paste("annotation == 'accessible_any'; adjustment == 'technical'; arm ==",
         "'all_vmrs'; in_distribution == TRUE; skipped == FALSE. accessible_estimate",
         "is the log odds ratio of a trait-linked VMR carrying the annotation;",
         "axis_estimate equals panel_c estimate. spearman_rho and q are the",
         "axis-link row and are reproduced from these points. Schizophrenia",
         "(tag PGC3_SCZ, in_distribution FALSE) is drawn as a diamond and is",
         "not part of rho."))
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
