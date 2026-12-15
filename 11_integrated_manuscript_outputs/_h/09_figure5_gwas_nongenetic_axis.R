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
## contrast moved to figureS_schizophrenia_application (b). The code called it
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
## AGENTS.md 7.8 rule 1 and 11 both require the depletion be written as a
## property of trait-associated loci with schizophrenia as a typical example.
## Until 2026-12-14 that kept schizophrenia out of a panel of its own. The
## Results now lead the GWAS section with Module 09's published-locus result,
## so the PI gave it panel c (2026-12-14), and panel d, beside it, is the
## trait distribution that shows the depletion is trait-general: rule 1 still
## binds every legend, and c never reads as schizophrenia-specific. The
## schizophrenia locus evidence -- prioritized loci, meQTL support, coupling,
## colocalization -- is figureS_schizophrenia_application and, for the
## evidence tiers, figureS_scz_donor_concordance a.
##
## Module 09's decision 2 is scz_application_retention = RETAIN_MAIN_TEXT, and
## that is honoured: panel c is Module 09's primary estimate (PGC3's published
## loci), and in d and e schizophrenia is a marked example among the other
## traits. Its estimate there is stage 17's uniform-rule one (PGC3 under the
## same lead-variant rule as every other trait), not the published-locus one,
## so it is compared inside one distribution.
##
## Panels, in rendered order (Genome Research redesign, 2026-12-10)
##   a  the age gradient per region (shared with figureS_aging_axis a, whose
##      panel b keeps the gating sensitivities)
##   b  the nicotine gradients, the only exposure families that pass FDR (every
##      eligible family is figureS_environmental_axis)
##   c  proximity to PGC3's published schizophrenia loci per region, Module
##      09's primary (2026-12-14; figureS_schizophrenia_application a)
##   d  every trait's estimate on one axis per region, with the interquartile
##      range, the median and schizophrenia marked in place, rows aligned
##      with c
##   e  what a trait's estimate tracks: accessible-chromatin enrichment of its
##      loci, one point per trait
## The category view and the annotation-by-arm correlation matrix moved to
## figureS_schizophrenia_application c and e.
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
##    restriction, so figureS_schizophrenia_application e shows BOTH arms;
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
## the high-mappability arm beside it in figureS_schizophrenia_application e.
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
## The manuscript's Figure 5 was finished by hand in Inkscape (manuscript
## commit 58bebff, 2026-12-11): shorter headings, and the symbol keys moved
## from the panels into the legend. The PI's wording is carried here
## (2026-12-14) so the rebuilt figure keeps it; the supplement's copies of
## these panels keep their keys.
## The legend explains the dagger.
pAge <- age_panel$plot + labs(caption = NULL) +
    panel_heading("Age-associated methylation")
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
    ## The legend explains the stars and the open circle (see the note above a).
    labs(x = paste0("Nicotine-associated methylation gradient\n", LAB_PER_SD),
         caption = NULL) +
    panel_heading("Nicotine-associated methylation")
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

## ------------------------------- d. every trait, schizophrenia marked in place
##
## 2026-12-10 redesign: the category view and schizophrenia's place in the
## distribution were two panels; they are now one. The 63 traits are drawn on
## one shared axis per region, with the interquartile range, the median and
## schizophrenia under the SAME lead-variant rule (stage 17's uniform rule),
## so the comparison stays inside one distribution. The category view moved
## to figureS_schizophrenia_application c.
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
         "the traits panel d draws.")
}
## "SCZ: 25th percentile" (PI, 2026-12-10): "25% of traits lower" read as
## ambiguous. The percentile is the share of traits with a lower estimate.
ordinal <- function(k) {
    suf <- ifelse(k %% 100 %in% 11:13, "th",
                  c("th", "st", "nd", "rd", rep("th", 6))[k %% 10 + 1])
    paste0(k, suf)
}
scz[, pct_lab := paste0("SCZ: ", ordinal(round(100 * scz_percentile_in_distribution)),
                        " percentile")]

## ------------------------------------- c. PGC3's published schizophrenia loci
##
## The result the Results lead the GWAS section with (PI, 2026-12-14):
## proximity to PGC3's published genome-wide significant loci, Module 09's
## primary (figureS_schizophrenia_application a). Same scale as d --
## covariate-adjusted logistic log-odds per SD, the same four technical
## covariates -- but a different locus definition (PGC3's published loci, not
## stage 17's lead variants), so it is drawn as its own panel and takes no part
## in d's distribution or percentile. Its rows line up with d's, which carries
## no region labels of its own.
pub <- rbindlist(lapply(regions, function(r) {
    d <- fread(file.path(V2_ROOT, "09_schizophrenia_gwas_loci", "_m", "runs",
                         SCZ[[r]], "results", "architecture-axis-tests.tsv"))
    d[predictor == "local_snp_contribution_score_z" & model == "logistic_adjusted"][
        , region := r][]
}), fill = TRUE)
if (nrow(pub) != length(regions) || !all(pub$direction == "lower_in_scz_linked")) {
    stop("Module 09's published-locus contrast is no longer one depletion per ",
         "region; panel c is written as one.")
}
pub[, `:=`(region = as_region(region), lo = estimate - 1.96 * std_error,
           hi = estimate + 1.96 * std_error)]
## Every published locus is tested in every region, linked to a VMR or not.
PUB_N <- unique(vapply(regions, function(r) uniqueN(fread(file.path(
    V2_ROOT, "09_schizophrenia_gwas_loci", "_m", "runs", SCZ[[r]], "results",
    "locus-evidence.tsv"))$locus_id), integer(1)))
stopifnot(length(PUB_N) == 1L)
LIM_PUB <- range(c(0, pub$lo, pub$hi))
LIM_PUB <- LIM_PUB + c(-0.08, 0.08) * diff(LIM_PUB)
pSCZ <- ggplot(pub, aes(estimate, region, colour = region)) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    errorbar_h(aes(xmin = lo, xmax = hi), linewidth = 0.45) +
    geom_point(size = 2.1) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    ## Same limits and expansion as d, so the rows line up.
    scale_y_discrete(limits = rev, expand = expansion(add = c(0.5, 0.85))) +
    scale_x_continuous(limits = LIM_PUB, breaks = scales::breaks_pretty(4)) +
    labs(x = paste0("Log-odds of schizophrenia-locus proximity\n", LAB_PER_SD),
         y = NULL) +
    BASE_THEME + GRID_Y + panel_heading("Schizophrenia GWAS locus proximity")
legend_note(run_dir, FIG5, "c", paste0(
    "Covariate-adjusted log-odds that a VMR lies within 500 kb of one of ",
    "PGC3's ", PUB_N, " published genome-wide significant schizophrenia loci, ",
    "per SD of relative local genetic influence, with 95% intervals; adjusted ",
    "for VMR length, CpG count, GC content and mappability (Module 09's primary ",
    "estimate, figureS_schizophrenia_application a). The depletion is a ",
    "property of trait-associated loci, not of schizophrenia: d places ",
    "schizophrenia among the other traits under one lead-variant rule, a ",
    "different locus definition. The loci come from a mostly European ",
    "multi-ancestry GWAS; the methylation cohort is admixed African American."))



## The strongest-association labels of revision 3 were dropped at the PI's
## request (2026-12-10); schizophrenia is the only trait named.
dist[, rank_in_region := frank(estimate, ties.method = "min"), by = region]

pC <- ggplot(dist, aes(estimate, region)) +
    geom_tile(data = scz, aes(x = (distribution_q25 + distribution_q75) / 2,
                              y = region,
                              width = distribution_q75 - distribution_q25),
              height = 0.62, fill = "grey90", inherit.aes = FALSE) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_point(aes(colour = region, shape = sig), size = 1.1, stroke = 0.45,
               position = position_jitter(width = 0, height = 0.2, seed = 11)) +
    geom_point(data = scz, aes(x = distribution_median), shape = 124,
               size = 4.2, colour = PAL_CHARCOAL) +
    geom_point(data = scz, aes(x = scz_estimate, fill = region), shape = 23,
               size = 2.6, colour = "black", stroke = 0.55) +
    ## Named once, on the top row; the caption key covers the other two.
    geom_text(data = scz[region == levels(region)[1]],
              aes(x = scz_estimate, label = "Schizophrenia"),
              vjust = -1.25, size = 2.3, colour = "black") +
    ## Above the jitter band (+/- 0.2), so no trait point sits under it.
    geom_text(data = scz, aes(label = pct_lab), x = Inf, hjust = 1.02,
              vjust = -2.3, size = 2.2, colour = "grey35") +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_fill_manual(values = REGION_COLORS, guide = "none") +
    scale_shape_manual(values = setNames(c(16, 1), c("q < 0.05", "q \u2265 0.05")),
                       guide = "none") +
    scale_y_discrete(limits = rev, expand = expansion(add = c(0.5, 0.85))) +
    ## The PI's shortened wording (2026-12-10), with the shared vocabulary.
    labs(x = paste0("Log-odds of GWAS locus proximity\n", LAB_PER_SD),
         y = NULL,
         ## The bar and tick are in the legend (see the note above a).
         caption = paste0("\u25cf trait with q < 0.05   \u25cb q \u2265 0.05   ",
                          "\u25c6 schizophrenia")) +
    BASE_THEME + GRID_Y + panel_heading("Multi-trait GWAS locus proximity") +
    ## The region labels are c's, beside it on the same rows.
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
legend_note(run_dir, FIG5, "d", paste0(
    "Covariate-adjusted log-odds that a VMR lies within 500 kb of a trait's ",
    "lead variant, per SD of relative local genetic influence, for each of ",
    unique(scz$n_traits_in_distribution), " GWAS traits with 10 or more lead ",
    "variants (filled, q < 0.05). Grey bar, interquartile range; tick, median. ",
    "Diamond, schizophrenia (PGC3) under the same lead-variant rule, with its ",
    "percentile among the traits (the share with a lower estimate). ",
    "Psychiatric and other traits, and ",
    "the traits by GWAS category, are in figureS_schizophrenia_application b ",
    "and c. GWAS loci were defined from European or European-dominated summary ",
    "statistics; the methylation cohort is admixed African American. Extended ",
    "MHC excluded for every trait."))

## ---------------------- e. what a trait's estimate tracks: accessible chromatin
##
## One trait per point: the enrichment of its loci for accessible chromatin
## (stage 18, log odds ratio of a VMR near a trait lead carrying the
## annotation) against its panel-d estimate. The Spearman rho printed is
## stage 18's axis-link value, and the build stops unless the points
## reproduce it. Every annotation, in both mappability arms, is
## figureS_schizophrenia_application e.
SC_ANNOT <- "accessible_any"
sc_all <- arch[annotation == SC_ANNOT & adjustment == "technical" &
               arm == "all_vmrs" & !(skipped %in% c(TRUE, "TRUE"))]
sc <- sc_all[in_distribution %in% c(TRUE, "TRUE") & is.finite(estimate) &
             is.finite(axis_estimate)]
sc_scz <- sc_all[tag == "PGC3_SCZ"]
stopifnot(nrow(sc_scz) == length(regions))

## The y value must be the very estimate panel d draws.
y_chk <- merge(sc[, .(tag, region = as_region(region), axis_estimate)],
               dist[, .(tag, region, estimate)], by = c("tag", "region"))
if (nrow(y_chk) != nrow(sc) || y_chk[, max(abs(axis_estimate - estimate))] > 1e-12) {
    stop("Stage 18's axis_estimate no longer equals the stage 17 estimate of ",
         "panel d for every trait.")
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
rho_sc[, `:=`(lab_rho = sprintf("rho == '%s'", sprintf("%.2f", spearman_rho)),
              lab_q = sprintf("italic(q) == '%s' %%*%% 10^%d",
                              sprintf("%.1f", q / 10^floor(log10(q))),
                              as.integer(floor(log10(q)))))]
rho_sc[, lab_rho := sub("'-", "'\u2212", lab_rho)]

pD <- ggplot(sc, aes(estimate, axis_estimate, colour = region)) +
    geom_hline(yintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.35) +
    geom_point(size = 1.1, alpha = 0.8) +
    ## A thin least-squares line to show the direction (PI, 2026-12-10). It is
    ## descriptive: the test is the Spearman rho printed beside it, and like
    ## rho it is fitted to the traits only, not schizophrenia.
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4,
                colour = "grey25") +
    geom_point(data = sc_scz, aes(fill = region), shape = 23, size = 2.4,
               colour = "black", stroke = 0.55) +
    geom_text(data = rho_sc, aes(label = lab_rho), x = Inf, y = Inf,
              hjust = 1.08, vjust = 1.5, size = 2.4, parse = TRUE,
              colour = "black") +
    geom_text(data = rho_sc, aes(label = lab_q), x = Inf, y = Inf,
              hjust = 1.06, vjust = 2.9, size = 2.4, parse = TRUE,
              colour = "black") +
    ## The diamond's key sits in each facet, as in the PI's hand edit; the
    ## legend explains the line (see the note above a).
    geom_text(data = rho_sc, label = "\u25c6 schizophrenia", x = -Inf, y = -Inf,
              hjust = -0.08, vjust = -0.9, size = 2.4, colour = "black") +
    facet_wrap(~ region, nrow = 1) +
    scale_colour_manual(values = REGION_COLORS, guide = "none") +
    scale_fill_manual(values = REGION_COLORS, guide = "none") +
    labs(x = "Accessible-chromatin enrichment at trait loci (log-odds)",
         y = "Log-odds of proximity\nper SD (as in d)") +
    BASE_THEME + GRID_Y + panel_heading("Chromatin context of GWAS-linked VMRs")
legend_note(run_dir, FIG5, "e", paste0(
    "One point per trait (n = ", paste(rho_sc$n_traits, collapse = "/"),
    " with a stage-18 fit, caudate/DLPFC/hippocampus): the enrichment of its ",
    "loci for accessible chromatin (log odds ratio, technical covariates) ",
    "against its estimate in d. Spearman rho and its BH q across traits; ",
    "diamond, schizophrenia under the same rule, not part of rho; thin line, ",
    "least-squares fit to the traits, descriptive only. Every ",
    "annotation, in all VMRs and under the high-mappability restriction, is in ",
    "figureS_schizophrenia_application e; no trait reaches q < 0.05 for LINE/L1 ",
    "enrichment (0 of ", nrow(l1), " tests). Overlap only: no activity claim ",
    "follows."))

## ------------------------------------------------------------------ assemble
STEM <- FIG5
## c and d share a row, c first because the Results cite it first; d carries
## no region labels of its own (pC and pD are named for their letters before
## 2026-12-14, when c was added).
figure <- (
    ((pAge | pEnv) + plot_layout(widths = c(0.85, 1.15))) /
    ((pSCZ | pC) + plot_layout(widths = c(0.38, 0.62))) /
    pD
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
sd(pub, "panel_c", "results/architecture-axis-tests.tsv",
   paste("predictor == 'local_snp_contribution_score_z'; model ==",
         "'logistic_adjusted'; lo/hi = estimate +/- 1.96 std_error. PGC3's",
         "published genome-wide significant loci, Module 09's primary; not part",
         "of panel d's distribution.", ANC))
sd(dist[, .(region, model, tag, category, role, n_leads, n_linked, n_background,
            estimate, se, p, q, rank_in_region)],
   "panel_d", "_m/combined/scz-negative-control-traits-{cohort}.tsv",
   paste("in_distribution == TRUE; model ==", PRIMARY_MODEL, "; estimate is the",
         "log-odds of trait-locus proximity per SD of the score. The schizophrenia",
         "diamond, median, IQR and percentile are trait_distribution_summary",
         "(model ==", PRIMARY_MODEL, ").", ANC))
sd(merge(sc[, .(region, tag, category, annotation, adjustment, arm,
                accessible_estimate = estimate, axis_estimate)],
         rho_sc[, .(region, spearman_rho, q, n_traits)], by = "region"),
   "panel_e", "_m/combined/scz-locus-architecture-{cohort}.tsv + scz-locus-architecture-axis-link-{cohort}.tsv",
   paste("annotation == 'accessible_any'; adjustment == 'technical'; arm ==",
         "'all_vmrs'; in_distribution == TRUE; skipped == FALSE. accessible_estimate",
         "is the log odds ratio of a trait-linked VMR carrying the annotation;",
         "axis_estimate equals panel_d estimate. spearman_rho and q are the",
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
