#### 11 / shared: the coupling-example scatters (Figure 4c and Fig. S9c) ####
##
## 08a_figure4_coupling_examples.R writes two example sets to a run's tables/:
## "main" (extended MHC excluded) for Figure 4c, and "supplement" (MHC kept)
## for Fig. S9c. Both panels draw the same kind of scatter, so the reading,
## the checks, the drawing and the legend text live here once. Source after
## 00_figure_theme.R.

COUPLING_MODALITIES <- c(expression_nearest_gene = "expression", psi = "splicing")
## A set holds one or more picks per modality: Figure 4c the median-FDR pair,
## Fig. S9c the median-FDR and the lowest-FDR pair. Facets run modality by
## modality, picks in this order.
COUPLING_PICKS <- c(median = "Median FDR", strongest = "Lowest FDR")
COUPLING_PICK_TEXT <- c(median = "median-FDR pair", strongest = "lowest-FDR pair")
COUPLING_EVENT_TYPES <- c(SE = "skipped exon", A3 = "alternative 3' site",
                          A5 = "alternative 5' site", RI = "retained intron",
                          AF = "alternative first exon", AL = "alternative last exon",
                          MX = "mutually exclusive exons")

#' Read one example set and check it against the runs the caller resolved.
#'
#' `lgv` and `tsc` are the accepted Module 02 and 07 run ids, named by region.
#' 08a stops unless every pair reproduces Module 07's stored r, n and df, so a
#' table here is a reproduced example; a missing table means 08a did not run
#' for this run, and the build stops rather than draw a figure without it.
read_coupling_examples <- function(run_dir, set, lgv, tsc) {
    ex_f  <- file.path(run_dir, "tables", "figure4-coupling-examples.tsv")
    sel_f <- file.path(run_dir, "tables", "figure4-coupling-examples-selection.tsv")
    if (!file.exists(ex_f) || !file.exists(sel_f)) {
        stop("No coupling examples in ", dirname(ex_f), "; run ",
             "08a_figure4_coupling_examples.R for this run first.")
    }
    ex  <- data.table::fread(ex_f)[example_set == set]
    sel <- data.table::fread(sel_f)[example_set == set]
    if (!setequal(sel$modality, names(COUPLING_MODALITIES)) ||
        !all(sel$pick %in% names(COUPLING_PICKS)) ||
        anyDuplicated(sel[, .(modality, pick)]) ||
        length(unique(table(sel$modality))) != 1L ||
        nrow(ex) != sum(sel$n_donors)) {
        stop("Example set '", set, "' does not hold the same picks for every ",
             "modality, with every donor row.")
    }
    sel <- sel[order(match(modality, names(COUPLING_MODALITIES)),
                     match(pick, names(COUPLING_PICKS)))]
    stopifnot(all(abs(sel$r_recomputed - sel$r) < 1e-8),
              all(sel$n_donors == sel$n), all(sel$df_recomputed == sel$df))
    reg <- unique(sel$region)
    stopifnot(length(reg) == 1L, reg %in% names(lgv), reg %in% names(tsc))
    ## The examples must come from the runs this figure reads.
    stopifnot(all(sel$source_run_id == paste(lgv[[reg]], tsc[[reg]], sep = ";")))
    if (sel[modality == "psi", anyNA(COUPLING_EVENT_TYPES[event_type])]) {
        stop("An example has an unlabelled splicing event type.")
    }
    list(ex = ex, sel = sel, region = reg)
}

## FDR as m x 10^e with Unicode superscripts, so the label is plain text.
COUPLING_SUP <- c("-" = "\u207b", "0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2",
                  "3" = "\u00b3", "4" = "\u2074", "5" = "\u2075", "6" = "\u2076",
                  "7" = "\u2077", "8" = "\u2078", "9" = "\u2079")
coupling_fmt_fdr <- function(q) {
    if (q >= 0.001) return(sprintf("%.3f", q))
    e <- floor(log10(q))
    sprintf("%.1f \u00d7 10%s", q / 10^e,
            paste(COUPLING_SUP[strsplit(as.character(e), "")[[1]]], collapse = ""))
}
coupling_coord <- function(id) {
    m <- regmatches(id, regexec("^(chr[^:]+):([0-9]+)-([0-9]+)$", id))[[1]]
    stopifnot(length(m) == 4L)
    sprintf("%s:%s\u2013%s", m[2], format(as.numeric(m[3]), big.mark = ","),
            format(as.numeric(m[4]), big.mark = ","))
}

#' The donor scatters, one facet per pair (expression first, then by pick).
#'
#' Strips name the gene and the modality only; the event type and coordinates
#' go in the legend (a strip at half the page width holds about 20 characters).
#' With more than one pick per modality, the label names the pick.
#' The label is left-aligned at a data position: a negative hjust on a two-line
#' label shifts each line by its own width, which indented the second line.
coupling_example_plot <- function(eg) {
    ex <- data.table::copy(eg$ex); sel <- data.table::copy(eg$sel)
    sel[, strip := paste(gene_symbol, COUPLING_MODALITIES[modality])]
    if (anyDuplicated(sel$strip)) stop("Two example pairs would share a strip label.")
    sel[, strip := factor(strip, levels = strip)]   # sel is in facet order
    sel[, stat_lab := sprintf("r = %.2f\nFDR = %s", r, vapply(fdr, coupling_fmt_fdr, ""))]
    if (uniqueN(sel$pick) > 1L) sel[, stat_lab := paste0(COUPLING_PICKS[pick], "\n", stat_lab)]
    ex <- merge(ex, sel[, .(modality, pick, strip)], by = c("modality", "pick"))
    lim <- range(c(ex$methylation_resid_z, ex$feature_resid_z)) * 1.05
    ## Headroom above the donors for the label, so it never overprints a point:
    ## a tenth of the range per label line.
    n_lines <- max(lengths(strsplit(sel$stat_lab, "\n", fixed = TRUE)))
    ylim <- c(lim[1], lim[2] + 0.1 * n_lines * diff(lim))
    sel[, `:=`(lab_x = lim[1] + 0.03 * diff(lim), lab_y = ylim[2])]
    ggplot(ex, aes(methylation_resid_z, feature_resid_z)) +
        geom_hline(yintercept = 0, colour = PAL_NULL, linewidth = 0.3) +
        geom_vline(xintercept = 0, colour = PAL_NULL, linewidth = 0.3) +
        geom_point(size = 0.75, alpha = 0.7, stroke = 0,
                   colour = REGION_COLORS[[REGION_LABELS[[eg$region]]]]) +
        ## Least-squares line: on standardised residuals its slope is r.
        geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.45,
                    colour = "grey20") +
        geom_text(data = sel, aes(x = lab_x, y = lab_y, label = stat_lab), hjust = 0,
                  vjust = 1, size = 2.2, colour = "grey15", lineheight = 0.95) +
        facet_wrap(~ strip, nrow = 1) +
        scale_x_continuous(breaks = seq(-6, 6, 2)) +
        scale_y_continuous(breaks = seq(-6, 6, 2)) +
        coord_fixed(xlim = lim, ylim = ylim) +
        labs(x = "VMR methylation (adjusted, SD units)",
             y = "Expression or PSI\n(adjusted, SD units)") +
        ## Strips at the main-figure size (HEADING_THEME's 8.5 pt) in both
        ## figures: at the supplement's 10 pt, "SPATC1L expression" overflowed.
        BASE_THEME + theme(panel.spacing.x = unit(6, "pt"),
                           strip.text = element_text(face = "bold", size = 8.5))
}

#' One clause per pair, in facet order: coordinates, feature, distance, r, FDR.
coupling_example_pairs_text <- function(sel) {
    sel <- sel[order(match(modality, names(COUPLING_MODALITIES)),
                     match(pick, names(COUPLING_PICKS)))]
    lead <- if (data.table::uniqueN(sel$pick) > 1L) {
        paste0(COUPLING_PICK_TEXT[sel$pick], ", ")
    } else ""
    feat <- data.table::fifelse(
        sel$modality == "psi",
        paste0(data.table::fifelse(grepl("^[aeiou]", COUPLING_EVENT_TYPES[sel$event_type]),
                                   "an ", "a "),
               COUPLING_EVENT_TYPES[sel$event_type], " event in ", sel$gene_symbol),
        paste("the expression of", sel$gene_symbol))
    paste(sprintf("%s%s with %s (%s; %.1f kb apart; r = %.2f, FDR = %.2g)",
                  lead, vapply(sel$vmr_id, coupling_coord, ""), feat, sel$feature_id,
                  sel$distance / 1000, sel$r, sel$fdr), collapse = "; ")
}

coupling_mhc_text <- function(sel) {
    b <- strsplit(unique(sel$mhc_hg38), ";", fixed = TRUE)[[1]]
    paste(vapply(b, function(x) {
        m <- regmatches(x, regexec("^(chr[^:]+):([0-9]+)-([0-9]+)$", x))[[1]]
        sprintf("%s:%g\u2013%g Mb", m[2], as.numeric(m[3]) / 1e6, as.numeric(m[4]) / 1e6)
    }, ""), collapse = ", ")
}

COUPLING_DONOR_TEXT <- paste(
    "Each point is a donor: methylation and the feature after removing the RNA",
    "covariates (RIN, mitochondrial mapping rate, assigned reads, age, sex, cell",
    "proportions), scaled to unit SD; the line is the least-squares fit, whose",
    "slope is the correlation r. Recomputed for this figure and checked against",
    "Module 07's stored statistics. A correlation in donors, not evidence that",
    "methylation regulates the feature.")
