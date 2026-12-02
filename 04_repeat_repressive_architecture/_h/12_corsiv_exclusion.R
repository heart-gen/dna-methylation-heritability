#!/usr/bin/env Rscript
#### 04_repeat_repressive_architecture -- CoRSIV exclusion sensitivity ####
##
## Usage:
##   Rscript _h/12_corsiv_exclusion.R --cohort AA
##   Rscript _h/12_corsiv_exclusion.R --cohort AA --allow-unlocked --run-id <smoke id>
##
## A NON-GATING sensitivity over the three accepted cells, written as its own
## cross-region run (`rra-{cohort}-crossregion-{date}`). It asks whether the
## chromatin and repeat architecture of the primary model extends beyond the
## correlated regions of systemic interindividual variation (CoRSIVs) of
## Gunasekara et al. 2019, which a 2023 study showed to be under strong genetic
## control and flanked by LINE-1 and LTR elements. If the VMRs at the top of
## the local SNP contribution rank were largely CoRSIVs, the Figure 3 result
## would restate that finding rather than extend it.
##
## Three parts, definitions in config/corsiv.yml (pi_locked):
##   census    the fraction of VMRs overlapping a CoRSIV (>= 1 bp) by score
##             decile, and the slope of CoRSIV overlap on the score under the
##             primary covariates; how many CoRSIVs any VMR hits; CoRSIV overlap
##             among quiescent-, LINE/L1- and H3K9me3-overlapping VMRs;
##   refits    the primary model on all VMRs, on VMRs that overlap no CoRSIV,
##             and on VMRs farther than 10 kb from every CoRSIV, in the primary
##             and high-mappability analysis sets;
##   reading   the prespecified rule of config/corsiv.yml -- persists,
##             attenuated or lost -- over each outcome's claim regions.
##
## The model is the primary model of _h/02_test_association.R, rebuilt from the
## same config as in _h/09 and checked, before any refit, to reproduce every
## primary estimate of the accepted cells to 1e-6. If it does not, the stage
## stops. The config provenance check is _h/11's: a comment-only edit to
## repeat_annotations.yml passes, a changed setting stops the stage.
##
## Inference. Each estimate carries its HC3 SE and a delete-one-chromosome
## weighted block-jackknife SE (_h/09). The full-minus-excluded difference is
## tested with the JOINT jackknife -- chromosome k removed from both fits at
## once -- because the excluded set is a subset of the full set.
##
## Provenance. The run records output checksums and finished_at like every
## other run, but is not made read-only (PI direction 2026-12-02).
##
## What it is NOT. It changes no gate, claim, q-value or decision token. Every
## row carries gating = FALSE. Caudate LINE/L1 stays set aside as in the
## primary. CoRSIV overlap is physical overlap with published intervals called
## in other tissues and donors; it is not a claim that a VMR is, or is not,
## systemically variable in these donors.

source(file.path(Sys.getenv("V2_REPO_ROOT", "."), "00_shared", "load.R"))

suppressPackageStartupMessages({
    library(data.table)
    library(sandwich)
    library(lmtest)
    library(GenomicRanges)
})

MODULE <- "04_repeat_repressive_architecture"
MODULE_TAG <- "rra"
PRED <- "local_snp_contribution_score_z"
REPRO_TOL <- 1e-6

opts <- parse_v2_args(require = "cohort")
allow_unlocked <- isTRUE(opts$allow_unlocked)
cohort <- opts$cohort
if (!identical(parse_cell(cohort)$cell_kind, "arm")) {
    stop("The sensitivity runs on a discovery arm's cells, not the cell '", cohort, "'")
}
if (!is.null(opts$run_id) && !allow_unlocked) {
    stop("--run-id may only be given for a smoke run (--allow-unlocked)")
}

annot <- load_config("repeat_annotations")
ccfg <- load_config("corsiv")
assert_locked(list(repeat_annotations = annot, corsiv = ccfg),
              allow_unlocked = allow_unlocked)
regions <- c("caudate", "dlpfc", "hippocampus")
MIN_N <- as.integer(ccfg$min_subset_n)
OUTCOMES <- unlist(ccfg$outcomes)
EXCLUSIONS <- setdiff(names(ccfg$vmr_sets), "all")

## ------------------------------------------------------------ the three cells
up <- lapply(regions, function(re)
    require_accepted_upstream(MODULE, cohort, re, allow_unaccepted = FALSE))
names(up) <- regions
cell_dir <- function(re) file.path(repo_root(), MODULE, "_m", "runs", up[[re]]$run_id)
cell_manifest <- function(re, field) {
    m <- fread(file.path(cell_dir(re), "manifest.tsv"), colClasses = "character")
    v <- m$value[m$field == field]
    if (length(v) != 1L) stop(up[[re]]$run_id, " manifest lacks a unique ", field)
    v
}

## The config the cells were fitted under must say what the config this stage
## reads says (_h/11_rank_geometry_sensitivity.R): recover the version of the
## file the cell checksummed and require its PARSED content to equal the
## current file's.
cfg_sha <- attr(annot, "config_sha256")
cfg_rel <- "config/repeat_annotations.yml"
config_version_by_sha <- function(sha) {
    commits <- system2("git", c("-C", repo_root(), "log", "--format=%H", "--", cfg_rel),
                       stdout = TRUE)
    for (commit in commits) {
        tmp <- tempfile(fileext = ".yml")
        status <- system2("git", c("-C", repo_root(), "show", paste0(commit, ":", cfg_rel)),
                          stdout = tmp, stderr = FALSE)
        if (identical(as.integer(status), 0L) && identical(file_sha256(tmp), sha)) {
            return(list(commit = commit, path = tmp))
        }
    }
    NULL
}
config_provenance <- list()
for (re in regions) {
    rec <- cell_manifest(re, "config_repeat_annotations_sha256")
    if (identical(rec, cfg_sha)) {
        config_provenance[[re]] <- "identical"
        next
    }
    hit <- config_version_by_sha(rec)
    if (is.null(hit)) {
        stop(up[[re]]$run_id, " was fitted under config_repeat_annotations_sha256 ",
             rec, ", which is not any version of ", cfg_rel, " in this history.")
    }
    if (!identical(yaml::read_yaml(hit$path), yaml::read_yaml(attr(annot, "config_file")))) {
        stop(up[[re]]$run_id, " was fitted under a config whose settings differ from ",
             "the current ", cfg_rel, ". Run this stage from commit ", hit$commit, ".")
    }
    config_provenance[[re]] <- paste0("settings_identical_to_", substr(hit$commit, 1, 9))
}

feats <- lapply(regions, function(re)
    fread(file.path(cell_dir(re), "results", "vmr-features.tsv")))
names(feats) <- regions
sealed <- lapply(regions, function(re)
    fread(file.path(cell_dir(re), "results", "association-results.tsv"))[
        analysis_set == "primary" & predictor == PRED])
names(sealed) <- regions

## ------------------------------------------------------------ the CoRSIV asset
asset_f <- file.path(repo_root(), ccfg$source$asset)
if (!file.exists(asset_f)) {
    stop("Missing ", asset_f, ". Build it with ",
         "inputs/supportfiles/_h/04_build_corsiv_asset.R")
}
asset_sha <- file_sha256(asset_f)
rep_f <- file.path(repo_root(), ccfg$source$asset_report)
rep <- fread(rep_f, colClasses = "character")
if (!identical(rep$value[rep$check == "asset_sha256"], asset_sha)) {
    stop(asset_f, " is not the asset its build report describes; rebuild it")
}
cor_dt <- fread(cmd = paste("zcat", shQuote(asset_f)))
if (nrow(cor_dt) != ccfg$source$atlas_2019$expected_n_corsivs) {
    stop("The CoRSIV asset has ", nrow(cor_dt), " rows; expected ",
         ccfg$source$atlas_2019$expected_n_corsivs)
}
## Starts are 0-based half-open; vmr-features.tsv starts are 1-based closed.
cor_gr <- GRanges(cor_dt$chrom, IRanges(cor_dt$start + 1L, cor_dt$end))
cor23_gr <- cor_gr[as.logical(cor_dt$capture_2023_analysed)]
WINDOW <- as.integer(ccfg$vmr_sets$exclude_corsiv_10kb$window_bp)

annotate <- function(d) {
    gr <- GRanges(d$chrom, IRanges(d$start, d$end))
    hits <- findOverlaps(gr, cor_gr)
    ids <- tapply(cor_dt$corsiv_id[subjectHits(hits)], queryHits(hits),
                  function(x) paste(sort(unique(x)), collapse = ";"))
    d[, corsiv_ids := NA_character_]
    d[as.integer(names(ids)), corsiv_ids := as.character(ids)]
    d[, corsiv_overlap := overlapsAny(gr, cor_gr)]
    d[, corsiv_2023_overlap := overlapsAny(gr, cor23_gr)]
    near <- distanceToNearest(gr, cor_gr)
    dist <- rep(NA_integer_, length(gr))
    dist[queryHits(near)] <- mcols(near)$distance
    d[, corsiv_distance_bp := dist]
    d[, corsiv_within_window := !is.na(dist) & dist <= WINDOW]
    d[, decile := as.integer(cut(local_snp_contribution_score,
                                 breaks = seq(0, 1, length.out = ccfg$deciles + 1),
                                 labels = FALSE, include.lowest = TRUE))]
    d[]
}
for (re in regions) feats[[re]] <- annotate(feats[[re]])

in_set <- function(d, vs) {
    switch(ccfg$vmr_sets[[vs]]$exclude,
           none = rep(TRUE, nrow(d)),
           overlap = !d$corsiv_overlap,
           within_bp = !d$corsiv_within_window,
           stop("Unrealized VMR set: ", vs))
}

## ---------------------------------------------------------- the primary model
## Mirrors _h/02_test_association.R, _h/09 and _h/11.
REALIZED_TERM <- list(
    vmr_length = "log(vmr_length)", cpg_count = "cpg_count",
    cpg_density = "cpg_density", gc_content = "gc_content",
    mean_methylation = "mean_methylation",
    methylation_variance = "methylation_variance",
    wgbs_coverage = "wgbs_coverage", tested_snp_count = "tested_snp_count",
    snp_proximity = "snp_proximal_frac", mappability = "mappability",
    segdup_overlap = "segdup_frac",
    problematic_region_overlap = "problematic_frac",
    broad_genomic_annotation = "factor(broad_genomic_annotation)",
    cell_composition_pcs = "cell_composition_r2"
)
declared <- unlist(annot$covariates)
unknown <- setdiff(declared, names(REALIZED_TERM))
if (length(unknown)) stop("Covariate(s) with no model term: ", paste(unknown, collapse = ", "))
term_column <- function(t) gsub("^(log|factor)\\(|\\)$", "", t)

covariates_for <- function(re) {
    terms <- unlist(REALIZED_TERM[declared])
    dropped_f <- file.path(cell_dir(re), "results", "dropped-covariates.tsv")
    if (file.exists(dropped_f)) {
        dropped <- fread(dropped_f)$covariate
        terms <- terms[!names(terms) %in% dropped]
    }
    unname(terms)
}

BH_FAMILY <- unlist(annot$multiple_testing$family)
role_of <- function(o) {
    if (o %in% BH_FAMILY) return("bh_family")
    annot$multiple_testing$outside_family[[o]]$role %||% "control"
}
set_aside <- annot$interpretation$technically_confounded_regions

## Analysis sets as 02_test_association.R realizes them.
SETS <- list(
    primary = function(d) d,
    high_mappability = function(d)
        d[mappability >= annot$sensitivities$high_mappability$min_mappability]
)
unknown_sets <- setdiff(unlist(ccfg$analysis_sets), names(SETS))
if (length(unknown_sets)) stop("Unrealized analysis set(s): ", paste(unknown_sets, collapse = ", "))
SETS <- SETS[unlist(ccfg$analysis_sets)]

usable_terms <- function(d, terms) {
    keep <- vapply(terms, function(t) {
        v <- d[[term_column(t)]]
        length(unique(v[!is.na(v)])) >= 2L
    }, logical(1))
    list(keep = terms[keep], dropped = terms[!keep])
}

## The outcome models are quasibinomial on the overlap fraction; the census
## slope is binomial on the 0/1 CoRSIV overlap.
fit_glm <- function(d, outcome, terms, binary = FALSE) {
    form <- stats::as.formula(paste(outcome, "~", PRED, "+", paste(terms, collapse = " + ")))
    fam <- if (binary) stats::binomial(link = "logit") else
        stats::quasibinomial(link = annot$primary_model$link %||% "logit")
    tryCatch(suppressWarnings(stats::glm(form, data = d, family = fam)),
             error = function(e) NULL)
}
coef_pred <- function(fit) {
    if (is.null(fit)) return(NA_real_)
    b <- stats::coef(fit)[PRED]
    if (is.na(b)) NA_real_ else unname(b)
}
fit_hc3 <- function(d, outcome, terms, binary = FALSE) {
    fit <- fit_glm(d, outcome, terms, binary)
    if (is.null(fit) || is.na(stats::coef(fit)[PRED])) {
        return(list(estimate = NA_real_, se = NA_real_, p = NA_real_, n_fitted = 0L))
    }
    ct <- lmtest::coeftest(fit, vcov. = sandwich::vcovHC(
        fit, type = annot$primary_model$vcov %||% "HC3"))
    list(estimate = ct[PRED, 1], se = ct[PRED, 2], p = ct[PRED, 4],
         n_fitted = as.integer(stats::nobs(fit)))
}

## Weighted delete-one-chromosome jackknife (_h/09).
block_jackknife <- function(chrom, theta_fn, full) {
    blocks <- sort(unique(chrom))
    if (length(blocks) < 2L || !is.finite(full)) return(NA_real_)
    hj <- length(chrom) / vapply(blocks, function(b) sum(chrom == b), numeric(1))
    theta <- vapply(blocks, function(b) theta_fn(chrom != b), numeric(1))
    ok <- is.finite(theta)
    if (sum(ok) < 2L) return(NA_real_)
    pseudo <- hj[ok] * full - (hj[ok] - 1) * theta[ok]
    sqrt(sum((pseudo - mean(pseudo))^2 / (hj[ok] - 1)) / sum(ok))
}

## ------------------------------------------------------- reproduction guard
repro <- rbindlist(lapply(regions, function(re) {
    terms <- covariates_for(re)
    rbindlist(lapply(OUTCOMES, function(o) {
        r <- fit_hc3(feats[[re]], o, terms)
        s <- sealed[[re]][outcome == o]
        if (nrow(s) != 1L) stop("No unique primary row for ", re, " x ", o)
        data.table(region = re, outcome = o,
                   estimate_refit = r$estimate, estimate_cell = s$estimate,
                   se_refit = r$se, se_cell = s$se,
                   n_fitted_refit = r$n_fitted, n_fitted_cell = s$n_fitted)
    }))
}))
repro[, `:=`(abs_diff_estimate = abs(estimate_refit - estimate_cell),
             abs_diff_se = abs(se_refit - se_cell))]
bad <- repro[!(abs_diff_estimate <= REPRO_TOL & abs_diff_se <= REPRO_TOL &
               n_fitted_refit == n_fitted_cell)]
if (nrow(bad)) {
    print(bad)
    stop(nrow(bad), " primary fit(s) do not reproduce the accepted cells.")
}
message("[04] reproduction guard: ", nrow(repro), " primary fits reproduce to <= ",
        REPRO_TOL)

## ------------------------------------------------------------------ census
FLAGS <- c(corsiv_overlap = "CoRSIV, 2019 atlas (>= 1 bp)",
           corsiv_2023_overlap = "CoRSIV analysed in the 2023 capture (>= 1 bp)",
           corsiv_within_window = paste0("CoRSIV within ", WINDOW, " bp"))
census_decile <- rbindlist(lapply(regions, function(re) {
    d <- feats[[re]][!is.na(decile)]
    d[, .(n_vmrs = .N,
          n_corsiv_overlap = sum(corsiv_overlap),
          frac_corsiv_overlap = mean(corsiv_overlap),
          n_corsiv_2023_overlap = sum(corsiv_2023_overlap),
          frac_corsiv_2023_overlap = mean(corsiv_2023_overlap),
          n_corsiv_within_window = sum(corsiv_within_window),
          frac_corsiv_within_window = mean(corsiv_within_window)),
      by = decile][order(decile)][, region := re][]
}))
setcolorder(census_decile, "region")

ANY_COLS <- intersect(paste0(c("quiescent", "line_l1", "h3k9me3"), "_any"),
                      names(feats[[1]]))
census_summary <- rbindlist(lapply(regions, function(re) {
    d <- feats[[re]]
    base <- data.table(
        region = re, n_vmrs = nrow(d),
        n_corsiv_overlap = sum(d$corsiv_overlap),
        frac_corsiv_overlap = mean(d$corsiv_overlap),
        n_corsiv_within_window = sum(d$corsiv_within_window),
        n_distinct_corsivs_hit = length(unique(unlist(strsplit(na.omit(d$corsiv_ids), ";")))),
        frac_top_decile_corsiv = d[decile == ccfg$deciles, mean(corsiv_overlap)],
        frac_bottom_decile_corsiv = d[decile == 1L, mean(corsiv_overlap)])
    ## CoRSIV overlap among VMRs that do and do not overlap each compartment.
    for (a in ANY_COLS) {
        v <- as.logical(d[[a]])
        set(base, j = paste0("frac_corsiv_among_", a), value = mean(d$corsiv_overlap[which(v)]))
        set(base, j = paste0("frac_corsiv_among_not_", a), value = mean(d$corsiv_overlap[which(!v)]))
        set(base, j = paste0("frac_", a, "_that_overlap_corsiv"),
            value = sum(v & d$corsiv_overlap, na.rm = TRUE) / sum(v, na.rm = TRUE))
    }
    base
}))
all_hit <- unique(unlist(lapply(regions, function(re)
    unlist(strsplit(na.omit(feats[[re]]$corsiv_ids), ";")))))
census_summary[, n_distinct_corsivs_hit_any_region := length(all_hit)]
census_summary[, n_corsivs_in_atlas := nrow(cor_dt)]

census_trend <- rbindlist(lapply(regions, function(re) {
    d <- feats[[re]]
    terms <- covariates_for(re)
    rbindlist(lapply(names(FLAGS), function(fl) {
        d[, flag_y := as.integer(get(fl))]
        r <- fit_hc3(d, "flag_y", terms, binary = TRUE)
        se_jk <- block_jackknife(d$chrom,
                                 function(keep) coef_pred(fit_glm(d[keep], "flag_y", terms, TRUE)),
                                 r$estimate)
        data.table(region = re, flag = fl, flag_label = FLAGS[[fl]],
                   n = nrow(d), n_flagged = sum(d$flag_y), model = "binomial_logit",
                   estimate = r$estimate, se_hc3 = r$se, p_hc3 = r$p,
                   se_jackknife = se_jk,
                   p_jackknife = 2 * stats::pnorm(-abs(r$estimate / se_jk)))
    }))
}))

## ------------------------------------------------------------- the refits
assoc <- list(); diffs <- list()
for (re in regions) {
    terms_all <- covariates_for(re)
    for (sn in names(SETS)) {
        base <- SETS[[sn]](feats[[re]])
        for (o in OUTCOMES) {
            ok_rows <- base[is.finite(get(o))]
            fits <- list()
            for (vs in c("all", EXCLUSIONS)) {
                s <- ok_rows[in_set(ok_rows, vs)]
                if (nrow(s) < MIN_N) {
                    assoc[[length(assoc) + 1]] <- data.table(
                        region = re, analysis_set = sn, outcome = o, vmr_set = vs,
                        n = nrow(s), note = paste("fewer than", MIN_N, "loci"))
                    next
                }
                ut <- usable_terms(s, terms_all)
                r <- fit_hc3(s, o, ut$keep)
                se_jk <- block_jackknife(
                    s$chrom, function(keep) coef_pred(fit_glm(s[keep], o, ut$keep)), r$estimate)
                fits[[vs]] <- list(estimate = r$estimate, terms = ut$keep)
                assoc[[length(assoc) + 1]] <- data.table(
                    region = re, analysis_set = sn, outcome = o, vmr_set = vs,
                    n = nrow(s), n_excluded = nrow(ok_rows) - nrow(s),
                    n_fitted = r$n_fitted, estimate = r$estimate,
                    se_hc3 = r$se, p_hc3 = r$p, se_jackknife = se_jk,
                    p_jackknife = 2 * stats::pnorm(-abs(r$estimate / se_jk)),
                    terms_dropped_in_subset = paste(ut$dropped, collapse = ";"),
                    note = NA_character_)
            }
            if (is.null(fits$all)) next
            for (vs in intersect(EXCLUSIONS, names(fits))) {
                delta <- fits$all$estimate - fits[[vs]]$estimate
                flag_keep <- in_set(ok_rows, vs)
                se_joint <- block_jackknife(
                    ok_rows$chrom,
                    function(keep) {
                        coef_pred(fit_glm(ok_rows[keep], o, fits$all$terms)) -
                            coef_pred(fit_glm(ok_rows[keep & flag_keep], o, fits[[vs]]$terms))
                    },
                    delta)
                diffs[[length(diffs) + 1]] <- data.table(
                    region = re, analysis_set = sn, outcome = o, vmr_set = vs,
                    estimate_all = fits$all$estimate, estimate_excluded = fits[[vs]]$estimate,
                    retention = fits[[vs]]$estimate / fits$all$estimate,
                    difference_all_minus_excluded = delta,
                    se_joint_jackknife = se_joint,
                    p_joint_jackknife = 2 * stats::pnorm(-abs(delta / se_joint)))
            }
        }
        message("[04] ", re, " x ", sn, " refitted")
    }
}
assoc <- rbindlist(assoc, fill = TRUE)
diffs <- rbindlist(diffs, fill = TRUE)

## ------------------------------------------------------ decile profiles
profile <- rbindlist(lapply(regions, function(re) {
    d <- feats[[re]][!is.na(decile)]
    rbindlist(lapply(c("all", EXCLUSIONS), function(vs) {
        s <- d[in_set(d, vs)]
        rbindlist(lapply(BH_FAMILY, function(o) {
            s[is.finite(get(o)), .(mean_frac = mean(get(o)), n = .N), by = decile][
                order(decile)][, `:=`(region = re, vmr_set = vs, outcome = o)][]
        }))
    }))
}))
setcolorder(profile, c("region", "vmr_set", "outcome", "decile"))

## ------------------------------------------------------------ the reading
rr <- ccfg$reading_rule
reading <- rbindlist(lapply(names(rr$claim_regions), function(o) {
    claim <- unlist(rr$claim_regions[[o]])
    rbindlist(lapply(EXCLUSIONS, function(vs) {
        full <- assoc[analysis_set == "primary" & outcome == o & vmr_set == "all" &
                      region %in% claim]
        excl <- assoc[analysis_set == "primary" & outcome == o & vmr_set == vs &
                      region %in% claim]
        m <- merge(full[, .(region, est_all = estimate)],
                   excl[, .(region, est_excl = estimate, p_excl = p_jackknife)],
                   by = "region", all.x = TRUE)
        m[, `:=`(sign_kept = sign(est_excl) == sign(est_all),
                 p_ok = p_excl < rr$alpha,
                 retention = est_excl / est_all)]
        hm_set <- rr$require_sign_kept_in[[o]]
        hm_ok <- TRUE; hm_note <- NA_character_
        if (!is.null(hm_set)) {
            hm <- merge(m[, .(region, est_all)],
                        assoc[analysis_set == hm_set & outcome == o & vmr_set == vs,
                              .(region, est_hm = estimate)], by = "region", all.x = TRUE)
            if (any(is.na(hm$est_hm))) {
                hm_ok <- NA; hm_note <- paste0("not_evaluable_", hm_set)
            } else {
                hm_ok <- all(sign(hm$est_hm) == sign(hm$est_all))
            }
        }
        complete <- nrow(m) == length(claim) && !anyNA(m$est_excl)
        sig_ok <- complete && all(m$sign_kept & m$p_ok)
        verdict <- if (!complete) "not_evaluable" else
            if (!is.na(hm_note)) hm_note else
            if (sig_ok && isTRUE(hm_ok) && all(m$retention >= rr$min_retention)) "persists" else
            if (sig_ok && isTRUE(hm_ok)) "attenuated" else "lost"
        data.table(outcome = o, vmr_set = vs,
                   claim_regions = paste(claim, collapse = ";"),
                   regions_sign_and_p_kept = sum(m$sign_kept & m$p_ok, na.rm = TRUE),
                   min_retention = suppressWarnings(min(m$retention, na.rm = TRUE)),
                   sign_kept_in = hm_set %||% NA_character_,
                   sign_kept_in_ok = hm_ok,
                   reading = verdict)
    }))
}))

## Labels every row carries, so the TSV read alone cannot be mistaken for a gate.
label <- function(dt) {
    if ("outcome" %in% names(dt)) {
        dt[, outcome_role := vapply(outcome, role_of, character(1))]
        if ("region" %in% names(dt)) {
            dt[, set_aside_from_claim := mapply(function(o, re) re %in% unlist(set_aside[[o]]),
                                                outcome, region)]
        }
    }
    dt[, `:=`(gating = FALSE, sensitivity = "corsiv_exclusion", population = cohort)]
    if ("region" %in% names(dt)) {
        dt[, source_run_id := vapply(region, function(re) up[[re]]$run_id, character(1))]
    }
    dt[]
}
for (nm in c("census_decile", "census_summary", "census_trend", "assoc", "diffs",
             "profile", "reading")) assign(nm, label(get(nm)))

annotation <- rbindlist(lapply(regions, function(re)
    feats[[re]][, .(region = re, vmr_id, chrom, start, end, decile,
                    local_snp_contribution_score, corsiv_overlap, corsiv_ids,
                    corsiv_2023_overlap, corsiv_distance_bp, corsiv_within_window)]))

## ------------------------------------------------------------------ the run
run <- new_run(
    module = MODULE_TAG, cohort = cohort, region = "crossregion",
    module_root = file.path(repo_root(), MODULE), run_id = opts$run_id,
    upstream = stats::setNames(lapply(regions, function(re) up[[re]]$run_id),
                               paste0("repeat_architecture_", regions)),
    extra = list(
        smoke_run = if (allow_unlocked) "TRUE" else "FALSE",
        config_repeat_annotations_sha256 = cfg_sha,
        config_repeat_annotations_vs_cells = paste(
            paste0(regions, "=", unlist(config_provenance[regions])), collapse = ";"),
        config_corsiv_sha256 = attr(ccfg, "config_sha256"),
        corsiv_asset_sha256 = asset_sha,
        sensitivity = "corsiv_exclusion",
        gating = "FALSE",
        overlap_definition = ">= 1 bp with a 2019 atlas CoRSIV",
        window_bp = WINDOW,
        min_subset_n = MIN_N,
        reproduction_tolerance = REPRO_TOL))
res_dir <- file.path(run$dir, "results")
dir.create(res_dir, showWarnings = FALSE)
code_dir <- file.path(run$dir, "code")
dir.create(code_dir, showWarnings = FALSE)
invisible(file.copy(c(file.path(repo_root(), MODULE, "_h", "12_corsiv_exclusion.R"),
                      file.path(repo_root(), "config", "corsiv.yml")), code_dir))

write_atomic(repro, file.path(res_dir, "corsiv-reproduction-check.tsv"))
write_atomic(annotation, file.path(res_dir, "corsiv-vmr-annotation.tsv"))
write_atomic(census_decile, file.path(res_dir, "corsiv-census-by-decile.tsv"))
write_atomic(census_summary, file.path(res_dir, "corsiv-census-summary.tsv"))
write_atomic(census_trend, file.path(res_dir, "corsiv-overlap-trend.tsv"))
write_atomic(assoc, file.path(res_dir, "corsiv-exclusion-association.tsv"))
write_atomic(diffs, file.path(res_dir, "corsiv-exclusion-difference.tsv"))
write_atomic(profile, file.path(res_dir, "corsiv-decile-profile.tsv"))
write_atomic(reading, file.path(res_dir, "corsiv-reading.tsv"))
writeLines(c(
    "Interpretation constraints carried by this run:",
    "  - NON-GATING. No gate, claim, q-value or decision token of the accepted",
    "    cells changes.",
    "  - CoRSIV overlap is physical overlap with intervals published from other",
    "    tissues and donors (Gunasekara et al. 2019; GTEx). It does not show",
    "    that a VMR is, or is not, systemically variable in these donors.",
    "  - 'persists' means the association holds, at >= half its full-set",
    "    strength, among VMRs outside previously characterized CoRSIVs. It does",
    "    not show that CoRSIVs contribute nothing to the full-set estimate.",
    "  - The full-minus-excluded difference is tested with the JOINT chromosome",
    "    jackknife; the excluded set is a subset of the full set.",
    "  - Caudate LINE/L1 remains set aside from the claim (set_aside_from_claim)."
), file.path(res_dir, "interpretation-constraints.txt"))
writeLines(capture.output(sessionInfo()), file.path(res_dir, "session-info.txt"))

## Close the run as close_run() does -- output checksums, finished_at -- but
## without seal_run_dir(): PI direction 2026-12-02 removes the requirement that
## accepted runs be made read-only.
outs <- setdiff(list.files(run$dir, recursive = TRUE, full.names = TRUE, all.files = TRUE),
                file.path(run$dir, c("manifest.tsv", "output_checksums.tsv")))
sums <- data.table(file = sub(paste0("^", run$dir, "/"), "", outs),
                   sha256 = vapply(outs, file_sha256, character(1)),
                   bytes = vapply(outs, function(f) as.character(file.info(f)$size), character(1)))
write_atomic(sums, file.path(run$dir, "output_checksums.tsv"))
append_manifest(run, list(finished_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                          n_output_files = nrow(sums), sealed = "FALSE"))

message("[04] CoRSIV exclusion run ", run$run_id)
print(census_summary[, .(region, n_vmrs, n_corsiv_overlap, frac_corsiv_overlap,
                         frac_bottom_decile_corsiv, frac_top_decile_corsiv,
                         n_distinct_corsivs_hit)], digits = 3)
print(reading, digits = 3)
cat(run$run_id, "\n", sep = "")
