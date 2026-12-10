#### 11 / Figure 4c and Fig. S9c: per-donor values for the coupling examples ####
##
## The reviewer asked Figure 4 to show what "coupled" means at real loci: one
## VMR-expression pair and one VMR-splicing pair, each as a scatter of donors.
## Module 07 stored the pair statistics (r, p, FDR) but not the per-donor
## residuals they came from, so this step recomputes them for the chosen pairs
## only, with Module 07's own residualisation, and writes them to the run's
## tables/ for 08_figure4_meqtl_coupling.R (Figure 4c) and
## 11_supplementary_figures.R (Fig. S9c) to draw.
##
## The rule, fixed here and stated in the legends:
##   * DLPFC, as in Figure 2a: caudate is confounded with sequencing batch.
##   * VMRs in the top decile of relative local genetic influence.
##   * Among that decile's pairs significant at Module 07's pair-level FDR
##     whose gene is protein-coding (GENCODE gene_biotype; for a splicing event,
##     the gene the event belongs to), the pair with the median FDR (ties broken
##     by vmr_id, then feature_id). A typical coupled pair, not the strongest.
##     The protein-coding filter was added after the unfiltered rule picked two
##     unnamed lncRNAs: a figure example has to name a gene a reader can look up.
##
## Two example sets (PI, 2026-12-10):
##   main        Figure 4c. VMRs in the extended MHC are excluded first, using
##               the project's own bounds (config/gwas_negative_controls.yml
##               locus_rule.exclude_regions_hg38). RNA-seq quantification of HLA
##               genes depends on the donor's alleles, and 38 of the 91 candidate
##               expression pairs lie there, so the MHC would otherwise supply
##               the main figure's example.
##   supplement  Fig. S9c, MHC kept, two pairs per modality (PI, 2026-12-10):
##               the median-FDR pair, which the first draft showed in Figure 4c
##               (HLA-C expression, ZNF419 splicing), and the strongest pair --
##               the lowest FDR among candidates whose gene has a symbol. The
##               symbol test applies to that pick only: for splicing the
##               lowest-FDR candidate is an unnamed gene, and a strip label has
##               to name one; applied to every set it would also move Figure
##               4c's accepted splicing pick.
##
## THE GATE. The recomputed correlation must equal the r Module 07 stored for the
## pair (to 1e-8), and the donor count and residual df must match. If they do
## not, this step stops, so an example that does not reproduce never reaches
## the figure. Module 07's helpers and config are read from the accepted run's
## own code snapshot, so what is reproduced is what that run executed.
##
## Observational: a coupled pair is a covariate-adjusted correlation between
## methylation and a transcript feature. It is not evidence that methylation
## regulates the gene (Module 07's forbidden claim).
##
## Memory: the DLPFC PSI object is 555 MB compressed (about 4.6 GB peak); run
## under SLURM (the Module 11 job), not on a login node. Each assay is loaded
## once, however many pairs it serves.
##
## Usage:
##   Rscript 08a_figure4_coupling_examples.R --cohort AA --run-id fig-all-YYYYMMDD
##   Rscript 08a_figure4_coupling_examples.R --cohort AA --run-id smoke --out-dir DIR

source(file.path(Sys.getenv("V2_REPO_ROOT", "."), "00_shared", "load.R"))

suppressPackageStartupMessages({
    library(data.table)
})

opts <- parse_v2_args(require = c("cohort", "run_id"))
cohort <- opts$cohort
if (cohort != "AA") stop("Module 07 ran in the AA arm only.")
module_root <- file.path(V2_ROOT, "11_integrated_manuscript_outputs")
run_dir <- if (!is.null(opts$out_dir)) opts$out_dir else
    file.path(module_root, "_m", "runs", opts$run_id)
tab_dir <- file.path(run_dir, "tables")
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

EX_REGION  <- "dlpfc"
EX_DECILE  <- 10L
MODALITIES <- c("expression_nearest_gene", "psi")
R_TOL      <- 1e-8

LGV <- require_accepted_upstream("02_local_genetic_variance", cohort, EX_REGION)$run_id
TSC <- require_accepted_upstream("07_transcription_splicing_coupling", cohort,
                                 EX_REGION)$run_id
tsc_dir <- file.path(V2_ROOT, "07_transcription_splicing_coupling", "_m", "runs", TSC)
tsc_h <- file.path(tsc_dir, "code", "_h")
if (!dir.exists(tsc_h)) {
    stop("Module 07 run ", TSC, " has no code snapshot; the residualisation ",
         "cannot be attributed to what that run executed.")
}
source(file.path(tsc_h, "run_config.R"))
source(file.path(tsc_h, "psi_features.R"))
suppressPackageStartupMessages(library(SummarizedExperiment))

manifest <- fread(file.path(tsc_dir, "manifest.tsv"), colClasses = "character")
mf <- function(field) {
    v <- manifest[["value"]][manifest[["field"]] == field]
    if (length(v) == 0 || is.na(v[1])) stop("Module 07 manifest has no '", field, "'")
    v[1]
}
stopifnot(mf("cohort") == cohort, mf("region") == EX_REGION)
vmr_run <- mf("upstream_vmr_catalog_run_id")
region <- EX_REGION
ts <- load_run_config("transcription_splicing", tsc_dir)
FDR_T <- as.numeric(ts$association$fdr_threshold)
stopifnot(length(FDR_T) == 1L, is.finite(FDR_T))

## Gene names and biotypes, from the annotation delivered beside this region's
## gene assay (the configured annotation path is caudate's; gene ids are shared,
## but the region's own copy is the one that describes its assay).
gene_ann <- fread(file.path(dirname(normalizePath(file.path(
    V2_ROOT, ts$assay_files$gene[[region]]))), "gene-annotation.tsv"),
    select = c("gene_id", "gene_name", "gene_biotype"))
if (anyDuplicated(gene_ann$gene_id)) stop("Gene annotation ids are not unique.")

## ------------------------------------------------------------ selection
score <- fread(file.path(V2_ROOT, "02_local_genetic_variance", "_m", "runs", LGV,
                         "results", "combined",
                         sprintf("local-genetic-control-%s-%s-vmrs.tsv", cohort, region)))
score <- score[local_genetic_control_eligible == TRUE,
               .(vmr_id, score = local_snp_contribution_score)]
score[, decile := as.integer(cut(score, breaks = seq(0, 1, 0.1), labels = 1:10,
                                 include.lowest = TRUE))]
## The extended MHC, as the project defines it for the GWAS negative controls.
MHC <- rbindlist(load_config("gwas_negative_controls")$locus_rule$exclude_regions_hg38)
stopifnot(nrow(MHC) >= 1L, all(c("chrom", "start", "end") %in% names(MHC)))
in_mhc <- function(vmr_id) {
    m <- data.table::tstrsplit(vmr_id, "[:-]", type.convert = TRUE)
    hit <- logical(length(vmr_id))
    for (i in seq_len(nrow(MHC))) {
        hit <- hit | (m[[1]] == MHC$chrom[i] & m[[3]] >= MHC$start[i] &
                      m[[2]] <= MHC$end[i])
    }
    hit
}
EXAMPLE_SETS <- list(main       = list(exclude_mhc = TRUE,  picks = "median"),
                     supplement = list(exclude_mhc = FALSE, picks = c("median", "strongest")))
n_expected <- sum(vapply(EXAMPLE_SETS, function(x) length(x$picks), 1L)) * length(MODALITIES)

picks <- rbindlist(lapply(MODALITIES, function(m) {
    p <- fread(file.path(tsc_dir, "results", paste0(m, "-pair-associations.tsv.gz")))
    p <- merge(p, score, by = "vmr_id")
    ## A PSI feature is keyed "<event>|<gene_id>" (psi_event_key()).
    p[, gene_id := if (m == "psi") sub("^.*\\|", "", feature_id) else feature_id]
    p[, gene_biotype := gene_ann$gene_biotype[match(gene_id, gene_ann$gene_id)]]
    if (anyNA(p$gene_biotype)) stop(sum(is.na(p$gene_biotype)), " ", m,
                                    " pairs name a gene absent from the annotation.")
    p[, mhc := in_mhc(vmr_id)]
    ## A symbol, not the Ensembl id standing in for one (GENCODE's unnamed genes).
    p[, gene_name := gene_ann$gene_name[match(gene_id, gene_ann$gene_id)]]
    p[, has_symbol := !is.na(gene_name) & nzchar(gene_name) &
          gene_name != sub("\\..*$", "", gene_id)]
    sig <- p[decile == EX_DECILE & fdr < FDR_T]
    rbindlist(lapply(names(EXAMPLE_SETS), function(set) {
        spec <- EXAMPLE_SETS[[set]]
        cand <- sig[gene_biotype == "protein_coding"]
        n_pc <- nrow(cand)
        if (spec$exclude_mhc) cand <- cand[mhc == FALSE]
        if (nrow(cand) == 0) stop("No ", set, " candidate ", m, " pair in decile ",
                                  EX_DECILE, ".")
        setorder(cand, fdr, vmr_id, feature_id)
        out <- rbindlist(lapply(spec$picks, function(pick) {
            k <- switch(pick,
                        median    = ceiling(nrow(cand) / 2),
                        strongest = which(cand$has_symbol)[1],
                        stop("Unknown pick '", pick, "'."))
            if (is.na(k)) stop("No ", set, " ", m, " candidate for the ", pick, " pick.")
            cand[k][, `:=`(example_set = set, pick = pick, modality = m,
                           exclude_mhc = spec$exclude_mhc,
                           n_significant = nrow(sig), n_protein_coding = n_pc,
                           n_protein_coding_mhc = sig[gene_biotype == "protein_coding", sum(mhc)],
                           n_candidates = nrow(cand), pick_index = k)][]
        }))
        if (anyDuplicated(out[, .(vmr_id, feature_id)])) {
            stop("Two picks of the ", set, " set chose the same ", m, " pair.")
        }
        out
    }))
}), fill = TRUE)

## --------------------------------------------- Module 07's covariate side
## Copied from 02_run_local_associations.R, line for line where it matters.
## (Its region filter on the phenotype table compares the column with itself;
## it is reproduced as is, because Age and Sex are donor-level and the row it
## keeps is the one that run kept.)
covariates_for <- function(cd) {
    pheno <- fread(file.path(V2_ROOT, "inputs", "phenotypes", "_m",
                             if (cohort == "AA") "phenotypes-AA.tsv" else "phenotypes-all.tsv"))
    setnames(pheno, names(pheno), tolower(names(pheno)))
    pheno <- pheno[tolower(region) == tolower(get("region"))]
    pheno <- unique(pheno, by = "brnum")
    props <- fread(file.path(V2_ROOT, "inputs", "cell_proportions", "_m",
                             paste0("music-proportions-", region, ".tsv")))
    pn <- names(props)
    id_col <- pn[tolower(pn) %in% c("sample_id", "brnum", "sample", "id")][1]
    if ("cell_type" %in% pn && "proportion" %in% pn) {
        props <- dcast(props, get(id_col) ~ cell_type, value.var = "proportion")
        setnames(props, names(props)[1], "sample_id")
    } else {
        setnames(props, id_col, "sample_id")
    }
    props[, sample_id := as.character(sample_id)]
    for (cc in setdiff(names(props), "sample_id")) {
        props[[cc]] <- asin(sqrt(pmax(0, pmin(1, as.numeric(props[[cc]])))))
    }
    pick <- function(cands) cands[cands %in% names(cd)][1]
    qc <- data.table(sample_id = cd$sample_id)
    qc[, RIN := as.numeric(cd[[pick(c("RIN", "rin"))]])]
    qc[, mito_mapping_rate := as.numeric(cd[[pick(c("mito_mapping_rate", "mito_rate"))]])]
    qc[, percent_assigned := as.numeric(cd[[pick(c("percent_assigned", "pct_assigned"))]])]
    covs <- merge(qc, pheno[, .(sample_id = as.character(brnum),
                                Age = as.numeric(agedeath),
                                Sex = as.factor(sex))], by = "sample_id")
    merge(covs, props, by = "sample_id")
}

phen_dir <- file.path(V2_ROOT, "01_vmr_catalog", "_m", "runs", vmr_run, "vmr",
                      "phenotypes")
phen_file <- function(vid) file.path(phen_dir, paste0(gsub("[:-]", "_", vid), "_meth.phen"))
read_phen <- function(vid) {
    f <- phen_file(vid)
    if (!file.exists(f)) return(NULL)
    d <- fread(f, header = FALSE, col.names = c("sample_id", "iid", "meth"))
    d[, .(sample_id = as.character(sample_id), meth = as.numeric(meth))]
}

## ------------------------------------------------ the pairs, reproduced
## One modality at a time: its assay, donor set and covariate projection are
## built once and serve every pair of that modality.
reproduce_modality <- function(m, pks) {
    assay_kind <- ts$modalities[[m]]$assay
    rse <- load_assay_rse(file.path(V2_ROOT, ts$assay_files[[assay_kind]][[region]]))
    psi_map <- if (identical(assay_kind, "psi")) {
        psi_feature_table_from_rse(rse, paste0(region, " PSI assay rowData"))
    } else NULL
    cd <- as.data.frame(colData(rse))
    cd$sample_id <- as.character(cd$BrNum)
    rin <- if ("RIN" %in% names(cd)) as.numeric(cd$RIN) else rep(NA_real_, nrow(cd))
    ord <- order(cd$sample_id, -replace(rin, is.na(rin), -Inf))
    keep_idx <- ord[!duplicated(cd[ord, , drop = FALSE]$sample_id)]
    rse <- rse[, keep_idx]
    cd <- cd[keep_idx, , drop = FALSE]
    colnames(rse) <- cd$sample_id
    full_lib <- if (assay_kind == "gene") colSums(assay(rse, 1L)) else NULL

    ## The donor set: assay x covariates x the union of donors over every VMR
    ## the run linked for this modality, then complete covariates -- as stage 02.
    links <- fread(file.path(tsc_dir, "links", paste0(m, "-links.tsv.gz")))
    phen_list <- lapply(unique(links$vmr_id), read_phen)
    phen_list <- phen_list[!vapply(phen_list, is.null, logical(1))]
    covs <- covariates_for(cd)
    donors <- Reduce(intersect, list(
        colnames(rse), covs$sample_id,
        Reduce(union, lapply(phen_list, function(d) d$sample_id))))
    covs <- covs[sample_id %in% donors]
    covs <- covs[complete.cases(covs)]
    donors <- intersect(donors, covs$sample_id)
    setkey(covs, sample_id)
    covs <- covs[J(donors)]
    X <- model.matrix(~ ., data = as.data.frame(covs[, -"sample_id"]))
    qr_x <- qr(X)
    df <- length(donors) - qr_x$rank - 1L

    lapply(seq_len(nrow(pks)), function(i) {
        pk <- pks[i]
        row <- if (identical(assay_kind, "psi")) {
            psi_resolve_rows(psi_map, pk$feature_id, "coupling example")
        } else {
            gene_resolve_rows(rse, pk$feature_id, "coupling example")
        }
        y <- as.numeric(assay(rse, 1L)[row, ])
        names(y) <- colnames(rse)
        label <- if (identical(assay_kind, "psi")) {
            ev <- psi_map[psi_uid == row]
            list(event_type = ev$event_type, gene_id = ev$gene_id)
        } else list(event_type = NA_character_, gene_id = pk$feature_id)
        if (identical(assay_kind, "gene")) y <- log2(y / full_lib[names(y)] * 1e6 + 1)
        meth <- read_phen(pk$vmr_id)
        setkey(meth, sample_id)
        mv <- meth[J(donors)]$meth
        if (anyNA(mv) || anyNA(y[donors])) {
            stop("Missing values for ", pk$vmr_id, " / ", pk$feature_id)
        }
        y_res <- qr.resid(qr_x, y[donors])
        m_res <- qr.resid(qr_x, mv)
        r <- sum(y_res * m_res) / sqrt(sum(y_res^2) * sum(m_res^2))
        if (abs(r - pk$r) > R_TOL || length(donors) != pk$n || df != pk$df) {
            stop("The ", pk$example_set, " ", m, " example does not reproduce Module 07: r ",
                 r, " vs ", pk$r, ", n ", length(donors), " vs ", pk$n, ", df ", df,
                 " vs ", pk$df, ". It is not drawn.")
        }
        message("[gate] ", pk$example_set, "/", pk$pick, " ", m, " ", pk$vmr_id, " x ", pk$feature_id,
                ": r reproduces (", sprintf("%.10f", r), " vs ", sprintf("%.10f", pk$r),
                "), n ", length(donors), ", df ", df)
        gid <- label$gene_id
        symbol <- gene_ann$gene_name[match(gid, gene_ann$gene_id)]
        if (is.na(symbol) || !nzchar(symbol)) stop("No gene name for ", gid, ".")
        key <- list(example_set = pk$example_set, pick = pk$pick, modality = m)
        list(points = data.table(as.data.table(key), vmr_id = pk$vmr_id,
                                 feature_id = pk$feature_id, donor = donors,
                                 methylation_resid_z = m_res / stats::sd(m_res),
                                 feature_resid_z = y_res / stats::sd(y_res)),
             meta = data.table(as.data.table(key), r_recomputed = r,
                               n_donors = length(donors), df_recomputed = df,
                               event_type = label$event_type, gene_id = gid,
                               gene_symbol = symbol))
    })
}

res <- unlist(lapply(MODALITIES, function(m) reproduce_modality(m, picks[modality == m])),
              recursive = FALSE)
pts <- rbindlist(lapply(res, `[[`, "points"))
meta <- rbindlist(lapply(res, `[[`, "meta"))
## Donors are indexed, never named, in anything this run writes.
pts[, donor_index := match(donor, sort(unique(donor)))]
pts[, donor := NULL]
sel <- merge(picks[, .(example_set, pick, modality, exclude_mhc, vmr_id, feature_id, distance,
                       r, p, fdr, n, df, score, decile, n_significant, n_protein_coding,
                       n_protein_coding_mhc, n_candidates, pick_index)],
             meta, by = c("example_set", "pick", "modality"))
stopifnot(nrow(sel) == n_expected)
sel[, `:=`(region = region, source_run_id = paste(LGV, TSC, sep = ";"),
           mhc_hg38 = paste(sprintf("%s:%d-%d", MHC$chrom, MHC$start, MHC$end),
                            collapse = ";"),
           rule = paste0(region, ", decile ", EX_DECILE, ", ",
                         fifelse(pick == "median", "median FDR",
                                 "lowest FDR with a gene symbol"),
                         " among protein-coding pairs with fdr < ", FDR_T,
                         fifelse(exclude_mhc, ", extended MHC excluded", ""),
                         " (ties by vmr_id, feature_id)"))]
write_atomic(pts, file.path(tab_dir, "figure4-coupling-examples.tsv"))
write_atomic(sel, file.path(tab_dir, "figure4-coupling-examples-selection.tsv"))
message("[done] coupling examples written to ", tab_dir)

#### Reproducibility information ####
print("Reproducibility information:")
Sys.time(); proc.time()
options(width = 120)
sessioninfo::session_info()
