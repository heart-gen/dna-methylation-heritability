#### inputs/supportfiles / 04_build_corsiv_asset: published CoRSIV coordinates ####
##
## Stages the correlated regions of systemic interindividual variation (CoRSIVs)
## of Gunasekara et al. 2019 (Genome Biology 20:105; 9,926 CoRSIVs) as an hg38
## asset, flagged with the CoRSIVs the 2023 capture study targeted (4,641) and
## analysed (4,086; Genome Biology 24:2). Read by
## 04_repeat_repressive_architecture/_h/12_corsiv_exclusion.R.
##
## Usage:
##   Rscript inputs/supportfiles/_h/04_build_corsiv_asset.R --download-dir <dir>
##
## Reads config/corsiv.yml. For each source, downloads the article's
## supplementary bundle from Europe PMC into --download-dir unless the member
## file is already there, extracts the member, and checks the SHA-256 the config
## pins. The bundle itself is generated on request and is not byte-stable, so
## the checksum is the member's, not the zip's.
##
## Checks, each fatal:
##   - counts: 9,926 CoRSIVs over 26,446 bins (2019 S3); 4,641 targeted (2023
##     S2) and 4,086 analysed (2023 S5) CoRSIVs, all in the 2019 atlas;
##   - one interval per CoRSIV, integer coordinates (some are printed as
##     1.61e+08 by R; they are exact);
##   - convention: every 2023 S2 start is the 2019 start + 1 and the ends agree,
##     which is what a 0-based half-open 2019 interval implies;
##   - build: the 2019 S13 HM450k probe coordinates agree with the project's
##     hg38 450K universe to within 1 bp for >= 95% of probes.
## Descriptive, not a check: the CpG count of each interval in
## BSgenome.Hsapiens.UCSC.hg38 against the published CpG_Count_in_CorRSIV.
##
## Writes (0-based half-open starts, a header, sorted):
##   inputs/supportfiles/_m/corsiv-gunasekara.hg38.tsv.gz
##   inputs/supportfiles/_m/corsiv-asset-report.tsv
## and records the asset in inputs/supportfiles/_m/annotation_asset_manifest.tsv.

source(file.path(Sys.getenv("V2_REPO_ROOT", "."), "00_shared", "load.R"))

suppressPackageStartupMessages({
    library(data.table)
    library(readxl)
    library(GenomicRanges)
    library(Biostrings)
    library(BSgenome.Hsapiens.UCSC.hg38)
})

opts <- parse_v2_args(require = "download_dir")
cfg <- load_config("corsiv")
assert_locked(list(corsiv = cfg))
root <- repo_root()
dl <- normalizePath(opts$download_dir, mustWork = FALSE)
dir.create(dl, recursive = TRUE, showWarnings = FALSE)

## ---------------------------------------------------------------- sources
fetch_member <- function(src) {
    member <- file.path(dl, src$member)
    if (!file.exists(member)) {
        zip <- file.path(dl, paste0(sub("\\.[^.]+$", "", src$member), "-bundle.zip"))
        if (!file.exists(zip)) {
            message("[corsiv] downloading ", src$url)
            status <- system2("curl", c("-sS", "-L", "--fail", "--retry", "3",
                                        "-o", shQuote(zip), shQuote(src$url)))
            if (!identical(as.integer(status), 0L)) stop("download failed: ", src$url)
        }
        utils::unzip(zip, files = src$member, exdir = dl, junkpaths = TRUE)
    }
    got <- file_sha256(member)
    if (!identical(got, src$member_sha256)) {
        stop(src$member, " sha256 ", got, " != pinned ", src$member_sha256)
    }
    member
}
xls19 <- fetch_member(cfg$source$atlas_2019)
xlsx23 <- fetch_member(cfg$source$capture_2023)

## -------------------------------------------------- the 2019 atlas (sheet S3)
parse_interval <- function(x) {
    m <- regmatches(x, regexec("^(chr[0-9XY]+):([^-]+)-(.+)$", x))
    bad <- lengths(m) != 4L
    if (any(bad)) stop("Unparseable CoRSIV interval(s): ", paste(head(x[bad]), collapse = ", "))
    s <- as.numeric(vapply(m, `[`, "", 3)); e <- as.numeric(vapply(m, `[`, "", 4))
    if (any(!is.finite(s) | !is.finite(e) | s %% 1 != 0 | e %% 1 != 0)) {
        stop("Non-integer CoRSIV coordinate(s)")
    }
    data.table(chrom = vapply(m, `[`, "", 2), start = as.integer(s), end = as.integer(e))
}

s3 <- as.data.table(read_excel(xls19, sheet = cfg$source$atlas_2019$corsiv_sheet,
                               col_types = "text"))
need <- c("Uniq_ID", "USCS_Coordinates_CoRSIV", "CpG_Count_in_CorRSIV",
          "genomic_range_of_CorSIV", "CoRSIV_IIR", "min.ITC")
miss <- setdiff(need, names(s3))
if (length(miss)) stop("2019 sheet lacks column(s): ", paste(miss, collapse = ", "))
if (nrow(s3) != cfg$source$atlas_2019$expected_n_bins) {
    stop("2019 S3 has ", nrow(s3), " bins; expected ", cfg$source$atlas_2019$expected_n_bins)
}
per_id <- s3[, .(n_intervals = uniqueN(USCS_Coordinates_CoRSIV)), by = Uniq_ID]
if (any(per_id$n_intervals != 1L)) stop("A CoRSIV maps to more than one interval")
atlas <- unique(s3[, ..need])
if (anyDuplicated(atlas$Uniq_ID)) stop("Per-CoRSIV columns vary within a CoRSIV")
if (nrow(atlas) != cfg$source$atlas_2019$expected_n_corsivs) {
    stop("2019 atlas has ", nrow(atlas), " CoRSIVs; expected ",
         cfg$source$atlas_2019$expected_n_corsivs)
}
atlas <- cbind(atlas, parse_interval(atlas$USCS_Coordinates_CoRSIV))
range_ok <- (atlas$end - atlas$start) == as.integer(as.numeric(atlas$genomic_range_of_CorSIV))
atlas <- atlas[, .(corsiv_id = Uniq_ID, chrom, start, end,
                   cpg_count_published = as.integer(as.numeric(CpG_Count_in_CorRSIV)),
                   interindividual_range = as.numeric(CoRSIV_IIR),
                   min_intertissue_r = as.numeric(min.ITC))]

## ------------------------------------------ the 2023 capture (sheets S2, S5)
s2 <- as.data.table(read_excel(xlsx23, sheet = cfg$source$capture_2023$targeted_sheet,
                               col_types = "text"))
link_col <- grep("^Uniq_ID_Gunas", names(s2), value = TRUE)
if (length(link_col) != 1L) stop("2023 S2: no unique link column to the 2019 Uniq_ID")
s2 <- s2[, .(chrom = Chr, start1 = as.integer(as.numeric(Start)),
             end = as.integer(as.numeric(End)), corsiv_id = trimws(get(link_col)))]
if (nrow(s2) != cfg$source$capture_2023$expected_n_targeted) {
    stop("2023 S2 has ", nrow(s2), " CoRSIVs; expected ",
         cfg$source$capture_2023$expected_n_targeted)
}
if (!all(s2$corsiv_id %in% atlas$corsiv_id)) stop("2023 S2 CoRSIV(s) not in the 2019 atlas")
conv <- merge(s2, atlas[, .(corsiv_id, chrom19 = chrom, start, end19 = end)], by = "corsiv_id")
convention_ok <- all(conv$chrom == conv$chrom19 & conv$start1 == conv$start + 1L &
                     conv$end == conv$end19)
if (!convention_ok) {
    stop("2023 S2 intervals are not the 2019 intervals with start + 1; the 0-based ",
         "half-open reading of the 2019 coordinates does not hold")
}

s5 <- as.data.table(read_excel(xlsx23, sheet = cfg$source$capture_2023$analysed_sheet,
                               col_types = "text"))
key5 <- tstrsplit(s5[[1]], ";", fixed = TRUE, keep = 1:3)
s5 <- data.table(chrom = key5[[1]], start1 = as.integer(key5[[2]]), end = as.integer(key5[[3]]))
if (nrow(s5) != cfg$source$capture_2023$expected_n_analysed) {
    stop("2023 S5 has ", nrow(s5), " CoRSIVs; expected ",
         cfg$source$capture_2023$expected_n_analysed)
}
s5 <- merge(s5, s2, by = c("chrom", "start1", "end"))
if (nrow(s5) != cfg$source$capture_2023$expected_n_analysed) {
    stop("Only ", nrow(s5), " of the 2023 S5 CoRSIVs match a targeted (S2) interval")
}
atlas[, capture_2023_targeted := corsiv_id %in% s2$corsiv_id]
atlas[, capture_2023_analysed := corsiv_id %in% s5$corsiv_id]

## -------------------------------------------------------------- build check
probes <- as.data.table(read_excel(xls19, sheet = cfg$source$atlas_2019$probe_sheet,
                                   col_names = FALSE, col_types = "text"))
probes <- probes[, .(chrom = ...5, start0 = as.integer(as.numeric(...6)), probe_id = ...8)]
uni <- fread(file.path(root, cfg$coordinates$build_check_probe_universe))
pb <- merge(probes, uni, by = "probe_id")
pb[, agree := chrom.x == chrom.y & abs(start0 - pos_1based) <= cfg$coordinates$build_check_max_bp]
build_fraction <- mean(pb$agree)
message(sprintf("[corsiv] build check: %d of %d probes in the hg38 universe agree to <= %d bp (%.4f)",
                sum(pb$agree), nrow(pb), cfg$coordinates$build_check_max_bp, build_fraction))
if (build_fraction < cfg$coordinates$build_check_min_fraction) {
    stop("Build check failed: the CoRSIV probe coordinates are not hg38")
}

## ------------------------------------------- CpG counts in hg38 (descriptive)
gr <- GRanges(atlas$chrom, IRanges(atlas$start + 1L, atlas$end))
seqs <- getSeq(BSgenome.Hsapiens.UCSC.hg38, gr)
atlas[, cpg_count_hg38 := vcountPattern("CG", seqs)]
cpg_exact <- mean(atlas$cpg_count_hg38 == atlas$cpg_count_published, na.rm = TRUE)
cpg_cor <- stats::cor(atlas$cpg_count_hg38, atlas$cpg_count_published,
                      use = "complete.obs", method = "spearman")

## ------------------------------------------------------------------- write
chr_rank <- function(c) match(c, paste0("chr", c(1:22, "X", "Y")))
setorderv(atlas[, k := chr_rank(chrom)], c("k", "start", "end"))[, k := NULL]
asset <- file.path(root, cfg$source$asset)
tmp <- tempfile(fileext = ".tsv")
fwrite(atlas, tmp, sep = "\t")
## gzip -n leaves the name and timestamp out of the header, so a rebuild is
## byte-identical and its SHA-256 can be pinned.
status <- system2("sh", c("-c", shQuote(paste("gzip -n -c", shQuote(tmp), ">", shQuote(asset)))))
if (!identical(as.integer(status), 0L)) stop("gzip failed for ", asset)
asset_sha <- file_sha256(asset)

report <- data.table(
    check = c("atlas_2019_member_sha256", "capture_2023_member_sha256",
              "n_corsivs_2019", "n_bins_2019", "n_targeted_2023", "n_analysed_2023",
              "n_autosomal", "n_chrX", "bp_total", "median_width_bp",
              "range_matches_published_width",
              "convention_2023_start_plus_one", "build_check_probes_in_universe",
              "build_check_fraction_agree", "cpg_count_exact_fraction",
              "cpg_count_spearman", "asset_sha256"),
    value = c(cfg$source$atlas_2019$member_sha256, cfg$source$capture_2023$member_sha256,
              nrow(atlas), nrow(s3), sum(atlas$capture_2023_targeted),
              sum(atlas$capture_2023_analysed),
              sum(atlas$chrom %in% paste0("chr", 1:22)), sum(atlas$chrom == "chrX"),
              sum(as.numeric(atlas$end - atlas$start)), stats::median(atlas$end - atlas$start),
              mean(range_ok), convention_ok, nrow(pb), sprintf("%.6f", build_fraction),
              sprintf("%.6f", cpg_exact), sprintf("%.6f", cpg_cor), asset_sha))
write_atomic(report, file.path(root, cfg$source$asset_report))
print(report)

## ------------------------------------------------- annotation asset manifest
man_f <- file.path(root, "inputs", "supportfiles", "_m", "annotation_asset_manifest.tsv")
man <- fread(man_f, colClasses = "character")
row <- data.table(
    filename = basename(asset), path = asset,
    url_or_source = paste("Gunasekara et al. 2019 Additional file 1 sheet S3;",
                          "2023 Additional file 2 sheets S2/S5 (Europe PMC)"),
    bytes = as.character(file.info(asset)$size), sha256 = asset_sha,
    download_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    status = "ready", notes = "corsiv_exclusion; 0-based half-open; hg38")
man <- rbind(man[filename != row$filename], row, fill = TRUE)
write_atomic(man, man_f)
message("[corsiv] wrote ", asset, " (", nrow(atlas), " CoRSIVs)")
