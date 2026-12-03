#!/usr/bin/env Rscript
#### 11_integrated_manuscript_outputs -- Figure 3 with the CoRSIV rows in panel c ####
##
## Usage:
##   Rscript _h/14_rebuild_figure3_corsiv.R --cohort AA \
##       --corsiv-run rra-AA-crossregion-20261202
##
## Rebuilds Figure 3 alone, with the two CoRSIV exclusion arms as extra rows of
## the panel c sensitivity matrix (07_figure3_repeat_repressive.R
## --corsiv-run), into its own figure run fig-{cohort}-fig3-{date}. The
## accepted manuscript figure run fig-all-20261022-b is left as it is; this run
## replaces only its Figure 3 file in the manuscript. Panels a, b and d are
## drawn from the same accepted Module 04 cells and are unchanged.
##
## The run records output checksums and finished_at and is not made read-only
## (PI direction 2026-12-02).

source(file.path(Sys.getenv("V2_REPO_ROOT", "."), "00_shared", "load.R"))

opts <- parse_v2_args(require = c("cohort", "corsiv_run"))
cohort <- opts$cohort
SCRIPT <- "11_integrated_manuscript_outputs/_h/14_rebuild_figure3_corsiv.R"
FIG_SCRIPT <- "11_integrated_manuscript_outputs/_h/07_figure3_repeat_repressive.R"
rscript <- file.path(R.home("bin"), "Rscript")

## Draw once into a scratch directory first: a builder error must not leave a
## half-written run behind.
scratch <- tempfile("fig3-")
dir.create(scratch)
rc <- system2(rscript, c(file.path(V2_ROOT, FIG_SCRIPT), "--cohort", cohort,
                         "--run-id", "draft", "--out-dir", scratch,
                         "--corsiv-run", opts$corsiv_run))
if (rc != 0) stop("07_figure3_repeat_repressive.R failed in the draft build (exit ", rc, ")")
unlink(scratch, recursive = TRUE)

run <- new_run(module = "fig", cohort = cohort, region = "fig3",
               module_root = file.path(V2_ROOT, "11_integrated_manuscript_outputs"),
               upstream = list(corsiv_exclusion = opts$corsiv_run),
               extra = list(figure = "figure3_repeat_repressive_architecture",
                            replaces_figure_of = "fig-all-20261022-b",
                            gating = "FALSE"))
code_dir <- file.path(run$dir, "code")
dir.create(code_dir, showWarnings = FALSE)
invisible(file.copy(file.path(V2_ROOT, c(SCRIPT, FIG_SCRIPT)), code_dir))

rc <- system2(rscript, c(file.path(V2_ROOT, FIG_SCRIPT), "--cohort", cohort,
                         "--run-id", run$run_id, "--out-dir", run$dir,
                         "--corsiv-run", opts$corsiv_run),
              stdout = file.path(run$dir, "build.log"), stderr = file.path(run$dir, "build.log"))
if (rc != 0) stop("07_figure3_repeat_repressive.R failed (exit ", rc, "); see ", run$dir, "/build.log")

outs <- setdiff(list.files(run$dir, recursive = TRUE, full.names = TRUE, all.files = TRUE),
                file.path(run$dir, c("manifest.tsv", "output_checksums.tsv")))
sums <- data.table(file = sub(paste0("^", run$dir, "/"), "", outs),
                   sha256 = vapply(outs, file_sha256, character(1)),
                   bytes = vapply(outs, function(f) as.character(file.info(f)$size), character(1)))
write_atomic(sums, file.path(run$dir, "output_checksums.tsv"))
append_manifest(run, list(finished_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                          n_output_files = nrow(sums), sealed = "FALSE"))
cat(run$run_id, "\n", sep = "")
