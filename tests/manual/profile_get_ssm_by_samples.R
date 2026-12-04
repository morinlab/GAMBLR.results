# Where does get_ssm_by_samples() spend its time?
#
# Times each step of the default (subset_from_merge = FALSE) path separately,
# and the file-reading step at several worker counts.
#
# Usage:
#   Rscript profile_get_ssm_by_samples.R <samples.rds> [package_path] [cores...]
#
#   samples.rds   The samples file written by compare_parallel_outputs.R
#                 (e.g. ~/parallel_check/samples.rds); genome + capture are used.
#   package_path  GAMBLR.results checkout to load (default: installed package).
#   cores         Worker counts to try for the read step (default: 1 8 32).
#
# Note: the first pass over the files reads them from disk; later passes may be
# served from the OS file cache. The read step is run once untimed first so
# every worker count is compared on equal (cached) footing, and the uncached
# time is reported separately.

args = commandArgs(trailingOnly = TRUE)
if(length(args) < 1) stop("Usage: Rscript profile_get_ssm_by_samples.R <samples.rds> [package_path] [cores...]")
samples = readRDS(args[1])
package_path = if(length(args) >= 2 && args[2] != "-") args[2] else NA
cores = if(length(args) >= 3) as.integer(args[-(1:2)]) else c(1, 8, 32)

if(!is.na(package_path)){
  suppressMessages(pkgload::load_all(package_path, quiet = TRUE))
}else{
  suppressMessages(library(GAMBLR.results))
}
suppressMessages(library(dplyr))
ns = asNamespace("GAMBLR.results")
fn = function(name) base::get(name, envir = ns)

timings = data.frame()
tick = function(step, expr){
  gc()
  started = Sys.time()
  value = force(expr)
  secs = as.numeric(difftime(Sys.time(), started, units = "secs"))
  message(sprintf("%-45s %7.1f s", step, secs))
  timings <<- rbind(timings, data.frame(step = step, seconds = round(secs, 2)))
  invisible(value)
}

projection = "grch37"
meta = tick("get_gambl_metadata", get_gambl_metadata())
task_meta = meta %>%
  dplyr::filter(sample_id %in% c(samples$genome, samples$capture),
                seq_type %in% c("genome", "capture")) %>%
  dplyr::distinct(sample_id, seq_type, .keep_all = TRUE)
message(nrow(task_meta), " sample/seq_type combinations")

# 1. Config lookups (each one re-reads config.yml)
tick("100 x check_config_and_value", for(i in 1:100) GAMBLR.helpers::check_config_and_value("project_base"))

# 2. Path resolution, as done in the main session
paths = tick("resolve paths (.ssm_sample_paths)", lapply(seq_len(nrow(task_meta)), function(i)
  fn(".ssm_sample_paths")(task_meta[i, , drop = FALSE], projection = projection, flavour = "clustered")))
read_paths = vapply(paths, function(p) if(file.exists(p$aug_maf_path)) p$aug_maf_path else p$full_maf_path, "")
read_paths = read_paths[file.exists(read_paths)]
message(length(read_paths), " files, ", round(sum(file.size(read_paths)) / 1e9, 2), " GB")

# 3. Raw I/O: read every byte without parsing
tick("raw read, uncached (cat > /dev/null)", system2("cat", c(shQuote(read_paths), "> /dev/null")))
tick("raw read, cached (cat > /dev/null)", system2("cat", c(shQuote(read_paths), "> /dev/null")))

# 4. Parse the files at each worker count
read_with = function(n) fn(".parallel_lapply")(
  read_paths, fn(".read_sample_ssm"),
  col_types = GAMBLR.utils::maf_column_classes(),
  variant_classification_filter = NULL, min_read_support = 3,
  basic_columns = TRUE, maf_cols = NULL, num_cores = n)
for(n in cores){
  res = tick(paste0("read + parse, num_cores = ", n), read_with(n))
}
# What main does: parse every column, then keep the first 45
tick("read + parse ALL columns (as on main), 1 core", fn(".parallel_lapply")(
  read_paths, fn(".read_sample_ssm"),
  col_types = GAMBLR.utils::maf_column_classes(),
  variant_classification_filter = NULL, min_read_support = 3,
  basic_columns = FALSE, maf_cols = NULL, num_cores = 1))
tick("start/stop 32 PSOCK workers only", {
  cl = parallel::makePSOCKcluster(32, rscript_args = "--no-init-file"); parallel::stopCluster(cl)
})
message("data.table threads in this session: ", data.table::getDTthreads())

# 5. Finishing steps in the main session
res = tick("create_maf_data per sample", lapply(res, function(x)
  fn("create_maf_data")(dplyr::mutate(x, maf_seq_type = "genome"), projection)))
merged = tick("bind_genomic_data", do.call(fn("bind_genomic_data"), res))
message(nrow(merged), " variants")
tick("annotate_ssm_blacklist", fn("annotate_ssm_blacklist")(
  mutations_df = merged, this_seq_type = unique(task_meta$seq_type),
  genome_build = projection, use_curated_blacklist = TRUE, verbose = FALSE))

# 6. The whole function, for reference
for(n in range(cores)){
  tick(paste0("get_ssm_by_samples, num_cores = ", n),
       get_ssm_by_samples(these_samples_metadata = task_meta, num_cores = n))
}

print(timings, row.names = FALSE)
