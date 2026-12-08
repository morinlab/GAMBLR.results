# Before/after check for the `parallelize` branch.
#
# Runs every function changed on the branch on a fixed set of samples and
# saves the outputs, so a run on the old code and a run on the new code can be
# compared. Run it from a directory where GAMBLR's config.yml is picked up.
#
# Usage:
#   Rscript compare_parallel_outputs.R run     <out_dir> <label> [package_path]
#   Rscript compare_parallel_outputs.R compare <out_dir> [label_a] [label_b]
#
#   package_path  Optional GAMBLR.results checkout to load with pkgload::load_all();
#                 otherwise the installed GAMBLR.results is used.
#
# Typical workflow on the server:
#   git -C GAMBLR.results fetch
#   git -C GAMBLR.results show origin/parallelize:tests/manual/compare_parallel_outputs.R > compare_parallel_outputs.R
#   Rscript compare_parallel_outputs.R run ~/parallel_check before GAMBLR.results   # on the old code
#   git -C GAMBLR.results checkout parallelize
#   Rscript compare_parallel_outputs.R run ~/parallel_check after GAMBLR.results    # on the new code
#   Rscript compare_parallel_outputs.R compare ~/parallel_check
#
# The samples are chosen on the first run and saved to <out_dir>/samples.rds,
# so both runs use exactly the same samples.

args = commandArgs(trailingOnly = TRUE)
if(length(args) < 2 || !args[1] %in% c("run", "compare")){
  stop("Usage: Rscript compare_parallel_outputs.R run <out_dir> <label> [package_path]\n",
       "       Rscript compare_parallel_outputs.R compare <out_dir> [label_a] [label_b]")
}
mode = args[1]
out_dir = args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# run: call each function and save its output
# ---------------------------------------------------------------------------
run_tests = function(label, package_path = NA){
  if(!is.na(package_path)){
    suppressMessages(pkgload::load_all(package_path, quiet = TRUE))
  }else{
    suppressMessages(library(GAMBLR.results))
  }
  suppressMessages(library(dplyr))
  ns = asNamespace("GAMBLR.results")

  # Same samples for every run
  samples_file = file.path(out_dir, "samples.rds")
  if(file.exists(samples_file)){
    samples = readRDS(samples_file)
    message("Using samples from ", samples_file)
  }else{
    set.seed(20261202)
    meta = get_gambl_metadata()
    pick = function(st, n){
      ids = unique(meta$sample_id[meta$seq_type == st])
      sample(ids, min(n, length(ids)))
    }
    samples = list(genome = pick("genome", 100),
                   capture = pick("capture", 100),
                   mrna = pick("mrna", 60))
    saveRDS(samples, samples_file)
  }
  meta = get_gambl_metadata()
  meta_for = function(st, n = Inf){
    ids = head(samples[[st]], n)
    dplyr::filter(meta, seq_type == st, sample_id %in% ids)
  }
  dna_meta = bind_rows(meta_for("genome"), meta_for("capture"))
  regions = c("8:128747615-128751834",   # MYC aSHM
              "18:60983000-60989000",    # BCL2 aSHM
              "3:187460000-187465000",   # BCL6 aSHM
              "6:37137000-37141000")     # PIM1

  # Pass num_cores only to versions of the function that have it
  call_fun = function(fun_name, ...){
    f = base::get(fun_name, envir = ns)
    fun_args = list(...)
    if(!"num_cores" %in% names(formals(f))) fun_args$num_cores = NULL
    do.call(f, fun_args)
  }

  tests = list(
    get_ssm_by_samples = function() call_fun("get_ssm_by_samples",
      these_samples_metadata = dna_meta, num_cores = 8),
    get_ssm_by_samples_vc_filter = function() call_fun("get_ssm_by_samples",
      these_samples_metadata = dna_meta,
      variant_classification_filter = GAMBLR.helpers::vc_nonSynonymous, num_cores = 8),
    get_ssm_by_samples_all_columns = function() call_fun("get_ssm_by_samples",
      these_samples_metadata = meta_for("genome", 20), basic_columns = FALSE, num_cores = 8),
    get_ssm_by_sample = function() call_fun("get_ssm_by_sample",
      these_samples_metadata = meta_for("genome", 1)),
    get_mixcr = function() call_fun("get_mixcr",
      these_samples_metadata = meta_for("mrna"), num_cores = 8),
    get_mixcr_both = function() call_fun("get_mixcr",
      these_samples_metadata = meta_for("mrna", 20), receptor_type = "both", num_cores = 8),
    get_manta_sv_by_samples = function() call_fun("get_manta_sv_by_samples",
      these_samples_metadata = meta_for("genome"), verbose = FALSE, num_cores = 8),
    get_manta_sv_by_samples_hg38 = function() call_fun("get_manta_sv_by_samples",
      these_samples_metadata = meta_for("genome", 20), projection = "hg38",
      verbose = FALSE, num_cores = 8),
    get_manta_sv_by_sample = function() call_fun("get_manta_sv_by_sample",
      these_samples_metadata = meta_for("genome", 1), force_lift = TRUE, verbose = FALSE),
    get_raw_expression_counts = function() call_fun("get_raw_expression_counts",
      these_samples_metadata = meta_for("mrna", 30), num_cores = 8),
    calc_mutation_frequency_bin_regions = function() call_fun("calc_mutation_frequency_bin_regions",
      regions_list = regions, these_samples_metadata = dna_meta,
      projection = "grch37", return_format = "long"),
    get_ssm_by_genes = function() call_fun("get_ssm_by_genes",
      genes = c("MYC", "BCL2", "PIM1", "KMT2D", "TP53"), these_samples_metadata = dna_meta),
    compute_ashm_results_core = function() call_fun("compute_ashm_results_core",
      sample_table = meta_for("genome"))
  )

  run_dir = file.path(out_dir, label)
  dir.create(run_dir, showWarnings = FALSE)
  timings = data.frame()
  for(test_name in names(tests)){
    message("\n=== ", test_name, " ===")
    gc()
    started = Sys.time()
    result = tryCatch(tests[[test_name]](), error = function(e) e)
    seconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
    status = if(inherits(result, "error")) paste("ERROR:", conditionMessage(result)) else "ok"
    message(sprintf("%s: %s (%.1f s)", test_name, status, seconds))
    saveRDS(result, file.path(run_dir, paste0(test_name, ".rds")))
    timings = rbind(timings, data.frame(test = test_name, seconds = round(seconds, 1), status = status))
  }
  write.csv(timings, file.path(run_dir, "timings.csv"), row.names = FALSE)
  print(timings)
}

# ---------------------------------------------------------------------------
# compare: check that two runs produced the same outputs
# ---------------------------------------------------------------------------
# Row order and object classes/attributes are ignored; values are not.
normalize = function(x){
  if(is.null(x)) return(NULL)
  if(is.data.frame(x) || is.matrix(x)){
    x = as.data.frame(x)
    if(nrow(x) > 0){
      x = x[do.call(order, unname(lapply(x, function(col) if(is.list(col)) sapply(col, toString) else col))), , drop = FALSE]
    }
    rownames(x) = NULL
    return(x)
  }
  if(is.list(x) && !inherits(x, "condition")) return(lapply(x, normalize))
  x
}

describe = function(x){
  if(inherits(x, "error")) return(paste("error:", conditionMessage(x)))
  if(is.null(x)) return("NULL")
  if(is.data.frame(x)) return(paste(nrow(x), "rows x", ncol(x), "cols"))
  if(is.list(x)) return(paste("list of", length(x)))
  class(x)[1]
}

compare_runs = function(label_a = "before", label_b = "after"){
  dir_a = file.path(out_dir, label_a)
  dir_b = file.path(out_dir, label_b)
  tests = sub("\\.rds$", "", list.files(dir_a, pattern = "\\.rds$"))
  time_a = read.csv(file.path(dir_a, "timings.csv"))
  time_b = read.csv(file.path(dir_b, "timings.csv"))
  rows = list()
  for(test_name in tests){
    path_b = file.path(dir_b, paste0(test_name, ".rds"))
    if(!file.exists(path_b)){
      rows[[test_name]] = data.frame(test = test_name, same = NA, a = "", b = "missing", detail = "")
      next
    }
    a = readRDS(file.path(dir_a, paste0(test_name, ".rds")))
    b = readRDS(path_b)
    if(inherits(a, "error") || inherits(b, "error")){
      # an error in either run needs a look, even if both runs failed the same way
      same = FALSE
      detail = "errored (see above)"
    }else{
      check = all.equal(normalize(a), normalize(b), check.attributes = FALSE)
      same = isTRUE(check)
      detail = if(same) "" else paste(head(check, 3), collapse = "; ")
    }
    rows[[test_name]] = data.frame(test = test_name, same = same, a = describe(a), b = describe(b),
                                   detail = substr(detail, 1, 200))
  }
  report = do.call(rbind, rows)
  report = base::merge(report, data.frame(test = time_a$test, secs_a = time_a$seconds), all.x = TRUE)
  report = base::merge(report, data.frame(test = time_b$test, secs_b = time_b$seconds), all.x = TRUE)
  names(report) = sub("^a$", label_a, sub("^b$", label_b, names(report)))
  print(report[, c("test", "same", "secs_a", "secs_b")], row.names = FALSE)
  differing = report[!report$same %in% TRUE, ]
  if(nrow(differing) > 0){
    cat("\nDifferences:\n")
    for(i in seq_len(nrow(differing))){
      cat("-", differing$test[i], "\n   ", label_a, ":", differing[[label_a]][i], "\n   ", label_b, ":", differing[[label_b]][i],
          "\n   ", differing$detail[i], "\n")
    }
  }else{
    cat("\nAll outputs identical:\n")
    for(i in seq_len(nrow(report))) cat("-", report$test[i], ":", report[[label_b]][i], "\n")
  }
  write.csv(report, file.path(out_dir, paste0("comparison_", label_a, "_vs_", label_b, ".csv")), row.names = FALSE)
}

if(mode == "run"){
  if(length(args) < 3) stop("run needs a label, e.g. before or after")
  run_tests(args[3], if(length(args) >= 4) args[4] else NA)
}else{
  compare_runs(if(length(args) >= 3) args[3] else "before",
               if(length(args) >= 4) args[4] else "after")
}
