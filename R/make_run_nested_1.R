## ---------------------------------------------------------------------------
## Builds run_nested(seed) out of your existing Section 05, without you editing
## the pipeline by hand.
##
## It reads tb_pipeline_v3_2.R, lifts the body of `if (RUN[["nested"]]) { ... }`
## verbatim, and wraps it in a function that seeds first and returns the objects
## the stability analysis needs. Nothing inside the block is rewritten, so the
## modelling stays exactly what you have been running.
##
## Usage, in a fresh session:
##
##   source("tb_pipeline_v3_2.R")            # with RUN all FALSE, see note below
##   source("make_run_nested.R")
##   run_nested <- build_run_nested("tb_pipeline_v3_2.R")
##   source("consensus_selection.R")
##
## NOTE. Set every RUN flag to FALSE before sourcing the pipeline. You want its
## configuration and helper functions in the session, not another full run --
## and the nested block loads its own s03 checkpoint, so acquisition and
## integration do not need to re-run. They must have run at least once already.
## ---------------------------------------------------------------------------

build_run_nested <- function(path = "tb_pipeline_v3_2.R",
                             quiet_figures = TRUE,
                             per_seed_outputs = TRUE) {

  txt   <- readLines(path, warn = FALSE)
  start <- grep('^if \\(RUN\\[\\["nested"\\]\\]\\)', txt)
  if (length(start) != 1L)
    stop("could not find a unique `if (RUN[[\"nested\"]])` line in ", path)

  ## brace balance, ignoring braces in strings and comments
  depth <- 0L; end <- NA_integer_
  for (i in seq(start, length(txt))) {
    ch <- strsplit(txt[i], "")[[1]]
    instr <- ""; esc <- FALSE
    for (c in ch) {
      if (nzchar(instr)) {
        if (esc) esc <- FALSE
        else if (c == "\\") esc <- TRUE
        else if (c == instr) instr <- ""
      } else if (c %in% c('"', "'")) instr <- c
      else if (c == "#") break
      else if (c == "{") depth <- depth + 1L
      else if (c == "}") {
        depth <- depth - 1L
        if (depth == 0L) { end <- i; break }
      }
    }
    if (!is.na(end)) break
  }
  if (is.na(end)) stop("unbalanced braces after line ", start)
  message(sprintf("lifted Section 05 from lines %d-%d (%d lines)",
                  start, end, end - start + 1L))

  body_txt <- paste(txt[(start + 1L):(end - 1L)], collapse = "\n")

  function(seed) {
    set.seed(seed)

    ## Figures and CSVs are the expensive, disposable part of a stability sweep.
    ## These are global functions called from other global functions, so a local
    ## shadow would not be seen -- reassign globally and restore on exit.
    g <- globalenv()
    stash <- list()
    swap <- function(name, value) {
      if (exists(name, envir = g, inherits = FALSE)) {
        stash[[name]] <<- get(name, envir = g)
        assign(name, value, envir = g)
      }
    }
    on.exit({
      for (nm in names(stash)) assign(nm, stash[[nm]], envir = g)
    }, add = TRUE)

    if (quiet_figures) swap("save_fig", function(...) invisible(NULL))
    if (per_seed_outputs) {
      tag <- sprintf("seed%03d", seed)
      dir.create(file.path(ROOT, tag), recursive = TRUE, showWarnings = FALSE)
      dir.create(file.path(FIG_ROOT, tag), recursive = TRUE, showWarnings = FALSE)
      swap("out", function(...) file.path(ROOT, tag, ...))
      swap("fig", function(...) file.path(FIG_ROOT, tag, ...))
    }

    env <- new.env(parent = globalenv())
    eval(parse(text = body_txt), envir = env)

    get0_ <- function(n, d = NULL) if (exists(n, envir = env)) get(n, envir = env) else d

    wc <- get0_("wc_out")
    if (is.null(wc))
      stop("wc_out not produced for seed ", seed,
           " -- NESTED_DEGRADE is probably FALSE, so there is no worst-case curve")

    ## consensus_selection.R expects columns k / worst / se
    wc <- data.frame(k     = wc$k,
                     worst = wc$worst_case_sens,
                     se    = wc$worst_case_se)

    fr <- get0_("freq_ref")
    list(seed   = seed,
         wc     = wc,
         freq   = if (is.null(fr)) numeric(0) else setNames(as.numeric(fr), names(fr)),
         panel  = get0_("CORE", character(0)),
         k      = get0_("K_STAR", NA_integer_),
         curve  = get0_("curve"),
         cormat = get0_("CORMAT"))
  }
}


## --- one seed first, before committing to twenty ----------------------------
## A single run tells you the wiring is right and how long the sweep will take.
##
##   run_nested <- build_run_nested()
##   t0 <- Sys.time(); one <- run_nested(1L); print(Sys.time() - t0)
##   str(one$wc); one$k; head(sort(one$freq, decreasing = TRUE))
##
## Multiply that elapsed time by length(SEEDS). If it is hours, drop to
## SEEDS <- 1:8 for a first look, or use run_seeds(cores = 4). Eight seeds is
## enough to see whether k is stable to within a gene or swinging from 5 to 15.
