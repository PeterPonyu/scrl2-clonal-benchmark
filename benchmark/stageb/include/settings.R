# The settings grid in the R runners (notes/benchmark/SETTINGS_GRID.md, section 2), as shared.py's setting(), call()
# and plan() for the Python runners: BENCH_SETTING=<id> selects one setting of the runner's table (id -> list(call =
# list(argument = value))), copied from that file; setting 1, the defaults, comes first and changes nothing. Refused:
# an id not in the table; setting 1 named (the primary arm's run, made with BENCH_SETTING unset); a setting with a
# BENCH_*_NATIVE switch set (every setting belongs to the matched-input arm). The caller names the output folder
# (BENCH_OUT_DIR). BENCH_SETTING_PLAN=<file>: the setting and every call's arguments written to the file as JSON, and the
# run stopped before it reads any input but the manifest (benchmark/tests/test_settings_grid.py).
bench_setting <- function(table) {
  ids <- names(table)
  stopifnot(length(table[[1]]) == 0)
  sid <- Sys.getenv("BENCH_SETTING")
  if (!nzchar(sid)) return(list(id = ids[1], changes = list()))
  if (!(sid %in% ids)) stop("BENCH_SETTING=", sid, ": not a setting of this runner (", paste(ids, collapse = ", "), ")")
  if (sid == ids[1]) stop("BENCH_SETTING=", sid, " is setting 1, the defaults: the primary arm's run, made with ",
                          "BENCH_SETTING unset")
  env <- Sys.getenv()
  native <- names(env)[grepl("^BENCH_.*_NATIVE$", names(env)) & !(env %in% c("", "0"))]
  if (length(native)) stop("BENCH_SETTING=", sid, " with ", paste(native, collapse = ", "),
                           ": every setting belongs to the matched-input arm")
  list(id = sid, changes = table[[sid]])
}

# The keyword arguments of one call: the runner's fixed ones with the setting's changes to that call.
bench_call <- function(s, name, fixed = list()) {
  kw <- fixed
  for (k in names(s$changes[[name]])) kw[[k]] <- s$changes[[name]][[k]]
  kw
}

# JSON of a named list of scalars (character, numeric, logical) or of such lists.
bench_json <- function(x) {
  if (!length(x)) return("{}")
  one <- function(a) {
    if (is.list(a)) return(bench_json(a))
    if (is.character(a)) return(paste0('"', gsub('(["\\\\])', "\\\\\\1", a), '"'))
    if (is.logical(a)) return(tolower(as.character(a)))
    format(a, digits = 15)
  }
  paste0("{", paste0('"', names(x), '": ', vapply(x, one, ""), collapse = ", "), "}")
}

bench_plan <- function(s, calls) {
  p <- Sys.getenv("BENCH_SETTING_PLAN")
  if (nzchar(p)) {
    writeLines(paste0('{"setting": "', s$id, '", "changes": ', bench_json(s$changes), ', "calls": ',
                      bench_json(calls), "}"), p)
    quit(save = "no", status = 0)
  }
}
