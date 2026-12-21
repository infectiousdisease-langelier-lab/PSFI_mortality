# svglite (the default SVG writer behind ggsave) puts the line/fill/stroke defaults in a <style> block
# keyed to the <g class='svglite'> group. Once the group is ungrouped in Illustrator / Inkscape the
# defaults are lost and axis lines, ticks and box outlines disappear. inline_svg_styles() copies those
# defaults into every shape (shape-specific styles still win) and removes the <style> block, so the SVG
# keeps its look after ungrouping. Text stays editable text.
inline_svg_styles <- function(path) {
  x <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  if (!grepl("class='svglite'", x, fixed = TRUE) || grepl("class='glyphgroup'", x, fixed = TRUE)) return(invisible(FALSE))
  defaults <- "fill: none; stroke: #000000; stroke-linecap: round; stroke-linejoin: round; stroke-miterlimit: 10.00;"
  x <- sub("(?s)<style type='text/css'>.*?</style>", "", x, perl = TRUE)
  fix <- function(tag) {
    if (grepl("style='", tag, fixed = TRUE)) {
      sub("style='", paste0("style='", defaults, " "), tag, fixed = TRUE)
    } else {
      sub("^(<[a-z]+)", paste0("\\1 style='", defaults, "'"), tag, perl = TRUE)
    }
  }
  m <- gregexpr("<(line|polyline|polygon|path|rect|circle)\\b[^>]*>", x, perl = TRUE)
  regmatches(x, m) <- lapply(regmatches(x, m), function(v) vapply(v, fix, character(1)))
  writeLines(x, path, useBytes = TRUE)
  invisible(TRUE)
}

# Standalone use on SVGs that already exist:
#   source("fix_svg_styles.R")
#   for (f in list.files("../figures", pattern = "\\.svg$", recursive = TRUE, full.names = TRUE)) inline_svg_styles(f)
