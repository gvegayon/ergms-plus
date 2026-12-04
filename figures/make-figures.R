# Draws the figures that show, step by step, how the F() and Sum() terms of
# models 1 to 3 count their statistic on a toy network. Run from the repository root:
#
#   Rscript figures/make-figures.R
#
# The toy network has three people, A, B, and C, who are all friends, and the
# two behavior vertices, S (smoking) and D (drinking). A and C smoke and
# drink; B only drinks. Its counts were checked against summary() in ergm.

pos <- list(
  A = c(20, 30),
  B = c(70, 5),
  C = c(120, 30),
  S = c(40, 100),
  D = c(100, 100)
)
friend <- c("A-B", "B-C", "A-C")
smoke  <- c("A-S", "C-S")
drink  <- c("A-D", "B-D", "C-D")

col <- c(
  person = "#5b6770",
  S      = "#d9822b",
  D      = "#7a5cc2",
  all    = "#33404a",
  result = "#1f77b4",
  cut    = "#d62728",
  faint  = "#d5d9dc",
  plain  = "#9aa3aa"
)

panel_w  <- 200
panel_h  <- 175
offset_x <- 12
offset_y <- 25

ends <- function(e) strsplit(e, "-", fixed = TRUE)[[1]]

# Draws the tie e ("A-B"). With `arrow`, a color, the tie is drawn from A to
# B with an arrowhead of that color that stops at the edge of B.
svg_line <- function(e, x0, y0, attrs, arrow = NULL) {
  p  <- pos[ends(e)]
  a  <- c(x0, y0) + p[[1]]
  b  <- c(x0, y0) + p[[2]]
  if (is.null(arrow)) {
    return(sprintf(
      '<line x1="%g" y1="%g" x2="%g" y2="%g" %s/>',
      a[1], a[2], b[1], b[2], attrs
    ))
  }
  u    <- (b - a) / sqrt(sum((b - a)^2))
  tip  <- b - 12 * u
  base <- tip - 8 * u
  n    <- c(-u[2], u[1]) * 4
  head <- rbind(tip, base + n, base - n)
  c(
    sprintf(
      '<line x1="%g" y1="%g" x2="%g" y2="%g" %s/>',
      a[1], a[2], base[1], base[2], attrs
    ),
    sprintf(
      '<polygon points="%s" fill="%s"/>',
      paste(sprintf("%g,%g", head[, 1], head[, 2]), collapse = " "), arrow
    )
  )
}

svg_node <- function(v, x0, y0, dim) {
  x    <- x0 + pos[[v]][1]
  y    <- y0 + pos[[v]][2]
  fill <- if (v %in% c("S", "D")) col[[v]] else col[["person"]]
  shape <- if (v %in% c("S", "D")) {
    sprintf(
      '<rect x="%g" y="%g" width="20" height="20" rx="3" fill="%s"/>',
      x - 10, y - 10, fill
    )
  } else {
    sprintf('<circle cx="%g" cy="%g" r="10" fill="%s"/>', x, y, fill)
  }
  sprintf(
    paste0(
      '<g opacity="%g">%s<text x="%g" y="%g" font-size="10" fill="white" ',
      'text-anchor="middle" font-weight="bold">%s</text></g>'
    ),
    if (v %in% dim) 0.3 else 1, shape, x, y + 4, v
  )
}

# One panel of a figure.
#   edges: ties drawn in the panel; hl: the ties to highlight; cut: ties that
#   the filter drops; tri: triangles to shade, as vectors of three vertices;
#   dim: vertices to fade; count, unit: the number shown next to the graph;
#   directed: whether to draw the ties as arrows.
svg_panel <- function(
    i,
    label,
    count,
    unit,
    edges    = character(0),
    hl       = character(0),
    hcol     = col[["all"]],
    cut      = character(0),
    tri      = list(),
    dim      = character(0),
    directed = FALSE
) {
  arr <- function(colour) if (directed) colour
  x0  <- (i - 1) * panel_w + offset_x
  y0  <- offset_y
  out <- character(0)

  for (t in tri) {
    xy <- vapply(
      pos[t],
      function(p) sprintf("%g,%g", x0 + p[1], y0 + p[2]),
      character(1)
    )
    out <- c(out, sprintf(
      '<polygon points="%s" fill="%s" fill-opacity="0.18"/>',
      paste(xy, collapse = " "), hcol
    ))
  }
  for (e in cut) {
    out <- c(out, svg_line(
      e, x0, y0,
      sprintf(
        'stroke="%s" stroke-width="2" stroke-dasharray="4 3"',
        col[["cut"]]
      ),
      arr(col[["cut"]])
    ))
  }
  for (e in setdiff(edges, hl)) {
    stroke <- if (length(hl)) col[["faint"]] else col[["plain"]]
    out <- c(out, svg_line(
      e, x0, y0,
      sprintf('stroke="%s" stroke-width="1.5"', stroke),
      arr(stroke)
    ))
  }
  for (e in hl) {
    out <- c(out, svg_line(
      e, x0, y0,
      sprintf('stroke="%s" stroke-width="3.5"', hcol),
      arr(hcol)
    ))
  }
  for (v in names(pos)) out <- c(out, svg_node(v, x0, y0, dim))

  cx <- (i - 1) * panel_w + 176
  c(
    out,
    sprintf(
      paste0(
        '<text x="%g" y="82" font-size="26" font-weight="bold" ',
        'text-anchor="middle" fill="%s">%s</text>'
      ),
      cx, hcol, count
    ),
    sprintf(
      paste0(
        '<text x="%g" y="98" font-size="10" text-anchor="middle" ',
        'fill="#6b7780">%s</text>'
      ),
      cx, if (count == 1) sub("s$", "", unit) else unit
    ),
    sprintf(
      paste0(
        '<text x="%g" y="%g" font-size="12" text-anchor="middle" ',
        'fill="#33404a">%s</text>'
      ),
      (i - 1) * panel_w + 85, panel_h - 12, label
    )
  )
}

write_figure <- function(file, panels) {
  n <- length(panels)
  w <- n * panel_w
  sep <- vapply(
    seq_len(n - 1),
    function(i) {
      sprintf(
        '<line x1="%g" y1="10" x2="%g" y2="%g" stroke="#e3e6e8"/>',
        i * panel_w, i * panel_w, panel_h - 35
      )
    },
    character(1)
  )
  svg <- c(
    sprintf(
      paste0(
        '<svg xmlns="http://www.w3.org/2000/svg" width="%g" height="%g" ',
        'viewBox="0 0 %g %g" font-family="Helvetica, Arial, sans-serif">'
      ),
      w, panel_h, w, panel_h
    ),
    sprintf('<rect width="%g" height="%g" fill="white"/>', w, panel_h),
    unlist(panels),
    if (n > 1) sep,
    "</svg>"
  )
  writeLines(svg, file)
  invisible(file)
}

## Co-occurrence (model 1) ----------------------------------------------------
# Directed version of the toy network: the friendships form the cycle
# A -> B -> C -> A, and people send the ties to the behaviors. ostar(2) on the
# ties pointing to a behavior counts only 2-stars centered on a person,
# because behaviors send no ties: 2.
behav <- c(smoke, drink)
write_figure("figures/cooccurrence-directed.svg", list(
  svg_panel(
    1, "(a) Filter", 5, "ties kept",
    edges    = behav,
    hl       = behav,
    cut      = c("A-B", "B-C", "C-A"),
    directed = TRUE
  ),
  svg_panel(
    2, "(b) Out-2-stars (co-occurrence)", 2, "2-stars",
    edges    = behav,
    hl       = c("A-S", "A-D", "C-S", "C-D"),
    hcol     = col[["result"]],
    dim      = "B",
    directed = TRUE
  )
))

## Co-occurrence (model 2) ----------------------------------------------------
# kstar(2) on the person-behavior ties, minus the 2-stars centered on each
# behavior: 6 - 1 - 3 = 2.
write_figure("figures/cooccurrence.svg", list(
  svg_panel(
    1, "(a) Filter", 6, "2-stars",
    edges = behav,
    hl    = behav,
    cut   = friend
  ),
  svg_panel(
    2, "(b) Smoke-centered", 1, "2-stars",
    edges = behav,
    hl    = smoke,
    hcol  = col[["S"]],
    dim   = c("B", "D")
  ),
  svg_panel(
    3, "(c) Drink-centered", 3, "2-stars",
    edges = behav,
    hl    = drink,
    hcol  = col[["D"]],
    dim   = "S"
  ),
  svg_panel(
    4, "(d) Person-centered (co-occurrence)", 2, "2-stars",
    edges = behav,
    hl    = c("A-S", "A-D", "C-S", "C-D"),
    hcol  = col[["result"]],
    dim   = "B"
  )
))

## Smoking exposure (model 2) -------------------------------------------------
# Triangles without the drinking ties, minus the triangles among people:
# 2 - 1 = 1.
no_drink <- c(friend, smoke)
write_figure("figures/exposure.svg", list(
  svg_panel(
    1, "(a) Filter", 2, "triangles",
    edges = no_drink,
    hl    = no_drink,
    cut   = drink,
    tri   = list(c("A", "B", "C"), c("A", "C", "S"))
  ),
  svg_panel(
    2, "(b) People only", 1, "triangles",
    edges = no_drink,
    hl    = friend,
    hcol  = col[["person"]],
    tri   = list(c("A", "B", "C")),
    dim   = c("S", "D")
  ),
  svg_panel(
    3, "(c) Smoking exposure", 1, "triangles",
    edges = no_drink,
    hl    = c("A-C", "A-S", "C-S"),
    hcol  = col[["result"]],
    tri   = list(c("A", "C", "S")),
    dim   = c("B", "D")
  )
))

## Smoking non-match (model 3) ------------------------------------------------
# kstar(2) without the drinking ties, minus the 2-stars among people and those
# centered on smoking, minus two 2-stars per smoking-exposure triangle:
# 8 - 3 - 1 - 2 = 2.
write_figure("figures/nonmatch.svg", list(
  svg_panel(
    1, "(a) Filter", 8, "2-stars",
    edges = no_drink,
    hl    = no_drink,
    cut   = drink
  ),
  svg_panel(
    2, "(b) People only", 3, "2-stars",
    edges = no_drink,
    hl    = friend,
    hcol  = col[["person"]],
    dim   = c("S", "D")
  ),
  svg_panel(
    3, "(c) Smoke-centered", 1, "2-stars",
    edges = no_drink,
    hl    = smoke,
    hcol  = col[["S"]],
    dim   = c("B", "D")
  ),
  svg_panel(
    4, "(d) Exposure triangles", 2, "2-stars",
    edges = no_drink,
    hl    = c("A-C", "A-S", "C-S"),
    hcol  = col[["S"]],
    tri   = list(c("A", "C", "S")),
    dim   = c("B", "D")
  ),
  svg_panel(
    5, "(e) Non-match", 2, "2-stars",
    edges = no_drink,
    hl    = c("A-B", "B-C", "A-S", "C-S"),
    hcol  = col[["result"]],
    dim   = "D"
  )
))
