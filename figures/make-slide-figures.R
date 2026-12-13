# Draws the two diagrams of the slides (index.qmd) that show the idea of
# "behaviors as nodes" on a toy network of seven people. Run from the
# repository root:
#
#   Rscript figures/make-slide-figures.R
#
# - figures/slides-attributes.svg: the usual view. Behaviors are attributes of
#   the people (small badges next to each vertex).
# - figures/slides-nodes.svg: the same data, with the behaviors as two extra
#   vertices. A tie from a person to a behavior means the person engages in it.

pos <- list(
  A = c(70, 60),
  B = c(170, 35),
  C = c(130, 130),
  D = c(250, 95),
  E = c(340, 45),
  F = c(380, 140),
  G = c(470, 85),
  S = c(170, 270),
  K = c(370, 270)
)
people <- c("A", "B", "C", "D", "E", "F", "G")
friend <- c("A-B", "A-C", "B-C", "C-D", "B-D", "D-E", "D-F", "E-F", "F-G")
smoke  <- c("A", "C", "E")
drink  <- c("A", "B", "C", "F")

col <- c(
  person = "#5b6770",
  S      = "#d9822b",
  K      = "#7a5cc2",
  plain  = "#9aa3aa"
)

width  <- 540
height <- 320

ends <- function(e) strsplit(e, "-", fixed = TRUE)[[1]]

svg_line <- function(a, b, stroke, lwd) {
  sprintf(
    '<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="%s" stroke-width="%g"/>',
    pos[[a]][1], pos[[a]][2], pos[[b]][1], pos[[b]][2], stroke, lwd
  )
}

svg_person <- function(v, badges = FALSE) {
  x   <- pos[[v]][1]
  y   <- pos[[v]][2]
  out <- c(
    sprintf(
      '<circle cx="%g" cy="%g" r="17" fill="%s"/>', x, y, col[["person"]]
    ),
    sprintf(
      paste0(
        '<text x="%g" y="%g" font-size="16" fill="white" ',
        'text-anchor="middle" font-weight="bold">%s</text>'
      ),
      x, y + 6, v
    )
  )
  if (!badges)
    return(out)

  # Behaviors as attributes: a small badge for each behavior of the person
  if (v %in% smoke) out <- c(out, sprintf(
    '<circle cx="%g" cy="%g" r="7" fill="%s" stroke="white" stroke-width="2"/>',
    x + 16, y - 14, col[["S"]]
  ))
  if (v %in% drink) out <- c(out, sprintf(
    '<circle cx="%g" cy="%g" r="7" fill="%s" stroke="white" stroke-width="2"/>',
    x + 16, y + 14, col[["K"]]
  ))
  out
}

svg_behavior <- function(v, label) {
  x <- pos[[v]][1]
  y <- pos[[v]][2]
  c(
    sprintf(
      '<rect x="%g" y="%g" width="96" height="34" rx="6" fill="%s"/>',
      x - 48, y - 17, col[[v]]
    ),
    sprintf(
      paste0(
        '<text x="%g" y="%g" font-size="16" fill="white" ',
        'text-anchor="middle" font-weight="bold">%s</text>'
      ),
      x, y + 6, label
    )
  )
}

svg_legend <- function() {
  c(
    sprintf(
      '<circle cx="30" cy="250" r="7" fill="%s"/>', col[["S"]]
    ),
    '<text x="44" y="256" font-size="16" fill="#33404a">smokes</text>',
    sprintf(
      '<circle cx="30" cy="280" r="7" fill="%s"/>', col[["K"]]
    ),
    '<text x="44" y="286" font-size="16" fill="#33404a">drinks</text>'
  )
}

write_svg <- function(file, body) {
  writeLines(
    c(
      sprintf(
        paste0(
          '<svg xmlns="http://www.w3.org/2000/svg" width="%g" height="%g" ',
          'viewBox="0 0 %g %g" font-family="Helvetica, Arial, sans-serif">'
        ),
        width, height, width, height
      ),
      body,
      "</svg>"
    ),
    file
  )
  invisible(file)
}

friend_lines <- unlist(lapply(friend, function(e) {
  v <- ends(e)
  svg_line(v[1], v[2], col[["plain"]], 2.5)
}))

## Behaviors as attributes -----------------------------------------------------
write_svg("figures/slides-attributes.svg", c(
  friend_lines,
  unlist(lapply(people, svg_person, badges = TRUE)),
  svg_legend()
))

## Behaviors as nodes ----------------------------------------------------------
behavior_lines <- c(
  vapply(
    smoke,
    function(v) svg_line(v, "S", col[["S"]], 2.5),
    character(1)
  ),
  vapply(
    drink,
    function(v) svg_line(v, "K", col[["K"]], 2.5),
    character(1)
  )
)

write_svg("figures/slides-nodes.svg", c(
  behavior_lines,
  friend_lines,
  unlist(lapply(people, svg_person)),
  svg_behavior("S", "smoking"),
  svg_behavior("K", "drinking")
))
