# Code shared by the "behaviors as nodes" documents:
#
# - part1.qmd (model 1: the directed model)
# - part2.qmd (model 2: peer exposure)
# - part3.qmd (model 3: behavioral homophily)
# - part4.qmd (validation of model 1)
#
# The documents read this file with knitr::read_chunk(). Each section marked
# with `## ---- <label>` becomes the code of the empty chunk with the same label,
# so a document can show it or run it silently (`include: false`). Run the
# sections in order: `build-network` draws the genders from the random seed set
# in `setup`. When running a document interactively, source this whole file
# instead (the documents do this when `interactive()` is TRUE).

## ---- setup
library(ergm)

set.seed(3312)

n_people <- 300
n_tot    <- n_people + 2

# Loads results/<name>.rds if it exists; otherwise evaluates `expr` (for
# example, an ergm() call) and saves the result there.
fit_or_load <- function(name, expr) {
  path <- file.path("results", paste0(name, ".rds"))
  if (file.exists(path))
    return(readRDS(path))

  if (missing(expr))
    stop(
      "File ", path, " not found. Render the document that fits '", name,
      "' first."
    )

  ans <- expr
  dir.create("results", showWarnings = FALSE)
  saveRDS(ans, path)
  ans
}

# Labels for the ERGM tables. Terms that mean the same thing in the directed
# and undirected models share a label, so they share a row.
coef_labels <- list(
  "edges"                              = "Edges",
  "nodematch.group"                    = "Gender homophily",
  "nodeifactor.type.smoking"           = "Smoking",
  "nodefactor.type.smoking"            = "Smoking",
  "nodeifactor.type.drinking"          = "Drinking",
  "nodefactor.type.drinking"           = "Drinking",
  "mix.group.female.smoking"           = "Female × smoking",
  "mix.group.female.drinking"          = "Female × drinking",
  "mix.group.drinking.female"          = "Female × drinking",
  "F(nodeicov(\"is_behavior\"))~ostar2" = "Co-occurrence",
  "Sum~cooccurrence"                   = "Co-occurrence",
  "Sum~exposure.smoking"               = "Exposure: smoking",
  "Sum~exposure.drinking"              = "Exposure: drinking",
  "Sum~nonmatch.smoking"               = "Non-match: smoking",
  "Sum~nonmatch.drinking"              = "Non-match: drinking"
)

# Tabulates one or more ergm fits as a markdown table with texreg. Offsets are
# left out because they are not in `coef_labels`.
ergm_table <- function(models, ...) {
  tab <- texreg::matrixreg(
    models,
    custom.coef.map = coef_labels,
    star.symbol     = "\\*",
    output.type     = "ascii",
    trim            = TRUE,
    single.row      = TRUE,
    ...
  )
  colnames(tab) <- tab[1, ]
  knitr::kable(
    tab[-1, ],
    caption = paste(
      "Standard errors in parentheses.",
      "\\*\\*\\* p < 0.001; \\*\\* p < 0.01; \\* p < 0.05."
    )
  )
}

# Compares true and estimated coefficients as a markdown table. Stochastic
# approximation stores offsets as large negative numbers, so we set them back
# to -Inf.
compare_coefs <- function(fit, true_coef) {
  est <- coef(fit)
  est[fit$offset] <- -Inf
  knitr::kable(
    data.frame(
      true      = true_coef,
      estimate  = round(est, 2),
      se        = round(sqrt(diag(vcov(fit))), 2),
      row.names = names(est)
    ),
    caption = "Comparison of true and estimated coefficients"
  )
}

## ---- build-network
gender <- sample(c("female", "male"), n_people, replace = TRUE)

net <- network.initialize(n_tot, directed = TRUE)

net %v% "type"         <- c(rep("person", n_people), "smoking", "drinking")
net %v% "group"        <- c(gender, "smoking", "drinking")
net %v% "is_behavior"  <- c(rep(0, n_people), 1, 1)
net %v% "vertex.names" <- c(paste0("p", 1:n_people), "smoking", "drinking")

table(net %v% "group")

## ---- mixing-cells
grp_levels <- sort(unique(net %v% "group"))
mix_cells  <- matrix(
  FALSE,
  nrow     = length(grp_levels),
  ncol     = length(grp_levels),
  dimnames = list(grp_levels, grp_levels)
)
mix_cells["female", c("smoking", "drinking")] <- TRUE
mix_cells

## ---- formula
model <- ~ edges + nodematch("group") +
  nodeifactor("type", levels = c("smoking", "drinking")) +
  nodemix("group", levels2 = mix_cells) +
  F(~ostar(2), ~nodeicov("is_behavior")) +
  offset(nodeofactor("type", levels = c("smoking", "drinking")))

## ---- simulate
true_coef <- c(
  edges                    = -4.6,
  nodematch.gender         = 0.8,
  nodeifactor.smoking      = 2.7,
  nodeifactor.drinking     = 4.1,
  mix.female.drinking      = -0.6,
  mix.female.smoking       = -0.8,
  cooccurrence             = 1.2,
  offset.smoking.sends     = -Inf,
  offset.drinking.sends    = -Inf
)

net_sim <- simulate(
  update(model, net ~ .),
  coef    = unname(true_coef),
  seed    = 1231,
  control = control.simulate.formula(MCMC.burnin = 1e5)
)

summary(update(model, net_sim ~ .))

## ---- model2-network
unet <- network.initialize(n_tot, directed = FALSE)

unet %v% "type"         <- net %v% "type"
unet %v% "group"        <- net %v% "group"
unet %v% "is_behavior"  <- net %v% "is_behavior"
unet %v% "vertex.names" <- net %v% "vertex.names"

type_levels <- sort(unique(unet %v% "type"))
behav_cell  <- matrix(
  FALSE,
  nrow     = length(type_levels),
  ncol     = length(type_levels),
  dimnames = list(type_levels, type_levels)
)
behav_cell["drinking", "smoking"] <- TRUE
behav_cell

## ---- model2-formula
model2 <- ~ edges + nodematch("group") +
  nodefactor("type", levels = c("smoking", "drinking")) +
  nodemix("group", levels2 = mix_cells) +
  Sum(
    list(
      ~F(~kstar(2), ~nodecov("is_behavior") == 1),
      -1 ~ F(~kstar(2), ~nodefactor("type", levels = "smoking") == 1),
      -1 ~ F(~kstar(2), ~nodefactor("type", levels = "drinking") == 1)
    ),
    "cooccurrence"
  ) +
  Sum(
    list(
      ~F(~triangle, ~nodefactor("type", levels = "drinking") == 0),
      -1 ~ F(~triangle, ~nodecov("is_behavior") == 0)
    ),
    "exposure.smoking"
  ) +
  Sum(
    list(
      ~F(~triangle, ~nodefactor("type", levels = "smoking") == 0),
      -1 ~ F(~triangle, ~nodecov("is_behavior") == 0)
    ),
    "exposure.drinking"
  ) +
  offset(nodemix("type", levels2 = behav_cell))
