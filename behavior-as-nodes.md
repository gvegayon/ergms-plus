# Behaviors as nodes: a constrained ERGM for smoking and drinking
George G. Vega Yon
2026-11-23

## Idea

Exponential Random Graph Models (ERGMs) are usually fitted on networks
where every vertex is the same kind of thing. Here we extend a social
network of people with two extra vertices that represent **behaviors**:
smoking and drinking. A tie from person $i$ to the vertex `smoking`
means that $i$ smokes.

With this trick, a single ERGM jointly models (a) the friendship network
and (b) who engages in each behavior. To make it work, we need to forbid
the ties that make no sense:

- Behaviors cannot send ties, neither to people nor to each other.
- People can send ties to people (friendship) and to behaviors
  (adoption).

We impose these restrictions with offset terms whose coefficient is
`-Inf`, which removes from the support every network where a behavior
vertex sends a tie \[see the chapter “Using constraints in ERGMs” in
*Applied Network Science with R*\].

Fitting these models takes a few minutes, so we save each fitted model
to the `results/` folder. When re-rendering, a model is loaded from
there if its file exists, and fitted (and saved) otherwise. The files
are not tied to the code, so after changing a model or its data, delete
the corresponding file (or the whole folder) to refit it.

The model has the following terms:

| Term | What it captures |
|:---|:---|
| `edges` | Baseline density of the friendship network |
| `nodematch("group")` | Gender homophily in friendship (a person and a behavior never match) |
| `nodeifactor("type")` | Baseline prevalence of smoking and drinking (people as reference) |
| `nodemix("group")` | Gender differences in smoking and drinking (males as reference) |
| `F(~ostar(2), ~nodeicov("is_behavior"))` | Co-occurrence: people who both smoke and drink |
| `offset(nodeofactor("type"))` | Constraint: behaviors send no ties (`-Inf`) |

## Setup

``` r
library(ergm)

set.seed(3312)

n_people <- 300
n        <- n_people + 2

# Loads results/<name>.rds if it exists; otherwise evaluates `expr` (for
# example, an ergm() call) and saves the result there.
fit_or_load <- function(name, expr) {
  path <- file.path("results", paste0(name, ".rds"))
  if (file.exists(path))
    return(readRDS(path))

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
```

The first 300 vertices are people; vertex 301 is `smoking` and vertex
302 is `drinking`. We create the vertex attributes that the terms use:

- `type`: `"person"`, `"smoking"`, or `"drinking"`.
- `group`: gender for people (`"female"`, `"male"`) and the behavior
  name for the behavior vertices. Crossing gender with behavior in a
  single mixing matrix gives us the gender effects.
- `is_behavior`: 1 for the behavior vertices, used to filter the
  network.

``` r
gender <- sample(c("female", "male"), n_people, replace = TRUE)

net <- network.initialize(n, directed = TRUE)

net %v% "type"        <- c(rep("person", n_people), "smoking", "drinking")
net %v% "group"       <- c(gender, "smoking", "drinking")
net %v% "is_behavior" <- c(rep(0, n_people), 1, 1)
net %v% "vertex.names" <- c(paste0("p", 1:n_people), "smoking", "drinking")

table(net %v% "group")
```

    drinking   female     male  smoking 
           1      164      136        1 

## Specifying the terms

### Gender homophily

`nodematch("group")` counts the ties between vertices with the same
`group`. A person and a behavior never share a `group`, and behaviors
cannot send ties, so the term counts only friendships between people of
the same gender.

### Baseline behavior prevalence

`nodeifactor("type", levels = c("smoking", "drinking"))` counts the ties
received by each behavior. People are the reference category, so for a
person-to-behavior tie the log-odds are
`edges + nodeifactor.type.<behavior>`. We name the levels explicitly
because `levels = -1` would drop the first level in alphabetical order,
which is `drinking`.

### Gender and behavior

`nodemix("group")` returns one statistic per cell of the (directed)
`group` $\times$ `group` mixing matrix. We keep only the
`female -> smoking` and `female -> drinking` cells, so males are the
reference category. The `levels2` argument takes a logical matrix whose
rows and columns follow the sorted levels of the attribute.

``` r
grp_levels <- sort(unique(net %v% "group"))
mix_cells  <- matrix(
  FALSE,
  nrow     = length(grp_levels),
  ncol     = length(grp_levels),
  dimnames = list(grp_levels, grp_levels)
)
mix_cells["female", c("smoking", "drinking")] <- TRUE
mix_cells
```

             drinking female  male smoking
    drinking    FALSE  FALSE FALSE   FALSE
    female       TRUE  FALSE FALSE    TRUE
    male        FALSE  FALSE FALSE   FALSE
    smoking     FALSE  FALSE FALSE   FALSE

### Co-occurrence of smoking and drinking

The number of people who both smoke and drink is the number of
out-2-stars centered on a person whose two endpoints are the behaviors.
The `F()` operator evaluates `ostar(2)` on the network that keeps only
ties pointing to a behavior vertex, which is exactly that count. This is
the only dyad-dependent behavior term, so the model needs MCMC.

### Constraint

`offset(nodeofactor("type", levels = c("smoking", "drinking")))` counts
ties sent by each behavior vertex. Fixing both coefficients at `-Inf`
rules them out.

``` r
model <- ~ edges + nodematch("group") +
  nodeifactor("type", levels = c("smoking", "drinking")) +
  nodemix("group", levels2 = mix_cells) +
  F(~ostar(2), ~nodeicov("is_behavior")) +
  offset(nodeofactor("type", levels = c("smoking", "drinking")))
```

## Simulating data

We choose parameters that give a sparse friendship network with gender
homophily, a smoking prevalence of about 20% among males, a drinking
prevalence of about 45% among males, lower rates among females, and a
positive association between smoking and drinking. The coefficients
follow the order of the statistics in `summary()` (note that `nodemix`
lists the `female -> drinking` cell before `female -> smoking`); the
names are for our reference, so we drop them before simulating.

``` r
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
```

                                edges                   nodematch.group 
                                 1631                              1018 
             nodeifactor.type.smoking         nodeifactor.type.drinking 
                                   45                               106 
            mix.group.female.drinking          mix.group.female.smoking 
                                   47                                22 
    F(nodeicov("is_behavior"))~ostar2  offset(nodeofactor.type.smoking) 
                                   27                                 0 
    offset(nodeofactor.type.drinking) 
                                    0 

The offset statistics are zero: behaviors sent no ties. Let’s look at
the behaviors by gender.

``` r
adj      <- as.matrix(net_sim)
smokes   <- adj[1:n_people, n_people + 1]
drinks   <- adj[1:n_people, n_people + 2]

aggregate(
  cbind(smokes, drinks, both = smokes * drinks) ~ gender,
  data = data.frame(smokes, drinks, gender),
  FUN  = mean
)
```

      gender    smokes    drinks       both
    1 female 0.1341463 0.2865854 0.05487805
    2   male 0.1691176 0.4338235 0.13235294

Behaviors are not people, so in the plot we drop the two behavior
vertices and show each person’s behaviors through the shape of their
vertex. The `vertex.sides` and `vertex.rot` arguments of
`plot.network()` draw each vertex as a regular polygon with the given
number of sides, rotated by the given angle in degrees.

``` r
friendship <- get.inducedSubgraph(net_sim, 1:n_people)

# 1 = neither, 2 = smokes only, 3 = drinks only, 4 = both
behavior <- 1 + smokes + 2 * drinks
shapes   <- data.frame(
  label = c("Neither", "Smokes", "Drinks", "Smokes and drinks"),
  sides = c(4, 3, 3, 4),
  rot   = c(45, 90, 270, 0),
  pch   = c(22, 24, 25, 23)
)

vcol <- ifelse(gender == "female", "steelblue", "gold")

plot(
  friendship,
  vertex.col    = vcol,
  vertex.sides  = shapes$sides[behavior],
  vertex.rot    = shapes$rot[behavior],
  vertex.cex    = 1.2,
  edge.col      = adjustcolor("gray40", alpha.f = 0.3),
  arrowhead.cex = 0.5
)
legend(
  "topleft",
  legend = c("Female", "Male", shapes$label),
  pch    = c(16, 16, shapes$pch),
  col    = c("steelblue", "gold", rep("black", 4)),
  pt.bg  = "gray80",
  pt.cex = 1.3,
  bty    = "n"
)
```

![](behavior-as-nodes_files/figure-commonmark/plot-1.png)

## Fitting the model

We fit the model on the simulated network, fixing the offsets at `-Inf`.

``` r
fit <- fit_or_load(
  "fit1",
  ergm(
    update(model, net_sim ~ .),
    offset.coef = c(-Inf, -Inf),
    control     = control.ergm(seed = 8812)
  )
)

ergm_table(fit, custom.model.names = "Model 1")
```

|                   | Model 1             |
|:------------------|:--------------------|
| Edges             | -4.56 (0.05) \*\*\* |
| Gender homophily  | 0.79 (0.06) \*\*\*  |
| Smoking           | 2.31 (0.31) \*\*\*  |
| Drinking          | 4.10 (0.20) \*\*\*  |
| Female × smoking  | -0.08 (0.33)        |
| Female × drinking | -0.64 (0.24) \*\*   |
| Co-occurrence     | 1.19 (0.34) \*\*\*  |
| AIC               | 15510.66            |
| BIC               | 15576.58            |
| Log Likelihood    | -7748.33            |

Standard errors in parentheses. \*\*\* p \< 0.001; \*\* p \< 0.01; \* p
\< 0.05.

Comparing the estimates with the true values:

``` r
est <- coef(fit)
data.frame(
  true     = true_coef,
  estimate = round(est, 2),
  se       = round(sqrt(diag(vcov(fit))), 2),
  row.names = names(est)
)
```

                                      true estimate   se
    edges                             -4.6    -4.56 0.05
    nodematch.group                    0.8     0.79 0.06
    nodeifactor.type.smoking           2.7     2.31 0.31
    nodeifactor.type.drinking          4.1     4.10 0.20
    mix.group.female.drinking         -0.6    -0.64 0.24
    mix.group.female.smoking          -0.8    -0.08 0.33
    F(nodeicov("is_behavior"))~ostar2  1.2     1.19 0.34
    offset(nodeofactor.type.smoking)  -Inf     -Inf 0.00
    offset(nodeofactor.type.drinking) -Inf     -Inf 0.00

The behavior parameters rest on only 300 dyads each (one per person), so
their standard errors are wide; the friendship parameters are estimated
on almost 90,000 dyads and are much more precise.

## Diagnostics

``` r
mcmc.diagnostics(fit, which = "plots")
```

![](behavior-as-nodes_files/figure-commonmark/mcmc-diagnostics-1.png)

![](behavior-as-nodes_files/figure-commonmark/mcmc-diagnostics-2.png)

    Note: MCMC diagnostics shown here are from the last round of
      simulation, prior to computation of final parameter estimates.
      Because the final estimates are refinements of those used for this
      simulation run, these diagnostics may understate model performance.
      To directly assess the performance of the final model on in-model
      statistics, please use the GOF command: gof(ergmFitObject,
      GOF=~model).

``` r
gof_fit <- gof(fit, GOF = ~ model)
gof_fit
```

    Goodness-of-fit for model statistics 

                                       obs  min    mean  max MC p-value
    edges                             1631 1538 1632.54 1725       0.96
    nodematch.group                   1018  921 1014.61 1070       1.00
    nodeifactor.type.smoking            45   34   45.12   60       1.00
    nodeifactor.type.drinking          106   86  107.96  129       0.78
    mix.group.female.drinking           47   33   49.88   65       0.70
    mix.group.female.smoking            22   15   24.28   35       0.80
    F(nodeicov("is_behavior"))~ostar2   27   18   26.98   37       1.00

Simulations from the fitted model respect the constraint:

``` r
sims <- simulate(fit, nsim = 100, output = "stats", seed = 77)
colSums(sims[, grepl("offset|nodeofactor", colnames(sims)), drop = FALSE])
```

     offset(nodeofactor.type.smoking) offset(nodeofactor.type.drinking) 
                                    0                                 0 

## Interpretation

For a person-to-behavior dyad, the conditional log-odds of adopting the
behavior are

$$
\text{logit}\, P(y_{ib} = 1 \mid y_{-ib}) =
\theta_{\text{edges}} + \theta_{b} + \theta_{\text{female},b}\,\mathbf{1}(i\ \text{female}) +
\theta_{\text{co}}\, y_{ib'},
$$

where $b$ is one behavior and $b'$ is the other. The `nodematch` term
never enters this expression because a person and a behavior never share
a `group`. The co-occurrence coefficient $\theta_{\text{co}}$ is the log
odds ratio of engaging in one behavior given the other.

## Model 2: peer exposure

The second model adds peer exposure: a person is more likely to smoke
(drink) the more of their friends smoke (drink). The exposure of person
$i$ to behavior $b$ is the number of $i$’s friends, excluding $i$, who
engage in $b$:

$$
e_{ib} = \sum_{j \neq i} y_{ij}\, y_{jb}.
$$

### Why model 2 is undirected

In an ERGM, a term enters the conditional log-odds of a tie through its
change statistic. We want the change statistic for the tie $i \to b$ to
be exactly $e_{ib}$. In a directed network this is impossible: the
pairwise effect of $j$’s behavior on $i$ would depend on $y_{ij}$, while
the effect of $i$’s behavior on $j$ would depend on $y_{ji}$, and a
single statistic $s(\mathbf{y})$ forces both to be equal. The closest
directed statistic, the number of friendship ties where both people do
$b$, has change statistic $\sum_j (y_{ij} + y_{ji})\, y_{jb}$, counting
both the friends $i$ nominates and those who nominate $i$, and counting
mutual friends twice.

In an undirected network, $y_{ij} = y_{ji}$, and the problem disappears.
Model 2 therefore treats friendship and behavior ties as undirected.
Ties have no direction, so we cannot forbid behaviors from “sending”
ties. Instead, we forbid the only tie that makes no sense, the one
between `smoking` and `drinking`.

### Which configuration captures exposure?

Exposure lives in the **triangle** $\{i, j, b\}$: $i$ and $j$ are
friends, and both do $b$. Summing over people gives the statistic

$$
s_b(\mathbf{y}) = \sum_{i < j} y_{ij}\, y_{ib}\, y_{jb},
$$

that is, the number of friendships in which both people engage in $b$.
Adding the tie $i - b$ closes one triangle for each friend of $i$ who
does $b$, so the change statistic is exactly $e_{ib}$.

A tempting alternative is to count two-paths that end in a behavior
($i - j - b$). That statistic equals $\sum_j y_{jb}\, \text{degree}_j$,
the popularity of people who do $b$. Adding the tie $i - b$ changes it
by $i$’s degree, whatever their friends do, so it measures whether
popular people adopt $b$, not exposure. The following check on the
(directed) network from model 1 shows how different the two counts are
for drinking:

``` r
friends <- adj[1:n_people, 1:n_people]

c(
  twopath_to_drinking = sum(drinks * colSums(friends)),
  exposure_drinking   = sum(drinks * (friends %*% drinks))
)
```

    twopath_to_drinking   exposure_drinking 
                    516                 186 

### Building the terms

`ergm` has no term that counts only the triangles containing a given
vertex, but we can get them by differencing. `F(~triangle, filter)`
counts triangles on the subnetwork that keeps only the dyads that
satisfy the filter. Filters can compare a dyad-level statistic with a
value: for a dyad, `nodefactor("type", levels = "drinking")` is the
number of its endpoints that are `drinking`, and
`nodecov("is_behavior")` is the number of its endpoints that are
behaviors.

- `F(~triangle, ~nodefactor("type", levels = "drinking") == 0)` drops
  every tie to `drinking`. Its triangles are the person-only triangles
  plus the smoking-exposure triangles (a triangle cannot contain both
  behaviors because the tie between them is forbidden).
- `F(~triangle, ~nodecov("is_behavior") == 0)` keeps only ties between
  people.

The difference, computed with `Sum()`, is the smoking exposure
statistic. The drinking statistic is built the same way.

The co-occurrence term also needs updating. In model 1 we counted
out-2-stars on the ties pointing to behaviors. In the undirected
network, the 2-stars on the person-behavior ties also include those
centered on a behavior (two people who smoke). We remove them by
subtracting the 2-stars on the network of smoking ties and on the
network of drinking ties, which leaves the number of people who do both.

The rest carries over: `nodematch("group")` still counts friendships
between people of the same gender, `nodefactor()` replaces
`nodeifactor()` for the baseline prevalences, and `nodemix()` on an
undirected network uses the symmetric mixing matrix, so we keep the same
`female`-by-behavior cells. The constraint is an offset on the
`drinking`-`smoking` cell of the `type` mixing matrix.

``` r
unet <- network.initialize(n, directed = FALSE)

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
```

             drinking person smoking
    drinking    FALSE  FALSE    TRUE
    person      FALSE  FALSE   FALSE
    smoking     FALSE  FALSE   FALSE

``` r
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
```

### Simulating and fitting

We simulate a network from model 2. With `edges = -4.6` and gender
homophily of 0.8, people have about five friends. The exposure
coefficients are 0.3, so each friend who drinks multiplies the odds of
drinking by about 1.35. Since exposure pushes prevalence up, the
behavior intercepts are lower than in model 1.

Exposure terms create a feedback loop: more adopters mean more exposure,
which means more adopters, and every shared behavior also makes
friendships more likely. With large exposure coefficients (or high
baseline prevalence) the model is degenerate, and simulations jump to
networks where most people smoke and drink. The values below sit safely
below that point.

``` r
true_coef2 <- c(
  edges                = -4.6,
  nodematch.gender     = 0.8,
  nodefactor.smoking   = 2.6,
  nodefactor.drinking  = 3.4,
  mix.drinking.female  = -0.6,
  mix.female.smoking   = -0.8,
  cooccurrence         = 1.2,
  exposure.smoking     = 0.3,
  exposure.drinking    = 0.3,
  offset.smoking.drink = -Inf
)

unet_sim <- simulate(
  update(model2, unet ~ .),
  coef    = unname(true_coef2),
  seed    = 1,
  control = control.simulate.formula(MCMC.burnin = 1e5)
)

summary(update(model2, unet_sim ~ .))
```

                                edges                   nodematch.group 
                                  919                               526 
              nodefactor.type.smoking          nodefactor.type.drinking 
                                   60                               102 
            mix.group.drinking.female          mix.group.female.smoking 
                                   43                                24 
                     Sum~cooccurrence              Sum~exposure.smoking 
                                   33                                45 
                Sum~exposure.drinking offset(mix.type.drinking.smoking) 
                                  109                                 0 

As a sanity check, the statistics match a direct computation from the
adjacency matrix, and the exposure statistic is the sum of the exposures
of the people who do each behavior:

``` r
adj2    <- as.matrix(unet_sim)
friends <- adj2[1:n_people, 1:n_people]
smokes2 <- adj2[1:n_people, n_people + 1]
drinks2 <- adj2[1:n_people, n_people + 2]

# Individual exposures: number of friends who smoke (drink)
exp_smoke <- as.vector(friends %*% smokes2)
exp_drink <- as.vector(friends %*% drinks2)

c(
  cooccurrence      = sum(smokes2 * drinks2),
  exposure.smoking  = sum(smokes2 * exp_smoke) / 2,
  exposure.drinking = sum(drinks2 * exp_drink) / 2
)
```

         cooccurrence  exposure.smoking exposure.drinking 
                   33                45               109 

(Each friendship between two smokers is counted once from each end,
hence the division by two.) Prevalence by number of friends who engage
in the behavior already shows the clustering:

``` r
data.frame(
  exposure     = 0:3,
  smoking_rate = sapply(0:3, \(k) mean(smokes2[pmin(exp_smoke, 3) == k])),
  drinking_rate = sapply(0:3, \(k) mean(drinks2[pmin(exp_drink, 3) == k]))
)
```

      exposure smoking_rate drinking_rate
    1        0    0.1182796     0.1886792
    2        1    0.1916667     0.3037975
    3        2    0.2500000     0.3956044
    4        3    0.3870968     0.4155844

Network size matters for estimation. With 100 people, a small simulation
study of this design failed to converge on several simulated networks,
with both Monte Carlo MLE and stochastic approximation: with few
smokers, the exposure statistics are small and sometimes extreme, and
the estimates drift into the degenerate region. With 300 people, both
methods converged on every simulated network and agreed closely, so we
use the default method.

``` r
fit2 <- fit_or_load(
  "fit2",
  ergm(
    update(model2, unet_sim ~ .),
    offset.coef = -Inf,
    control     = control.ergm(seed = 4421)
  )
)
```

``` r
ergm_table(fit2, custom.model.names = "Model 2")
```

|                    | Model 2             |
|:-------------------|:--------------------|
| Edges              | -4.61 (0.07) \*\*\* |
| Gender homophily   | 0.82 (0.08) \*\*\*  |
| Smoking            | 2.66 (0.34) \*\*\*  |
| Drinking           | 3.64 (0.29) \*\*\*  |
| Female × smoking   | -0.52 (0.28)        |
| Female × drinking  | -0.60 (0.24) \*     |
| Co-occurrence      | 0.95 (0.31) \*\*    |
| Exposure: smoking  | 0.36 (0.15) \*      |
| Exposure: drinking | 0.22 (0.11) \*      |
| AIC                | 8229.06             |
| BIC                | 8307.57             |
| Log Likelihood     | -4105.53            |

Standard errors in parentheses. \*\*\* p \< 0.001; \*\* p \< 0.01; \* p
\< 0.05.

``` r
est2 <- coef(fit2)
data.frame(
  true      = true_coef2,
  estimate  = round(est2, 2),
  se        = round(sqrt(diag(vcov(fit2))), 2),
  row.names = names(est2)
)
```

                                      true estimate   se
    edges                             -4.6    -4.61 0.07
    nodematch.group                    0.8     0.82 0.08
    nodefactor.type.smoking            2.6     2.66 0.34
    nodefactor.type.drinking           3.4     3.64 0.29
    mix.group.drinking.female         -0.6    -0.60 0.24
    mix.group.female.smoking          -0.8    -0.52 0.28
    Sum~cooccurrence                   1.2     0.95 0.31
    Sum~exposure.smoking               0.3     0.36 0.15
    Sum~exposure.drinking              0.3     0.22 0.11
    offset(mix.type.drinking.smoking) -Inf     -Inf 0.00

``` r
gof(fit2, GOF = ~ model)
```

    Goodness-of-fit for model statistics 

                              obs min   mean  max MC p-value
    edges                     919 828 915.40 1020       0.96
    nodematch.group           526 459 525.47  607       0.90
    nodefactor.type.smoking    60  40  59.82   85       1.00
    nodefactor.type.drinking  102  64 100.63  131       0.92
    mix.group.drinking.female  43  27  43.96   57       0.98
    mix.group.female.smoking   24  13  23.14   40       0.92
    Sum~cooccurrence           33  17  32.36   51       1.00
    Sum~exposure.smoking       45  18  45.36   85       0.94
    Sum~exposure.drinking     109  35 108.27  199       0.86

### Interpreting the exposure terms

For a person-behavior dyad, the conditional log-odds are

$$
\text{logit}\, P(y_{ib} = 1 \mid y_{-ib}) =
\theta_{\text{edges}} + \theta_{b} + \theta_{\text{female},b}\,\mathbf{1}(i\ \text{female}) +
\theta_{\text{co}}\, y_{ib'} +
\theta_{\text{exp},b}\, e_{ib},
$$

where $e_{ib}$ is the number of $i$’s friends who do $b$. Each
additional friend who does $b$ multiplies the odds that $i$ does $b$ by
$\exp(\theta_{\text{exp},b})$.

The same statistic enters the friendship part of the model. For a
person-person dyad, the change statistic of $s_b$ is $y_{ib}\, y_{jb}$,
so $\theta_{\text{exp},b}$ also raises the odds of a friendship between
two people who both do $b$. In a single cross-section, peer influence
(behavior follows friends) and selection (friends chosen by behavior)
produce the same configuration, so $\theta_{\text{exp},b}$ measures how
strongly behavior clusters in the network, not which of the two
processes causes it. Separating them requires longitudinal data, for
example, with temporal ERGMs or stochastic actor-oriented models.

## Model 3: controlling for behavior mismatch

In model 2, the friendship part of the model compares friendships where
both people do $b$ against all other friendships, so friendships where
neither does $b$ and friendships where only one does $b$ share the same
baseline. If people who do $b$ and people who don’t avoid each other,
model 2 can only show this through the exposure term. Model 3 adds one
**non-match** term per behavior, which counts the friendships between
people who differ on $b$:

$$
m_b(\mathbf{y}) = \sum_{i < j} y_{ij}\, \lvert y_{ib} - y_{jb} \rvert.
$$

Together with the exposure term, this gives each friendship a log-odds
shift by behavior: 0 if neither friend does $b$, $\theta_{\text{nm},b}$
if exactly one does, and $\theta_{\text{exp},b}$ if both do. This works
like `nodemix()` on a behavior attribute, except that the behavior is a
tie that the model also explains.

### Building the term

The non-match count is the two-path statistic we set aside when building
model 2, minus twice the exposure statistic. A two-path $i - j - b$ with
$i$ and $j$ friends counts the friendship once if only $j$ does $b$ and
twice if both do, so

$$
m_b(\mathbf{y}) = \underbrace{\sum_{i \neq j} y_{ij}\, y_{jb}}_{\text{two-paths } i - j - b} -\ 2\, s_b(\mathbf{y}).
$$

To count the two-paths, we use 2-stars. On the network without the
`drinking` ties, `kstar(2)` counts three kinds of 2-stars:

- centered on a person with two friends (2-stars among people only),
- centered on a person, with one friend and the `smoking` tie (the
  two-paths we want), and
- centered on `smoking`, with two smokers (2-stars on the `smoking` ties
  only).

Subtracting the first and third kinds leaves the two-paths. The triangle
terms are the same as in model 2.

``` r
model3 <- update(
  model2,
  ~ . +
    Sum(
      list(
        ~F(~kstar(2), ~nodefactor("type", levels = "drinking") == 0),
        -1 ~ F(~kstar(2), ~nodecov("is_behavior") == 0),
        -1 ~ F(~kstar(2), ~nodefactor("type", levels = "smoking") == 1),
        -2 ~ F(~triangle, ~nodefactor("type", levels = "drinking") == 0),
        2 ~ F(~triangle, ~nodecov("is_behavior") == 0)
      ),
      "nonmatch.smoking"
    ) +
    Sum(
      list(
        ~F(~kstar(2), ~nodefactor("type", levels = "smoking") == 0),
        -1 ~ F(~kstar(2), ~nodecov("is_behavior") == 0),
        -1 ~ F(~kstar(2), ~nodefactor("type", levels = "drinking") == 1),
        -2 ~ F(~triangle, ~nodefactor("type", levels = "smoking") == 0),
        2 ~ F(~triangle, ~nodecov("is_behavior") == 0)
      ),
      "nonmatch.drinking"
    )
)
```

### What the non-match term does to adoption

For the tie $i - b$, the change statistic of $m_b$ is
$d_i - 2\, e_{ib}$, where $d_i$ is the number of friends of $i$:
adopting $b$ turns every friend who doesn’t do $b$ into a mismatch and
every friend who does into a match. The conditional log-odds of adoption
become

$$
\text{logit}\, P(y_{ib} = 1 \mid y_{-ib}) =
\theta_{\text{edges}} + \theta_{b} + \theta_{\text{female},b}\,\mathbf{1}(i\ \text{female}) +
\theta_{\text{co}}\, y_{ib'} +
\theta_{\text{nm},b}\, (d_i - e_{ib}) +
(\theta_{\text{exp},b} - \theta_{\text{nm},b})\, e_{ib}.
$$

Each friend who doesn’t do $b$ adds $\theta_{\text{nm},b}$, and each
friend who does adds $\theta_{\text{exp},b} - \theta_{\text{nm},b}$.
With a negative $\theta_{\text{nm},b}$, a friend who does $b$ pulls $i$
toward $b$ more strongly than in model 2, and a friend who doesn’t pulls
$i$ away from it.

### Simulating and fitting

The non-match terms make the feedback loop stronger: with
$\theta_{\text{exp},b} = 0.2$ and $\theta_{\text{nm},b} = -0.2$, each
friend who does $b$ adds 0.4 to the log-odds of adoption. Each friend
who doesn’t subtracts 0.2, and with about five friends per person, we
raise the behavior intercepts to compensate.

``` r
true_coef3 <- c(
  edges                = -4.6,
  nodematch.gender     = 0.8,
  nodefactor.smoking   = 3.4,
  nodefactor.drinking  = 3.9,
  mix.drinking.female  = -0.6,
  mix.female.smoking   = -0.8,
  cooccurrence         = 1.2,
  exposure.smoking     = 0.2,
  exposure.drinking    = 0.2,
  nonmatch.smoking     = -0.2,
  nonmatch.drinking    = -0.2,
  offset.smoking.drink = -Inf
)

unet_sim3 <- simulate(
  update(model3, unet ~ .),
  coef    = unname(true_coef3),
  seed    = 1,
  control = control.simulate.formula(MCMC.burnin = 1e5)
)

summary(update(model3, unet_sim3 ~ .))
```

                                edges                   nodematch.group 
                                  841                               450 
              nodefactor.type.smoking          nodefactor.type.drinking 
                                   86                               104 
            mix.group.drinking.female          mix.group.female.smoking 
                                   42                                27 
                     Sum~cooccurrence              Sum~exposure.smoking 
                                   51                                84 
                Sum~exposure.drinking              Sum~nonmatch.smoking 
                                  117                               226 
                Sum~nonmatch.drinking offset(mix.type.drinking.smoking) 
                                  247                                 0 

The non-match statistics match a direct count from the adjacency matrix:

``` r
adj3    <- as.matrix(unet_sim3)
friends <- adj3[1:n_people, 1:n_people]
smokes3 <- adj3[1:n_people, n_people + 1]
drinks3 <- adj3[1:n_people, n_people + 2]

c(
  prevalence.smoking  = mean(smokes3),
  prevalence.drinking = mean(drinks3),
  nonmatch.smoking    = sum(friends * outer(smokes3, smokes3, "!=")) / 2,
  nonmatch.drinking   = sum(friends * outer(drinks3, drinks3, "!=")) / 2
)
```

     prevalence.smoking prevalence.drinking    nonmatch.smoking   nonmatch.drinking 
              0.2866667           0.3466667         226.0000000         247.0000000 

Starting from the maximum pseudo-likelihood estimate, Monte Carlo MLE
stepped into the degenerate region and stopped, with simulated networks
more than 20 times denser than the observed one. Stochastic
approximation does not depend as much on the starting values and
converges in seconds, so we use it here. In a small check on simulated
networks from this model, Monte Carlo MLE started from the stochastic
approximation estimates converged to almost the same values.

``` r
fit3 <- fit_or_load(
  "fit3",
  ergm(
    update(model3, unet_sim3 ~ .),
    offset.coef = -Inf,
    control     = control.ergm(
      seed        = 4421,
      main.method = "Stochastic-Approximation"
    )
  )
)
```

``` r
ergm_table(fit3, custom.model.names = "Model 3")
```

|                     | Model 3             |
|:--------------------|:--------------------|
| Edges               | -4.64 (0.09) \*\*\* |
| Gender homophily    | 0.77 (0.09) \*\*\*  |
| Smoking             | 3.46 (0.39) \*\*\*  |
| Drinking            | 3.32 (0.33) \*\*\*  |
| Female × smoking    | -0.90 (0.33) \*\*   |
| Female × drinking   | -0.35 (0.26)        |
| Co-occurrence       | 1.25 (0.30) \*\*\*  |
| Exposure: smoking   | 0.28 (0.13) \*      |
| Exposure: drinking  | 0.33 (0.12) \*\*    |
| Non-match: smoking  | -0.13 (0.09)        |
| Non-match: drinking | -0.15 (0.09)        |
| AIC                 | 7381.68             |
| BIC                 | 7477.65             |
| Log Likelihood      | -3679.84            |

Standard errors in parentheses. \*\*\* p \< 0.001; \*\* p \< 0.01; \* p
\< 0.05.

``` r
# Stochastic approximation stores the offset as a large negative number
est3 <- coef(fit3)
est3[fit3$offset] <- -Inf

data.frame(
  true      = true_coef3,
  estimate  = round(est3, 2),
  se        = round(sqrt(diag(vcov(fit3))), 2),
  row.names = names(est3)
)
```

                                      true estimate   se
    edges                             -4.6    -4.64 0.09
    nodematch.group                    0.8     0.77 0.09
    nodefactor.type.smoking            3.4     3.46 0.39
    nodefactor.type.drinking           3.9     3.32 0.33
    mix.group.drinking.female         -0.6    -0.35 0.26
    mix.group.female.smoking          -0.8    -0.90 0.33
    Sum~cooccurrence                   1.2     1.25 0.30
    Sum~exposure.smoking               0.2     0.28 0.13
    Sum~exposure.drinking              0.2     0.33 0.12
    Sum~nonmatch.smoking              -0.2    -0.13 0.09
    Sum~nonmatch.drinking             -0.2    -0.15 0.09
    offset(mix.type.drinking.smoking) -Inf     -Inf 0.00

``` r
gof(fit3, GOF = ~ model)
```

    Goodness-of-fit for model statistics 

                              obs min   mean max MC p-value
    edges                     841 718 822.64 909       0.66
    nodematch.group           450 378 446.74 508       0.86
    nodefactor.type.smoking    86  51  83.03 125       0.84
    nodefactor.type.drinking  104  58  92.15 114       0.52
    mix.group.drinking.female  42  18  37.13  55       0.62
    mix.group.female.smoking   27  15  27.59  54       1.00
    Sum~cooccurrence           51  23  46.19  72       0.62
    Sum~exposure.smoking       84  27  74.51 151       0.68
    Sum~exposure.drinking     117  28  92.79 146       0.48
    Sum~nonmatch.smoking      226 148 220.28 276       0.88
    Sum~nonmatch.drinking     247 165 231.77 302       0.58

## Comparing the three models

``` r
ergm_table(
  list(fit, fit2, fit3),
  custom.model.names = c("Model 1", "Model 2", "Model 3")
)
```

|  | Model 1 | Model 2 | Model 3 |
|:---|:---|:---|:---|
| Edges | -4.56 (0.05) \*\*\* | -4.61 (0.07) \*\*\* | -4.64 (0.09) \*\*\* |
| Gender homophily | 0.79 (0.06) \*\*\* | 0.82 (0.08) \*\*\* | 0.77 (0.09) \*\*\* |
| Smoking | 2.31 (0.31) \*\*\* | 2.66 (0.34) \*\*\* | 3.46 (0.39) \*\*\* |
| Drinking | 4.10 (0.20) \*\*\* | 3.64 (0.29) \*\*\* | 3.32 (0.33) \*\*\* |
| Female × smoking | -0.08 (0.33) | -0.52 (0.28) | -0.90 (0.33) \*\* |
| Female × drinking | -0.64 (0.24) \*\* | -0.60 (0.24) \* | -0.35 (0.26) |
| Co-occurrence | 1.19 (0.34) \*\*\* | 0.95 (0.31) \*\* | 1.25 (0.30) \*\*\* |
| Exposure: smoking |  | 0.36 (0.15) \* | 0.28 (0.13) \* |
| Exposure: drinking |  | 0.22 (0.11) \* | 0.33 (0.12) \*\* |
| Non-match: smoking |  |  | -0.13 (0.09) |
| Non-match: drinking |  |  | -0.15 (0.09) |
| AIC | 15510.66 | 8229.06 | 7381.68 |
| BIC | 15576.58 | 8307.57 | 7477.65 |
| Log Likelihood | -7748.33 | -4105.53 | -3679.84 |

Standard errors in parentheses. \*\*\* p \< 0.001; \*\* p \< 0.01; \* p
\< 0.05.

Each model was fitted on its own simulated network, so the table shows
how the estimates of the shared terms change across specifications; AIC,
BIC, and the log-likelihood cannot be compared across columns.

## Other extensions

The offsets could be replaced with `constraints = ~fixallbut(...)`,
which avoids proposing forbidden ties altogether.
