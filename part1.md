# Behaviors as nodes: a constrained ERGM for smoking and drinking
George G. Vega Yon
2026-12-03

## Idea

Exponential Random Graph Models (ERGMs) are usually fitted on networks
where every vertex is the same kind of thing. Here we extend a social
network of people with two extra vertices that represent **behaviors**:
smoking and drinking. A tie from person $i$ to the vertex `smoking`
means that $i$ smokes.

A single ERGM then can jointly model (a) the friendship network and (b)
who engages in each behavior. To make it work, we need to restrict the
support of the model so that:

- Behaviors cannot send ties, neither to people nor to each other.
- People can send ties to people (friendship) and to behaviors
  (adoption).

$$
\text{P}_{\mathcal{Y}}\left(\boldsymbol{Y}= \boldsymbol{y}_{};\boldsymbol{\theta}_{}\right) = \text{P}_{\mathcal{Y}}\left(\boldsymbol{Y}= \left\lbrace\boldsymbol{y}_{}{}^{\text{g}}, \boldsymbol{y}_{}{}^{\text{b}}\right\rbrace;\boldsymbol{\theta}_{}\right) = \frac{\text{exp}\left\lbrace {\boldsymbol{\theta}_{}}^{\boldsymbol{t}}s_{}\left(\boldsymbol{y}_{}\right)\right\rbrace}{\eta_{\mathcal{Y}}\left(\boldsymbol{\theta}_{}\right)},
$$

where
$\boldsymbol{Y}\equiv \lbrace\boldsymbol{Y}{}^{\text{g}}, \boldsymbol{Y}{}^{\text{b}}\rbrace$,
$\boldsymbol{Y}{}^{\text{g}}$ stands for the network and
$\boldsymbol{Y}{}^{\text{b}}$ for the behaviors, $s_{}\left(\right)$ is
the vector of statistics, and $\boldsymbol{\theta}_{}$ is the vector of
coefficients. The support of the model is the set of all networks
$\boldsymbol{y}_{}$ that satisfy the restrictions above. We impose the
restrictions with offset terms whose coefficient is `-Inf`, which forces
the MCMC sampling process to reject configurations where a behavior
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

net <- network.initialize(n_tot, directed = TRUE)

net %v% "type"         <- c(rep("person", n_people), "smoking", "drinking")
net %v% "group"        <- c(gender, "smoking", "drinking")
net %v% "is_behavior"  <- c(rep(0, n_people), 1, 1)
net %v% "vertex.names" <- c(paste0("p", 1:n_people), "smoking", "drinking")

table(net %v% "group")
```

    drinking   female     male  smoking 
           1      164      136        1 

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

The figure below shows the term on a toy network with three people, A,
B, and C, whose friendships form the cycle A → B → C → A. A and C smoke
and drink; B only drinks. (a) The filter `nodeicov("is_behavior")` keeps
the ties that point to a behavior, so the friendships drop. (b)
`ostar(2)` counts the 2-stars made of two ties sent by the same vertex.
Only people send ties, so each one is a person who does both behaviors:
A and C. Two people who drink form a 2-star centered on `drinking`, but
it is an in-2-star, so `ostar(2)` ignores it. In the undirected network
of [part 2](part2.md#building-the-terms), ties have no direction, so
those 2-stars have to be subtracted.

![Co-occurrence on the toy network: out-2-stars on the ties pointing to
a behavior.](figures/cooccurrence-directed.svg)

### Constraint

`offset(nodeofactor("type", levels = c("smoking", "drinking")))` counts
ties sent by each behavior vertex. Fixing both coefficients at `-Inf`
rules them out.[^1]

``` r
model <- ~ edges + nodematch("group") +
  nodeifactor("type", levels = c("smoking", "drinking")) +
  nodemix("group", levels2 = mix_cells) +
  F(~ostar(2), ~nodeicov("is_behavior")) +
  offset(nodeofactor("type", levels = c("smoking", "drinking")))
```

## Simulating data

We choose parameters that give a sparse friendship network with gender
homophily, a smoking prevalence with lower rates among females, and a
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

To avoid overcrowding the figure, we dropped the two behavior vertices
and show each person’s behaviors through the shape of their vertex. The
`vertex.sides` and `vertex.rot` arguments of `plot.network()` draw each
vertex as a regular polygon with the given number of sides, rotated by
the given angle in degrees.

<details class="code-fold">
<summary>Code</summary>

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

</details>

![](part1_files/figure-commonmark/plot-1.png)

## Fitting the model

We fit the model on the simulated network, fixing the offsets at `-Inf`.
The `fit_or_load()` function saves the fitted model to
`results/fit1.rds` so we can load it later without refitting (to save
time).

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

|                                   | true | estimate |   se |
|:----------------------------------|-----:|---------:|-----:|
| edges                             | -4.6 |    -4.56 | 0.05 |
| nodematch.group                   |  0.8 |     0.79 | 0.06 |
| nodeifactor.type.smoking          |  2.7 |     2.31 | 0.31 |
| nodeifactor.type.drinking         |  4.1 |     4.10 | 0.20 |
| mix.group.female.drinking         | -0.6 |    -0.64 | 0.24 |
| mix.group.female.smoking          | -0.8 |    -0.08 | 0.33 |
| F(nodeicov(“is_behavior”))~ostar2 |  1.2 |     1.19 | 0.34 |
| offset(nodeofactor.type.smoking)  | -Inf |     -Inf | 0.00 |
| offset(nodeofactor.type.drinking) | -Inf |     -Inf | 0.00 |

Comparison of true and estimated coefficients

Overall, the model does an OK job recovering the true coefficients. The
gender-based prevalence effects are hard to estimate because the number
of females who smoke or drink is small (22 and 27, respectively).
Nonetheless, the co-occurrence effect is strong enough to be detected.
All values are close to the true values with this small network.

## Diagnostics

``` r
mcmc.diagnostics(fit, which = "plots")
```

![](part1_files/figure-commonmark/mcmc-diagnostics-1.png)

![](part1_files/figure-commonmark/mcmc-diagnostics-2.png)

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

## What’s next

The model above treats each behavior as an individual trait: it accounts
for gender and for the other behavior, but not for what a person’s
friends do. Two companion documents extend it:

- [Model 2: peer exposure](part2.md) adds terms for the number of
  friends who engage in each behavior. This requires an undirected
  network.
- [Model 3: behavioral homophily](part3.md) adds terms for friendships
  between people who differ on a behavior, and compares the three
  models.

[^1]: Alternatively, we could use the `fixallbut()` constraint operator
    to forbid all ties sent by behaviors. Haven’t tried it yet.
