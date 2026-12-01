# Behaviors as nodes, part 2: peer exposure
George G. Vega Yon
2026-12-01

<div class="hidden">

``` math
\newcommand{\GRAPH}{\mathcal{Y}}
\newcommand{\Graph}{\boldsymbol{Y}}
\newcommand{\graph}[1][]{\boldsymbol{y}_{#1}}
\newcommand{\par}[1][]{\boldsymbol{\theta}_{#1}}
\newcommand{\Pr}[2][\GRAPH]{\text{P}_{#1}\left(#2\right)}
\newcommand{\Prcond}[3][\GRAPH]{\Pr[#1]{#2 \mid #3}}
\newcommand{\normconst}[2][\GRAPH]{\eta_{#1}\left(#2\right)}

\newcommand{\s}[2][]{s_{#1}\left(#2\right)}

\renewcommand{\exp}[1]{\text{exp}\left\{#1\right\}}
\newcommand{\t}[1]{{#1}^\boldsymbol{t}}

\newcommand{\Yg}[1][]{\Graph{#1}^{\text{g}}}
\newcommand{\Yb}[1][]{\Graph{#1}^{\text{b}}}
\newcommand{\yg}[1][]{\graph{#1}^{\text{g}}}
\newcommand{\yb}[1][]{\graph{#1}^{\text{b}}}
```

</div>

## Idea

This document extends the model in [part 1](part1.md), where we added
two vertices, `smoking` and `drinking`, to a network of 300 people and
jointly modeled friendship and behavior with a constrained ERGM. Part 1
describes the setup, the vertex attributes (`type`, `group`, and
`is_behavior`), and the terms we reuse here; the helper code is in
`helper.R`.

Model 1 treats each behavior as an individual trait. Model 2 adds **peer
exposure**: a person is more likely to smoke (drink) the more of their
friends smoke (drink). The exposure of person $i$ to behavior $b$ is the
number of $i$’s friends who engage in $b$:

$$
e_{ib} = \sum_{j \neq i} y_{ij}\, y_{jb}.
$$

### Why the network is undirected

A term enters the conditional log-odds of a tie through its change
statistic, so we want the change statistic of the tie $i \to b$ to be
exactly $e_{ib}$. In a directed network, this is impossible: the effect
of $j$’s behavior on $i$ would depend on $y_{ij}$, the effect of $i$’s
behavior on $j$ would depend on $y_{ji}$, and a single statistic
$\s{\graph}$ forces both effects to be equal. The closest directed
statistic, the number of friendship ties where both people do $b$, has
change statistic $\sum_j (y_{ij} + y_{ji})\, y_{jb}$: it counts the
friends $i$ nominates as well as those who nominate $i$, and it counts
mutual friends twice.

In an undirected network, $y_{ij} = y_{ji}$, and the problem disappears,
so model 2 treats friendship and behavior ties as undirected. Since ties
have no direction, we can no longer forbid behaviors from “sending”
ties. Instead, the support of the model excludes the only tie that makes
no sense: the one between `smoking` and `drinking`.

### Which configuration captures exposure?

Exposure lives in the **triangle** $\{i, j, b\}$: $i$ and $j$ are
friends, and both do $b$. Summing over people gives the statistic

$$
s_b(\graph) = \sum_{i < j} y_{ij}\, y_{ib}\, y_{jb},
$$

that is, the number of friendships in which both people engage in $b$.
Adding the tie $i - b$ closes one triangle for each friend of $i$ who
does $b$, so the change statistic is exactly $e_{ib}$.

A tempting alternative is to count two-paths that end in a behavior
($i - j - b$). That statistic equals $\sum_j y_{jb}\, \text{degree}_j$,
the popularity of the people who do $b$. Adding the tie $i - b$ changes
it by $i$’s degree, whatever $i$’s friends do, so it measures whether
popular people adopt $b$, not exposure. We compare both counts on the
simulated network [below](#simulating-data).

## Building the terms

`ergm` has no term that counts only the triangles that contain a given
vertex, but we can get them by differencing. `F(~triangle, filter)`
counts the triangles on the subnetwork that keeps only the dyads that
satisfy the filter. A filter can compare a dyad-level statistic with a
value: for a dyad, `nodefactor("type", levels = "drinking")` is the
number of its endpoints that are `drinking`, and
`nodecov("is_behavior")` is the number of its endpoints that are
behaviors.

- `F(~triangle, ~nodefactor("type", levels = "drinking") == 0)` drops
  every tie to `drinking`. Its triangles are the person-only triangles
  plus the smoking-exposure triangles (no triangle contains both
  behaviors, because the tie between them is forbidden).
- `F(~triangle, ~nodecov("is_behavior") == 0)` keeps only the ties
  between people.

The difference, computed with `Sum()`, is the smoking exposure
statistic. The drinking statistic is built the same way.

The co-occurrence term also changes. In model 1, we counted out-2-stars
on the ties pointing to behaviors. In the undirected network, the
2-stars on the person-behavior ties also include those centered on a
behavior (two people who smoke). We remove them by subtracting the
2-stars on the network of smoking ties and on the network of drinking
ties, which leaves the number of people who do both.

The other terms carry over: `nodematch("group")` still counts
friendships between people of the same gender, `nodefactor()` replaces
`nodeifactor()` for the baseline prevalences, and `nodemix()` on an
undirected network uses the symmetric mixing matrix, so we keep the same
`female`-by-behavior cells from part 1. The constraint is an offset on
the `drinking`-`smoking` cell of the `type` mixing matrix.

``` r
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

## Simulating data

With `edges = -4.6` and gender homophily of 0.8, people have about five
friends. We set both exposure coefficients to 0.3, so each friend who
drinks multiplies the odds of drinking by about 1.35. Since exposure
pushes prevalence up, the behavior intercepts are lower than in model 1.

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
adjacency matrix. Each friendship between two people who do $b$ is
counted once from each end, so the sum of the individual exposures of
the people who do $b$ is twice the exposure statistic. The last two
entries show how different the two-path count from the previous section
is from that sum for drinking:

<details class="code-fold">
<summary>Code</summary>

``` r
adj2    <- as.matrix(unet_sim)
friends <- adj2[1:n_people, 1:n_people]
smokes2 <- adj2[1:n_people, n_people + 1]
drinks2 <- adj2[1:n_people, n_people + 2]

# Individual exposures: number of friends who smoke (drink)
exp_smoke <- as.vector(friends %*% smokes2)
exp_drink <- as.vector(friends %*% drinks2)

c(
  cooccurrence          = sum(smokes2 * drinks2),
  exposure.smoking      = sum(smokes2 * exp_smoke) / 2,
  exposure.drinking     = sum(drinks2 * exp_drink) / 2,
  twopath.drinking      = sum(drinks2 * rowSums(friends)),
  sum.exposure.drinking = sum(drinks2 * exp_drink)
)
```

</details>

             cooccurrence      exposure.smoking     exposure.drinking 
                       33                    45                   109 
         twopath.drinking sum.exposure.drinking 
                      549                   218 

The prevalence by number of friends who engage in the behavior already
shows the clustering:

| exposure | smoking_rate | drinking_rate |
|:---------|-------------:|--------------:|
| 0        |         0.12 |          0.19 |
| 1        |         0.19 |          0.30 |
| 2        |         0.25 |          0.40 |
| 3+       |         0.39 |          0.42 |

Prevalence by number of friends who engage in the behavior

## Fitting the model

Network size matters for estimation. With 100 people, a small simulation
study of this design failed to converge on several simulated networks,
with both Monte Carlo MLE and stochastic approximation: with few
smokers, the exposure statistics are small and sometimes extreme, and
the estimates drift into the degenerate region. With 300 people, both
methods converged on every simulated network and agreed closely, so we
use the default method. As in part 1, `fit_or_load()` caches the fit in
`results/fit2.rds`.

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

|                                   | true | estimate |   se |
|:----------------------------------|-----:|---------:|-----:|
| edges                             | -4.6 |    -4.61 | 0.07 |
| nodematch.group                   |  0.8 |     0.82 | 0.08 |
| nodefactor.type.smoking           |  2.6 |     2.66 | 0.34 |
| nodefactor.type.drinking          |  3.4 |     3.64 | 0.29 |
| mix.group.drinking.female         | -0.6 |    -0.60 | 0.24 |
| mix.group.female.smoking          | -0.8 |    -0.52 | 0.28 |
| Sum~cooccurrence                  |  1.2 |     0.95 | 0.31 |
| Sum~exposure.smoking              |  0.3 |     0.36 | 0.15 |
| Sum~exposure.drinking             |  0.3 |     0.22 | 0.11 |
| offset(mix.type.drinking.smoking) | -Inf |     -Inf | 0.00 |

Comparison of true and estimated coefficients

## Diagnostics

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

## Interpretation

For a person-behavior dyad, the conditional log-odds of [part
1](part1.md#interpretation) gain an exposure term:

$$
\text{logit}\, P(y_{ib} = 1 \mid y_{-ib}) =
\theta_{\text{edges}} + \theta_{b} + \theta_{\text{female},b}\,\mathbf{1}(i\ \text{female}) +
\theta_{\text{co}}\, y_{ib'} +
\theta_{\text{exp},b}\, e_{ib},
$$

where $e_{ib}$ is the number of $i$’s friends who do $b$. Each
additional friend who does $b$ multiplies the odds that $i$ does $b$ by
$\exp{\theta_{\text{exp},b}}$.

The same statistic enters the friendship part of the model. For a
person-person dyad, the change statistic of $s_b$ is $y_{ib}\, y_{jb}$,
so $\theta_{\text{exp},b}$ also raises the odds of a friendship between
two people who both do $b$. In a single cross-section, peer influence
(behavior follows friends) and selection (friends chosen by behavior)
produce the same configuration, so $\theta_{\text{exp},b}$ measures how
strongly behavior clusters in the network, not which of the two
processes causes it. Separating them requires longitudinal data, for
example, with temporal ERGMs or stochastic actor-oriented models.

## What’s next

Model 2 compares friendships in which both people do $b$ against all
other friendships. [Part 3](part3.md) separates friendships in which
only one person does $b$ from those in which neither does.
