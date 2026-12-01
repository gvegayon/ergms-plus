# Behaviors as nodes, part 4: validation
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

This document validates model 1 from [part 1](part1.md) by fitting it
again as two separate ERGMs: one for the friendship network and one for
the behaviors. If the joint model is right, both approaches give the
same estimates.

The reason is that model 1 has no term that links friendship ties with
behavior ties. Each statistic is either a sum of a friendship part and a
behavior part (`edges`) or depends on only one of the two (`nodematch`
counts only friendships, while `nodeifactor`, `nodemix`, and
co-occurrence count only behavior ties). The support also splits:
friendships and behavior ties can each take any value, and every tie
sent by a behavior is fixed at zero. So the normalizing constant
factors, and so does the model:

$$
\Pr{\Graph = \graph;\par} = \Pr[\GRAPH^{\text{g}}]{\Yg = \yg; \par^{\text{g}}} \times \Pr[\GRAPH^{\text{b}}]{\Yb = \yb; \par^{\text{b}}},
$$

where $\par^{\text{g}}$ holds the edges and gender homophily
coefficients and $\par^{\text{b}}$ holds the behavior coefficients.

There is one catch: `edges` appears in both factors. In the behavior
model, every tie goes to either `smoking` or `drinking`, so `edges` is
collinear with the two behavior intercepts. We drop `edges` from the
behavior model and estimate one intercept per behavior,
$\phi_b = \theta_{\text{edges}} + \theta_b$. Then we recover the part 1
coefficient as $\theta_b = \phi_b - \theta_{\text{edges}}$, with
$\theta_{\text{edges}}$ taken from the friendship model.

We reuse the network simulated in part 1 and load its fit from
`results/fit1.rds`.

``` r
fit <- fit_or_load("fit1")
```

## Friendship model

The friendship network is the subgraph of the 300 people. Its model has
only `edges` and gender homophily, so it is dyad-independent, and the
pseudo-likelihood estimate is the exact MLE.

``` r
friendship <- get.inducedSubgraph(net_sim, 1:n_people)

fit_g <- ergm(friendship ~ edges + nodematch("group"))
```

## Behavior model

Behavior ties only go from people to behaviors, so we store them in a
bipartite network: the 300 people are the first mode, and `smoking` and
`drinking` are the second. The terms of model 1 translate as follows:

| Part 1 (directed network) | Behavior model (bipartite network) |
|:---|:---|
| `edges` + `nodeifactor("type", ...)` | `b2factor("type", levels = TRUE)`: one intercept per behavior |
| `nodemix("group", levels2 = mix_cells)` | `nodemix("group", levels2 = bmix_cells)`: the female row of the gender $\times$ behavior mixing matrix |
| `F(~ostar(2), ~nodeicov("is_behavior"))` | `b1star(2)`: people who do both |
| `offset(nodeofactor("type", ...))` | Not needed: a bipartite network has no ties from behaviors |

``` r
adj    <- as.matrix(net_sim)
behav  <- which(adj[1:n_people, n_people + 1:2] == 1, arr.ind = TRUE)

bnet <- network.initialize(n_tot, bipartite = n_people, directed = FALSE)

bnet %v% "type"  <- net %v% "type"
bnet %v% "group" <- net %v% "group"
add.edges(bnet, behav[, 1], n_people + behav[, 2])

# In a bipartite network, the mixing matrix crosses the first mode (rows)
# with the second mode (columns)
bmix_cells <- matrix(
  c(TRUE, FALSE, TRUE, FALSE),
  nrow     = 2,
  dimnames = list(c("female", "male"), c("drinking", "smoking"))
)
bmix_cells
```

           drinking smoking
    female     TRUE    TRUE
    male      FALSE   FALSE

The co-occurrence term makes the model dyad-dependent, so we fit it with
MCMC and cache the fit in `results/fit4-behavior.rds`.

``` r
fit_b <- fit_or_load(
  "fit4-behavior",
  ergm(
    bnet ~ b2factor("type", levels = TRUE) +
      nodemix("group", levels2 = bmix_cells) +
      b1star(2),
    control = control.ergm(seed = 8812)
  )
)
```

## Comparison

The table puts the estimates on the scale of part 1, subtracting the
friendship `edges` coefficient from each behavior intercept.

| term              |  part1 | se_part1 | separate |
|:------------------|-------:|---------:|---------:|
| Edges             | -4.558 |    0.047 |   -4.560 |
| Gender homophily  |  0.791 |    0.057 |    0.792 |
| Smoking           |  2.315 |    0.309 |    2.316 |
| Drinking          |  4.097 |    0.195 |    4.105 |
| Female × drinking | -0.641 |    0.245 |   -0.631 |
| Female × smoking  | -0.080 |    0.335 |   -0.071 |
| Co-occurrence     |  1.194 |    0.340 |    1.165 |

Model 1 estimated jointly (part 1) and as two separate ERGMs.

The two sets of estimates differ by a few hundredths at most, which is
Monte Carlo error from the MCMC fits and far less than the standard
errors. Fitting model 1 jointly or as two separate models gives the same
answer, which confirms that the constrained ERGM in part 1 does what we
intended: the offsets only remove the impossible ties, and the joint
model adds nothing beyond its two parts. That changes in [part
2](part2.md), where the exposure terms link friendship and behavior, and
the model no longer splits.
