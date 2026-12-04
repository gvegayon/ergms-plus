# Behaviors as nodes, part 3: behavioral homophily
George G. Vega Yon
2026-12-03

## Idea

This document extends model 2 from [part 2](part2.md), an undirected
ERGM in which smoking and drinking are vertices, and exposure terms
count the friendships where both people engage in a behavior. See [part
1](part1.md) for the setup and part 2 for the exposure terms; model 3
reuses both from `helper.R`.

In model 2, the friendship part of the model compares friendships where
both people do $b$ against all other friendships, so friendships where
neither does $b$ and friendships where only one does $b$ share the same
baseline. If people who do $b$ and people who don’t avoid each other
(**behavioral homophily**), model 2 can only show it through the
exposure term. Model 3 adds one **non-match** term per behavior, which
counts the friendships between people who differ on $b$:

$$
m_b(\boldsymbol{y}_{}) = \sum_{i < j} y_{ij}\, \lvert y_{ib} - y_{jb} \rvert.
$$

Together with the exposure term, this gives each friendship a log-odds
shift by behavior: 0 if neither friend does $b$, $\theta_{\text{nm},b}$
if exactly one does, and $\theta_{\text{exp},b}$ if both do. This is the
usual way to measure homophily on an attribute, as with `nodemix()`,
except that here the attribute is a tie that the model also explains. A
negative $\theta_{\text{nm},b}$ means behavioral homophily: friendships
between people who differ on $b$ are less likely. A positive one would
mean heterophily.

Like the exposure term, the non-match term is symmetric: it enters both
the friendship ties and the behavior ties. The homophily reading above
is the friendship side; the [next
section](#what-the-non-match-term-does-to-adoption) shows the behavior
side, where friends who don’t do $b$ pull a person away from it. So, as
with exposure, $\theta_{\text{nm},b}$ describes how behavior and
friendship line up in the network, not whether selection or influence
produces it (see the [interpretation in part
2](part2.md#interpretation)).

## Building the term

The non-match count is the number of two-paths $i - j - b$, with $i$ and
$j$ friends, minus twice the [exposure
statistic](part2.md#the-exposure-statistic) $s_b(\boldsymbol{y}_{})$. A
friendship forms one two-path ending in $b$ if only one of the two
friends does $b$, and two if both do, so

$$
m_b(\boldsymbol{y}_{}) = \underbrace{\sum_{i \neq j} y_{ij}\, y_{jb}}_{\text{two-paths } i - j - b} -\ 2\, s_b(\boldsymbol{y}_{}).
$$

We count the two-paths with 2-stars. On the network without the
`drinking` ties, `kstar(2)` counts three kinds of 2-stars:

- centered on a person, with two friends (2-stars among people only);
- centered on a person, with one friend and the `smoking` tie (the
  two-paths we want); and
- centered on `smoking`, with two smokers (2-stars on the `smoking` ties
  only).

Subtracting the first and third kinds leaves the two-paths. The triangle
terms are the same as in [part 2](part2.md#building-the-terms).

The figure below shows the steps on the toy network from [part
2](part2.md#building-the-terms): A, B, and C are all friends, A and C
smoke and drink, and B only drinks. (a) Without the ties to drinking,
`kstar(2)` counts eight 2-stars. (b) Three are among people only, and
(c) one is centered on smoking. That leaves four two-paths ending in
smoking: B-A-smoking, C-A-smoking, A-C-smoking, and B-C-smoking. (d) The
friendship A-C, between two smokers, closes a smoking-exposure triangle
that holds two of them, so we subtract twice the exposure statistic. (e)
The remaining $8 - 3 - 1 - 2 = 2$ two-paths start at B, the only
non-smoker, one for each friendship between people who differ on
smoking, A-B and B-C.

![Smoking non-match on the toy network: 2-stars without the drinking
ties, minus those among people, those centered on smoking, and two per
smoking-exposure triangle.](figures/nonmatch.svg)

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

## What the non-match term does to adoption

For the tie $i - b$, the change statistic of $m_b$ is
$d_i - 2\, e_{ib}$, where $d_i$ is the number of friends of $i$ and
$e_{ib}$ is $i$’s exposure to $b$: adopting $b$ turns every friend who
doesn’t do $b$ into a mismatch and every friend who does into a match.
The conditional log-odds of adoption from [part
2](part2.md#interpretation) become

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
$i$ away from it. This is the influence reading of the same coefficient
that, on the friendship side, measures homophily.

## Simulating data

The non-match terms strengthen the feedback loop [described in part
2](part2.md#simulating-data): with $\theta_{\text{exp},b} = 0.2$ and
$\theta_{\text{nm},b} = -0.2$, each friend who does $b$ adds 0.4 to the
log-odds of adoption. Each friend who doesn’t subtracts 0.2, and since
people have about five friends, we raise the behavior intercepts to
compensate.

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

As in [part 2](part2.md#simulating-data), we validate the `Sum()`
formulas by computing the non-match statistics in pure R from the
adjacency matrix and comparing them with `summary()`. We compute them in
three ways:

- **Definition:** friendships between people who differ on $b$,
  $\sum_{i<j} y_{ij}\, \lvert y_{ib} - y_{jb} \rvert$.
- **Two-paths:** what the `Sum()` formula computes, two-paths
  $i - j - b$ minus twice the exposure statistic. The number of
  two-paths ending in $b$ is $\sum_j y_{jb}\, d_j$, the number of
  friends of each person who does $b$, summed.
- **Neighbors:** friends who don’t do $b$, counted from each person who
  does, $\sum_i y_{ib}\, (d_i - e_{ib})$. A mismatched friendship has
  exactly one end that does $b$, so it is counted once, and there is no
  $\frac{1}{2}$.

<details class="code-fold">
<summary>Code</summary>

``` r
adj3    <- as.matrix(unet_sim3)
friends <- adj3[1:n_people, 1:n_people]
smokes3 <- adj3[1:n_people, n_people + 1]
drinks3 <- adj3[1:n_people, n_people + 2]

# Number of friends (d) and exposure (e) of each person
deg       <- rowSums(friends)
exp_smoke <- as.vector(friends %*% smokes3)
exp_drink <- as.vector(friends %*% drinks3)

# Exposure statistics, as in part 2
expo_smoke <- sum(smokes3 * exp_smoke) / 2
expo_drink <- sum(drinks3 * exp_drink) / 2

stats3 <- summary(update(model3, unet_sim3 ~ .))

knitr::kable(
  data.frame(
    ergm       = stats3[c("Sum~nonmatch.smoking", "Sum~nonmatch.drinking")],
    definition = c(
      sum(friends * outer(smokes3, smokes3, "!=")) / 2,
      sum(friends * outer(drinks3, drinks3, "!=")) / 2
    ),
    two_paths  = c(
      sum(smokes3 * deg) - 2 * expo_smoke,
      sum(drinks3 * deg) - 2 * expo_drink
    ),
    neighbors  = c(
      sum(smokes3 * (deg - exp_smoke)),
      sum(drinks3 * (deg - exp_drink))
    )
  ),
  caption = "Non-match statistics from ergm and computed in pure R"
)
```

</details>

|                       | ergm | definition | two_paths | neighbors |
|:----------------------|-----:|-----------:|----------:|----------:|
| Sum~nonmatch.smoking  |  226 |        226 |       226 |       226 |
| Sum~nonmatch.drinking |  247 |        247 |       247 |       247 |

Non-match statistics from ergm and computed in pure R

For reference, 29% of people smoke and 35% drink in the simulated
network.

## Fitting the model

Starting from the maximum pseudo-likelihood estimate, Monte Carlo MLE
stepped into the degenerate region and stopped, with simulated networks
more than 20 times denser than the observed one. Stochastic
approximation depends less on the starting values and converges in
seconds, so we use it here. In a small check on networks simulated from
this model, Monte Carlo MLE started from the stochastic approximation
estimates converged to almost the same values. The fit is cached in
`results/fit3.rds`.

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

|                                   | true | estimate |   se |
|:----------------------------------|-----:|---------:|-----:|
| edges                             | -4.6 |    -4.64 | 0.09 |
| nodematch.group                   |  0.8 |     0.77 | 0.09 |
| nodefactor.type.smoking           |  3.4 |     3.46 | 0.39 |
| nodefactor.type.drinking          |  3.9 |     3.32 | 0.33 |
| mix.group.drinking.female         | -0.6 |    -0.35 | 0.26 |
| mix.group.female.smoking          | -0.8 |    -0.90 | 0.33 |
| Sum~cooccurrence                  |  1.2 |     1.25 | 0.30 |
| Sum~exposure.smoking              |  0.2 |     0.28 | 0.13 |
| Sum~exposure.drinking             |  0.2 |     0.33 | 0.12 |
| Sum~nonmatch.smoking              | -0.2 |    -0.13 | 0.09 |
| Sum~nonmatch.drinking             | -0.2 |    -0.15 | 0.09 |
| offset(mix.type.drinking.smoking) | -Inf |     -Inf | 0.00 |

Comparison of true and estimated coefficients

## Diagnostics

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

We load models 1 and 2 from `results/` (render parts 1 and 2 first if
the files are missing) and tabulate the three fits.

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

## Appendix: validation

[Part 4](part4.md) validates model 1 by refitting it as two separate
ERGMs, one for the friendship network and one for the behaviors. Because
model 1 has no term linking the two, both approaches give the same
estimates. Models 2 and 3 do not split this way, because their exposure
and non-match terms tie friendship and behavior together.
