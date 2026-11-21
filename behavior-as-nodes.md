# Behaviors as nodes: a constrained ERGM for smoking and drinking
George G. Vega Yon
2026-11-20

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

The model has the following terms:

| Term | What it captures |
|:---|:---|
| `edges` | Baseline density of the friendship network |
| `mutual` | Reciprocity of friendship (only person-person dyads can be mutual) |
| `nodeifactor("type")` | Baseline prevalence of smoking and drinking (people as reference) |
| `nodemix("group")` | Gender differences in smoking and drinking (males as reference) |
| `F(~ostar(2), ~nodeicov("is_behavior"))` | Co-occurrence: people who both smoke and drink |
| `offset(nodeofactor("type"))` | Constraint: behaviors send no ties (`-Inf`) |

## Setup

``` r
library(ergm)

set.seed(3312)

n_people <- 100
n        <- n_people + 2
```

The first 100 vertices are people; vertex 101 is `smoking` and vertex
102 is `drinking`. We create the vertex attributes that the terms use:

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
           1       56       44        1 

## Specifying the terms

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
model <- ~ edges + mutual +
  nodeifactor("type", levels = c("smoking", "drinking")) +
  nodemix("group", levels2 = mix_cells) +
  F(~ostar(2), ~nodeicov("is_behavior")) +
  offset(nodeofactor("type", levels = c("smoking", "drinking")))
```

## Simulating data

We choose parameters that give a sparse friendship network with some
reciprocity, a smoking prevalence of about 20% among males, a drinking
prevalence of about 45% among males, lower rates among females, and a
positive association between smoking and drinking. The coefficients
follow the order of the statistics in `summary()` (note that `nodemix`
lists the `female -> drinking` cell before `female -> smoking`); the
names are for our reference, so we drop them before simulating.

``` r
true_coef <- c(
  edges                    = -3.5,
  mutual                   = 2.0,
  nodeifactor.smoking      = 1.6,
  nodeifactor.drinking     = 3.0,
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

                                edges                            mutual 
                                  394                                36 
             nodeifactor.type.smoking         nodeifactor.type.drinking 
                                   12                                28 
            mix.group.female.drinking          mix.group.female.smoking 
                                    9                                 2 
    F(nodeicov("is_behavior"))~ostar2  offset(nodeofactor.type.smoking) 
                                    6                                 0 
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

      gender     smokes    drinks      both
    1 female 0.03571429 0.1607143 0.0000000
    2   male 0.22727273 0.4318182 0.1363636

``` r
vcol <- ifelse(
  net_sim %v% "type" != "person",
  "tomato",
  ifelse(net_sim %v% "group" == "female", "steelblue", "gold")
)
plot(
  net_sim,
  vertex.col    = vcol,
  vertex.cex    = ifelse(net_sim %v% "type" == "person", 1, 3),
  edge.col      = adjustcolor("gray40", alpha.f = 0.3),
  arrowhead.cex = 0.5
)
legend(
  "topleft",
  legend = c("Female", "Male", "Behavior"),
  pch    = 21,
  pt.bg  = c("steelblue", "gold", "tomato"),
  bty    = "n"
)
```

![](behavior-as-nodes_files/figure-commonmark/plot-1.png)

## Fitting the model

We fit the model on the simulated network, fixing the offsets at `-Inf`.

``` r
fit <- ergm(
  update(model, net_sim ~ .),
  offset.coef = c(-Inf, -Inf),
  control     = control.ergm(seed = 8812)
)

summary(fit)
```

    Call:
    ergm(formula = update(model, net_sim ~ .), offset.coef = c(-Inf, 
        -Inf), control = control.ergm(seed = 8812))

    Monte Carlo Maximum Likelihood Results:

                                      Estimate Std. Error MCMC % z value Pr(>|z|)
    edges                             -3.49271    0.06227      0 -56.087  < 1e-04
    mutual                             2.12461    0.19837      0  10.710  < 1e-04
    nodeifactor.type.smoking           1.98044    0.51394      0   3.853 0.000116
    nodeifactor.type.drinking          3.09678    0.37075      0   8.353  < 1e-04
    mix.group.female.drinking         -1.28434    0.52635      0  -2.440 0.014684
    mix.group.female.smoking          -1.85359    0.85620      0  -2.165 0.030394
    F(nodeicov("is_behavior"))~ostar2  0.63582    0.67034      0   0.949 0.342869
    offset(nodeofactor.type.smoking)      -Inf    0.00000      0    -Inf  < 1e-04
    offset(nodeofactor.type.drinking)     -Inf    0.00000      0    -Inf  < 1e-04
                                         
    edges                             ***
    mutual                            ***
    nodeifactor.type.smoking          ***
    nodeifactor.type.drinking         ***
    mix.group.female.drinking         *  
    mix.group.female.smoking          *  
    F(nodeicov("is_behavior"))~ostar2    
    offset(nodeofactor.type.smoking)  ***
    offset(nodeofactor.type.drinking) ***
    ---
    Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

         Null Deviance: 14282  on 10302  degrees of freedom
     Residual Deviance:  3150  on 10293  degrees of freedom
     
    AIC: 3164  BIC: 3214  (Smaller is better. MC Std. Err. = 0.7738)

     The following terms are fixed by offset and are not estimated:
       `offset(nodeofactor.type.smoking)`, 
        `offset(nodeofactor.type.drinking)` 
     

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
    edges                             -3.5    -3.49 0.06
    mutual                             2.0     2.12 0.20
    nodeifactor.type.smoking           1.6     1.98 0.51
    nodeifactor.type.drinking          3.0     3.10 0.37
    mix.group.female.drinking         -0.6    -1.28 0.53
    mix.group.female.smoking          -0.8    -1.85 0.86
    F(nodeicov("is_behavior"))~ostar2  1.2     0.64 0.67
    offset(nodeofactor.type.smoking)  -Inf     -Inf 0.00
    offset(nodeofactor.type.drinking) -Inf     -Inf 0.00

With only 100 people, the behavior parameters rest on 100 dyads each, so
their standard errors are wide; the friendship parameters are estimated
on almost 10,000 dyads and are much more precise.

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

                                      obs min   mean max MC p-value
    edges                             394 350 394.90 439          1
    mutual                             36  26  36.26  52          1
    nodeifactor.type.smoking           12   6  11.98  19          1
    nodeifactor.type.drinking          28  14  28.85  40          1
    mix.group.female.drinking           9   4   9.01  16          1
    mix.group.female.smoking            2   0   2.02   5          1
    F(nodeicov("is_behavior"))~ostar2   6   2   6.11  15          1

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

where $b$ is one behavior and $b'$ is the other. The `mutual` term never
enters this expression because behaviors cannot reciprocate. The
co-occurrence coefficient $\theta_{\text{co}}$ is the log odds ratio of
engaging in one behavior given the other.

Possible extensions include peer-influence terms (e.g., a person is more
likely to smoke if their friends smoke, which is a triad of the form
$i \to j \to \text{smoking}$, $i \to \text{smoking}$) and replacing the
offsets with `constraints = ~fixallbut(...)`, which avoids proposing
forbidden ties altogether.
