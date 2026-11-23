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

n_people <- 300
n        <- n_people + 2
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
  edges                    = -4.6,
  mutual                   = 2.0,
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

                                edges                            mutual 
                                 1097                                38 
             nodeifactor.type.smoking         nodeifactor.type.drinking 
                                   51                               101 
            mix.group.female.drinking          mix.group.female.smoking 
                                   48                                22 
    F(nodeicov("is_behavior"))~ostar2  offset(nodeofactor.type.smoking) 
                                   34                                 0 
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
    1 female 0.1341463 0.2926829 0.07926829
    2   male 0.2132353 0.3897059 0.15441176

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

                                      Estimate Std. Error MCMC %  z value Pr(>|z|)
    edges                             -4.61599    0.03387      0 -136.299   <1e-04
    mutual                             2.17847    0.17382      0   12.533   <1e-04
    nodeifactor.type.smoking           2.49618    0.30452      0    8.197   <1e-04
    nodeifactor.type.drinking          3.79813    0.20205      0   18.798   <1e-04
    mix.group.female.drinking         -0.32224    0.26790      0   -1.203    0.229
    mix.group.female.smoking          -0.45587    0.32686      0   -1.395    0.163
    F(nodeicov("is_behavior"))~ostar2  1.64991    0.33197      0    4.970   <1e-04
    offset(nodeofactor.type.smoking)      -Inf    0.00000      0     -Inf   <1e-04
    offset(nodeofactor.type.drinking)     -Inf    0.00000      0     -Inf   <1e-04
                                         
    edges                             ***
    mutual                            ***
    nodeifactor.type.smoking          ***
    nodeifactor.type.drinking         ***
    mix.group.female.drinking            
    mix.group.female.smoking             
    F(nodeicov("is_behavior"))~ostar2 ***
    offset(nodeofactor.type.smoking)  ***
    offset(nodeofactor.type.drinking) ***
    ---
    Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

         Null Deviance: 126017  on 90902  degrees of freedom
     Residual Deviance:  11017  on 90893  degrees of freedom
     
    AIC: 11031  BIC: 11097  (Smaller is better. MC Std. Err. = 0.9825)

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
    edges                             -4.6    -4.62 0.03
    mutual                             2.0     2.18 0.17
    nodeifactor.type.smoking           2.7     2.50 0.30
    nodeifactor.type.drinking          4.1     3.80 0.20
    mix.group.female.drinking         -0.6    -0.32 0.27
    mix.group.female.smoking          -0.8    -0.46 0.33
    F(nodeicov("is_behavior"))~ostar2  1.2     1.65 0.33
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
    edges                             1097 1029 1099.96 1173       0.96
    mutual                              38   25   38.50   56       1.00
    nodeifactor.type.smoking            51   38   50.30   63       0.86
    nodeifactor.type.drinking          101   83  102.80  126       0.90
    mix.group.female.drinking           48   34   49.32   63       0.90
    mix.group.female.smoking            22   13   22.28   28       1.00
    F(nodeicov("is_behavior"))~ostar2   34   24   34.17   45       1.00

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
This changes the model in two ways:

- `mutual` no longer exists; the friendship part of the model is
  `edges`.
- Ties have no direction, so we cannot forbid behaviors from “sending”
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
                    314                  94 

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

The rest carries over: `nodefactor()` replaces `nodeifactor()` for the
baseline prevalences, and `nodemix()` on an undirected network uses the
symmetric mixing matrix, so we keep the same `female`-by-behavior cells.
The constraint is an offset on the `drinking`-`smoking` cell of the
`type` mixing matrix.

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
model2 <- ~ edges +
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

We simulate a network from model 2. With `edges = -4.1`, people have
about five friends. The exposure coefficients are 0.3, so each friend
who drinks multiplies the odds of drinking by about 1.35. Since exposure
pushes prevalence up, the behavior intercepts are lower than in model 1.

Exposure terms create a feedback loop: more adopters mean more exposure,
which means more adopters, and every shared behavior also makes
friendships more likely. With large exposure coefficients (or high
baseline prevalence) the model is degenerate, and simulations jump to
networks where most people smoke and drink. The values below sit safely
below that point.

``` r
true_coef2 <- c(
  edges                = -4.1,
  nodefactor.smoking   = 2.1,
  nodefactor.drinking  = 2.9,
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

                                edges           nodefactor.type.smoking 
                                  922                                42 
             nodefactor.type.drinking         mix.group.drinking.female 
                                  111                                48 
             mix.group.female.smoking                  Sum~cooccurrence 
                                   14                                28 
                 Sum~exposure.smoking             Sum~exposure.drinking 
                                   21                               131 
    offset(mix.type.drinking.smoking) 
                                    0 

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
                   28                21               131 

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
    1        0    0.1167883     0.2653061
    2        1    0.1120690     0.2608696
    3        2    0.3333333     0.4189189
    4        3    0.1764706     0.4537037

Network size matters for estimation. With 100 people, a small simulation
study of this design failed to converge on several simulated networks,
with both Monte Carlo MLE and stochastic approximation: with few
smokers, the exposure statistics are small and sometimes extreme, and
the estimates drift into the degenerate region. With 300 people, both
methods converged on every simulated network and agreed closely, so we
use the default method.

``` r
fit2 <- ergm(
  update(model2, unet_sim ~ .),
  offset.coef = -Inf,
  control     = control.ergm(seed = 4421)
)
```

``` r
summary(fit2)
```

    Call:
    ergm(formula = update(model2, unet_sim ~ .), offset.coef = -Inf, 
        control = control.ergm(seed = 4421))

    Monte Carlo Maximum Likelihood Results:

                                      Estimate Std. Error MCMC %  z value Pr(>|z|)
    edges                             -4.09186    0.04008      0 -102.091  < 1e-04
    nodefactor.type.smoking            1.80194    0.37471      0    4.809  < 1e-04
    nodefactor.type.drinking           3.18023    0.27259      0   11.667  < 1e-04
    mix.group.drinking.female         -0.60794    0.24928      0   -2.439 0.014736
    mix.group.female.smoking          -0.83722    0.36049      0   -2.322 0.020208
    Sum~cooccurrence                   1.30290    0.35889      0    3.630 0.000283
    Sum~exposure.smoking               0.25347    0.22265      0    1.138 0.254939
    Sum~exposure.drinking              0.24416    0.09763      0    2.501 0.012393
    offset(mix.type.drinking.smoking)     -Inf    0.00000      0     -Inf  < 1e-04
                                         
    edges                             ***
    nodefactor.type.smoking           ***
    nodefactor.type.drinking          ***
    mix.group.drinking.female         *  
    mix.group.female.smoking          *  
    Sum~cooccurrence                  ***
    Sum~exposure.smoking                 
    Sum~exposure.drinking             *  
    offset(mix.type.drinking.smoking) ***
    ---
    Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

         Null Deviance: 63008  on 45451  degrees of freedom
     Residual Deviance:  8375  on 45442  degrees of freedom
     
    AIC: 8391  BIC: 8461  (Smaller is better. MC Std. Err. = 0.3169)

     The following terms are fixed by offset and are not estimated:
       `offset(mix.type.drinking.smoking)` 
     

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
    edges                             -4.1    -4.09 0.04
    nodefactor.type.smoking            2.1     1.80 0.37
    nodefactor.type.drinking           2.9     3.18 0.27
    mix.group.drinking.female         -0.6    -0.61 0.25
    mix.group.female.smoking          -0.8    -0.84 0.36
    Sum~cooccurrence                   1.2     1.30 0.36
    Sum~exposure.smoking               0.3     0.25 0.22
    Sum~exposure.drinking              0.3     0.24 0.10
    offset(mix.type.drinking.smoking) -Inf     -Inf 0.00

``` r
gof(fit2, GOF = ~ model)
```

    Goodness-of-fit for model statistics 

                              obs min   mean  max MC p-value
    edges                     922 846 927.32 1011       0.88
    nodefactor.type.smoking    42  32  43.34   58       0.94
    nodefactor.type.drinking  111  92 110.60  130       0.96
    mix.group.drinking.female  48  34  46.97   61       0.90
    mix.group.female.smoking   14   6  13.49   22       0.98
    Sum~cooccurrence           28  19  28.90   43       0.96
    Sum~exposure.smoking       21   8  22.62   45       0.94
    Sum~exposure.drinking     131  86 130.16  180       0.92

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

## Other extensions

The offsets could be replaced with `constraints = ~fixallbut(...)`,
which avoids proposing forbidden ties altogether.
