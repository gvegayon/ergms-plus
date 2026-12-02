

<!-- README.md is generated from README.qmd. Edit README.qmd and run `make README.md`. -->

# ergms-plus

Examples extending exponential random graph models (ERGMs) with the
[`ergm`](https://cran.r-project.org/package=ergm) R package.

## Behaviors as nodes

What if behaviors were part of the network? We add two vertices,
`smoking` and `drinking`, to a friendship network of 300 people. A tie
from a person to `smoking` means that the person smokes. A single
constrained ERGM can then model who is friends with whom and who engages
in each behavior.

| Part | Model | What it adds |
|:---|:---|:---|
| [Part 1](part1.md) | Directed network | The idea, the constraint (behaviors send no ties), gender effects, co-occurrence of smoking and drinking, and diagnostics |
| [Part 2](part2.md) | Undirected network | Peer exposure: whether a behavior clusters among friends, consistent with both influence and selection |
| [Part 3](part3.md) | Undirected network | Behavioral homophily: whether friendships between people who differ on a behavior are less likely, plus a comparison of the three models |

**Appendix:** [Part 4](part4.md) validates model 1 by refitting it as
two separate ERGMs (friendship and behaviors) and recovering the same
estimates.

All parts use simulated data. Parts 1 to 3 each simulate a network with
known coefficients and then check whether the model recovers them.

### Results

Estimates of the three models (standard errors in parentheses), grouped
by the ties each statistic involves: friendships only, behavior ties
only, or both. Only the mixed statistics link friendship and behavior,
which is why model 1 can be split into two separate models ([part
4](part4.md)) and models 2 and 3 cannot.

| Statistic | Model 1 | Model 2 | Model 3 |
|:---|:---|:---|:---|
| ***Network*** |  |  |  |
| Edges[^1] | -4.56 (0.05) \*\*\* | -4.61 (0.07) \*\*\* | -4.64 (0.09) \*\*\* |
| Gender homophily | 0.79 (0.06) \*\*\* | 0.82 (0.08) \*\*\* | 0.77 (0.09) \*\*\* |
| ***Behavior*** |  |  |  |
| Smoking | 2.31 (0.31) \*\*\* | 2.66 (0.34) \*\*\* | 3.46 (0.39) \*\*\* |
| Drinking | 4.10 (0.20) \*\*\* | 3.64 (0.29) \*\*\* | 3.32 (0.33) \*\*\* |
| Female × smoking | -0.08 (0.33) | -0.52 (0.28) | -0.90 (0.33) \*\* |
| Female × drinking | -0.64 (0.24) \*\* | -0.60 (0.24) \* | -0.35 (0.26) |
| Co-occurrence | 1.19 (0.34) \*\*\* | 0.95 (0.31) \*\* | 1.25 (0.30) \*\*\* |
| ***Network and behavior*** |  |  |  |
| Exposure: smoking |  | 0.36 (0.15) \* | 0.28 (0.13) \* |
| Exposure: drinking |  | 0.22 (0.11) \* | 0.33 (0.12) \*\* |
| Non-match: smoking |  |  | -0.13 (0.09) |
| Non-match: drinking |  |  | -0.15 (0.09) |

\*\*\* p \< 0.001; \*\* p \< 0.01; \* p \< 0.05. Each model was fitted
on its own simulated network, so the columns show how the shared terms
change across specifications, not a comparison of fit. The table is
built from the cached fits in `results/`, the same ones as in [part
3](part3.md#comparing-the-three-models).

### Files

- `README.qmd`: the source of this README, which builds the results
  table.
- `part1.qmd` to `part4.qmd`: the sources. The rendered `.md` files are
  the ones to read on GitHub.
- `helper.R`: code shared across the parts.
- `_macros.qmd`: LaTeX macros for the equations. Pandoc expands them
  when rendering, because GitHub does not support `\newcommand`.
- `results/`: cached model fits (not tracked). Delete a file to refit
  it.

To render, run `make` (all parts and this README) or `make part1` (one
part). Parts 3 and 4 load the fits of earlier parts, and make renders
those first. `make pdf` combines the four parts into
`behaviors-as-nodes.pdf` with pandoc (not tracked; needs a LaTeX
installation such as TinyTeX).

[^1]: `edges` counts every tie, so it is also the baseline for behavior
    ties: the smoking and drinking coefficients are relative to it.
