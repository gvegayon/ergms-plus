# ergms-plus

Examples extending exponential random graph models (ERGMs) with the
[`ergm`](https://cran.r-project.org/package=ergm) R package.

## Behaviors as nodes

What if behaviors were part of the network? We add two vertices, `smoking`
and `drinking`, to a friendship network of 300 people. A tie from a person to
`smoking` means that the person smokes. A single constrained ERGM can then
model who is friends with whom and who engages in each behavior.

| Part | Model | What it adds |
|:-----|:------|:-------------|
| [Part 1](part1.md) | Directed network | The idea, the constraint (behaviors send no ties), gender effects, co-occurrence of smoking and drinking, and diagnostics |
| [Part 2](part2.md) | Undirected network | Peer exposure: people are more likely to adopt a behavior when their friends engage in it |
| [Part 3](part3.md) | Undirected network | Behavior mismatch: friendships between people who differ on a behavior, plus a comparison of the three models |

**Appendix:** [Part 4](part4.md) validates model 1 by refitting it as two separate ERGMs (friendship and behaviors) and recovering the same estimates.

All parts use simulated data. Parts 1 to 3 each simulate a network with known
coefficients and then check whether the model recovers them.

### Files

- `part1.qmd` to `part4.qmd`: the sources. The rendered `.md`
  files are the ones to read on GitHub.
- `helper.R`: code shared across the parts.
- `_macros.qmd`: LaTeX macros for the equations. Pandoc expands them when
  rendering, because GitHub does not support `\newcommand`.
- `results/`: cached model fits (not tracked). Delete a file to refit it.

To render, run `make` (all parts) or `make part1` (one part). Parts 3 and 4
load the fits of earlier parts, and make renders those first.
