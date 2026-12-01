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

All three parts use simulated data. Each part simulates a network with known
coefficients and then checks whether the model recovers them.

### Files

- `part1.qmd`, `part2.qmd`, `part3.qmd`: the sources. The rendered `.md`
  files are the ones to read on GitHub.
- `helper.R`: code that all three parts use.
- `_macros.qmd`: LaTeX macros for the equations.
- `results/`: cached model fits (not tracked). Delete a file to refit it.

To render, run the parts in order (part 3 loads the fits from parts 1 and 2):

```sh
quarto render part1.qmd
quarto render part2.qmd
quarto render part3.qmd
```
