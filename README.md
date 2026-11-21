# ergms-plus

Examples extending exponential random graph models (ERGMs) with the
[`ergm`](https://cran.r-project.org/package=ergm) R package.

- `behavior-as-nodes.qmd`: treats behaviors (smoking and drinking) as extra
  vertices in a directed network of 100 people. Offset terms with `-Inf`
  coefficients forbid behaviors from sending ties, so the model jointly
  captures friendship (`edges`, `mutual`), behavior prevalence
  (`nodeifactor`), gender differences (`nodemix`), and the co-occurrence of
  both behaviors (`F(~ostar(2), ...)`).

Render with `quarto render behavior-as-nodes.qmd`.
