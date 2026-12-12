# Interactive lectures

Reveal.js lectures with live numerical widgets and two exercise sheets, published
at <https://mmikhasenko.github.io/GIModel.jl/dev/lectures/>. They teach the
variational technique that the [theory sheets](../README.md) and the package
rely on.

| Page | Content |
|---|---|
| `lectures/01-variational-principle/` | Variational principle: Gaussian trial states, Rayleigh–Ritz, convergence, a Cornell-potential example |
| `lectures/01-variational-rgm/` | Extension to scattering: Gaussian bases matched to free waves (`notes.html` is the earlier reading page) |
| `exercises/` | Two problem sheets with hints and worked solutions; the PDFs hold questions and hints only |

Open `index.html` in a browser; everything except external links works offline.
The Cornell example is a spinless nonrelativistic teaching model, not the full
Godfrey–Isgur Hamiltonian.

## Rebuild

The `.qmd` files are the sources; the rendered HTML and `index_files/` are
committed. With Quarto installed:

```sh
quarto render lectures/01-variational-principle/index.qmd
quarto render lectures/01-variational-rgm/index.qmd
```

The widgets compute with analytic integrals and a Jacobi eigensolver in
`assets/variational.js` and `assets/numerics.js`.
