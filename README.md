# networkDEA

Network data envelopment analysis (DEA) in R: efficiency of decision making
units whose internal structure consists of connected sub-processes (nodes)
linked by intermediate products.

## Installation

```r
remotes::install_github("fatihsaglam/networkDEA")
```

## What is implemented

| Function | Model |
|---|---|
| `ndea()` + `network()` + `node()` | Network DEA for any serial/parallel/mixed node structure. `model = "generalized"` (default): stand-alone node efficiencies, synergy loss `D*`, system efficiency `prod(E_t^omega_t)`; `"classical"`: rigid-synergy centralized model (CRS); `"fixed_intermediate"`: intermediates held fixed (Faere-Grosskopf type). CRS/VRS, input/output orientation. |
| `ndea_simulate()` | Simulated two-stage data for examples and tests. |

Linear programs are solved with `lpSolve`.

## Example

```r
library(networkDEA)

d <- ndea_simulate(n = 20, seed = 1)
dat <- data.frame(d$x, d$z, d$y)

# a two-stage process is a two-node network
net <- network(
  node("stage1", inputs = c("x1", "x2"), z_out = c("z1", "z2")),
  node("stage2", z_in = c("z1", "z2"), outputs = c("y1", "y2"))
)

ndea(dat, net, rts = "vrs", orientation = "input")                  # generalized
ndea(dat, net, model = "classical", rts = "crs")                    # rigid synergy
ndea(dat, net, model = "fixed_intermediate", rts = "vrs")           # fixed intermediates
```

## Models

| `model =` | What it does | Returns to scale |
|---|---|---|
| `"generalized"` (default) | Generalized network DEA (MaxDEA Team, 2026): stand-alone node efficiencies, one conservation constraint on the total value of the intermediates, synergy loss `D*`. With two nodes this is the flexible-synergy two-stage model. | CRS, VRS |
| `"classical"` | Classical centralized model with rigid synergy (Kao and Hwang, 2008; Liang, Cook and Zhu, 2008) for any network: one technology per node, produced intermediates equal used intermediates. | CRS, VRS |
| `"fixed_intermediate"` | Intermediates held at their observed values, one technology per node (Faere and Grosskopf, 2000, type). | CRS, VRS |

## Validation

Results were compared with those of an older MaxDEA version on simulated data
(30 DMUs, 2 inputs, 2 outputs, 2 intermediates; the data are produced by
`ndea_simulate()` and the code in the package tests). Maximum absolute difference
in the system score, input orientation:

| Model | Data | CRS | VRS |
|---|---|---|---|
| `"classical"` | two-stage (2 nodes) | < 1e-6 | < 1e-6 |
| `"classical"` | three-node chain | < 1e-6 | < 1e-6 |
| `"fixed_intermediate"` | three-node chain | < 1e-6 | < 1e-6 |

Not yet compared with MaxDEA: output-oriented runs, and the `"generalized"`
model (the flexible-synergy and generalized models of the MaxDEA Team, 2026, are
not available in that older version). The `"generalized"` model is tested against
the properties stated in its source (product decomposition of the two-node
case, node weights, lossless/lossy synergy) and against independent linear
programs, not against another implementation. Reference sets and targets are
returned for `"classical"` and `"fixed_intermediate"` only. Treat results with care and
please report differences.

## Sources and attribution

This is an independent implementation of published methods; it is not affiliated
with MaxDEA Software Ltd. and contains no MaxDEA code, text or data.

* Kao, C. and Hwang, S.-N. (2008), *European Journal of Operational Research* 185(1), 418-429.
* Liang, L., Cook, W. D. and Zhu, J. (2008), *Naval Research Logistics* 55(7), 643-653.
* Faere, R. and Grosskopf, S. (2000), *Socio-Economic Planning Sciences* 34(1), 35-49.
* MaxDEA Team (2026). *Innovative Two-Stage and Generalized Network DEA*. MaxDEA Software Ltd.
  (flexible-synergy two-stage model and generalized network model; not peer reviewed).

## License

MIT
