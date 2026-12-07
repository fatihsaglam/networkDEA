# networkDEA

Network data envelopment analysis (DEA) in R: efficiency of decision making
units whose internal structure consists of connected sub-processes (nodes)
linked by intermediate products.

## Installation

```r
remotes::install_github("fatihsaglam/networkDEA")
```

## Example

A network is a set of nodes; an intermediate product links the node that
produces it (`z_out`) to the node that uses it (`z_in`). The same definition
works with every model.

```r
library(networkDEA)

net <- network(
  node("generation",   inputs = "labor1", z_out = "link12"),
  node("transmission", inputs = "labor2", z_in = "link12",
       outputs = "large", z_out = "link23"),
  node("distribution", inputs = "labor3", z_in = "link23", outputs = "small")
)

ndea(power_companies, net)                                   # classical, CRS
ndea(power_companies, net, model = "sbm", rts = "vrs",       # slacks-based
     link = "free", omega = c(0.4, 0.2, 0.4))

# node scores of the classical and additive models are often not unique:
# scores by order of priority, with lower and upper bounds
node_efficiency(ndea(power_companies, net), priority = "distribution")
```

## Models

All models accept any serial, parallel or mixed network, under constant or
variable returns to scale.

| `model =` | What it does | Orientation |
|---|---|---|
| `"classical"` (default) | Centralized radial model (Kao and Hwang, 2008; Liang, Cook and Zhu, 2008): one technology per node; produced intermediates are at least as large as the used ones (`link = "disposable"`, default) or equal to them (`link = "free"`). | input, output |
| `"additive"` | Additive decomposition (Chen, Cook, Li and Zhu, 2009): system efficiency as a weighted mean of node efficiencies, with an optional minimum weight per node (`min_share`). | input, output |
| `"sbm"` | Network slacks-based measure (Tone and Tsutsui, 2009) with free or fixed links and node weights; node scores, slacks and projections. | input, output, none |
| `"fixed_intermediate"` | Radial model with intermediates held at their observed values (Faere and Grosskopf, 2000, type). | input, output |
| `"generalized"` | Experimental. Flexible-synergy model (MaxDEA Team, 2026, not peer reviewed): stand-alone node efficiencies, one conservation constraint on the total value of the intermediates, synergy loss `D*`. | input, output |

## Several periods

`ndea_dynamic()` evaluates panel data with the dynamic network slacks-based
measure (Tone and Tsutsui, 2010, 2014). Nodes are linked over time by carry-overs
that are good, bad, free or fixed:

```r
net <- network(
  node("production", inputs = "labor", z_out = "goods", carry = c(capital = "free")),
  node("selling", inputs = "staff", z_in = "goods", outputs = "sales")
)
ndea_dynamic(panel, net, dmu = "firm", period = "year", rts = "vrs")
```

It returns overall, period, node and period-node scores, and projections.

## Validation

Published results reproduced by the package tests:

| Model | Source | Agreement |
|---|---|---|
| `"classical"`, CRS | Kao and Hwang (2008), 24 insurers, system and stage scores (as reprinted in Chen et al., 2009) | all 3 printed decimals |
| `"additive"`, CRS and VRS | Chen et al. (2009), Tables 2 and 4: system and stage scores, stage weights | all 3 printed decimals, except the VRS system score of DMU 10 (printed 0.780; the stage scores and weights in the same row give 0.800, as does the package) |
| `"sbm"`, VRS, free links | Tone and Tsutsui (2009), Table 4: system and node scores, projected links | all 3 printed decimals |
| `"sbm"`, VRS, fixed links | Tone and Tsutsui (2009), Table 3: system and node scores | system scores: all 3 printed decimals; two node scores differ by one unit in the third decimal (the printed data are rounded) |
| `"sbm"`, CRS, free links | Tone and Tsutsui (2009), Tables 5 to 7 | all 3 printed decimals |

Table numbers refer to the working paper version (GRIPS Discussion Paper 07-08).

`"classical"` with `link = "free"` and `"fixed_intermediate"` were also compared with an older MaxDEA
version on simulated data (30 DMUs; input orientation, CRS and VRS; two-stage
process for `"classical"`, three-node chain for both): differences below 1e-6.

Not compared with published results or other software: output-oriented and
non-oriented `"sbm"`, output-oriented VRS `"additive"`, output-oriented VRS `"classical"`, output-oriented
`"fixed_intermediate"`, and `"generalized"`. These are tested against
independent linear programs or against properties the models must satisfy.

`ndea_dynamic()` has not been compared with published results either. Its overall
scores equal those of an independently written linear program (all orientations,
CRS and VRS, free and fixed links), and with one period it equals `"sbm"`.

## Sources and attribution

This is an independent implementation of published methods; it is not affiliated
with MaxDEA Software Ltd. and contains no MaxDEA code, text or data.

* Kao, C. and Hwang, S.-N. (2008), *European Journal of Operational Research* 185(1), 418-429.
* Liang, L., Cook, W. D. and Zhu, J. (2008), *Naval Research Logistics* 55(7), 643-653.
* Faere, R. and Grosskopf, S. (2000), *Socio-Economic Planning Sciences* 34(1), 35-49.
* Chen, Y., Cook, W. D., Li, N. and Zhu, J. (2009), *European Journal of Operational Research* 196(3), 1170-1176.
* Tone, K. and Tsutsui, M. (2009), *European Journal of Operational Research* 197(1), 243-252.
* Tone, K. and Tsutsui, M. (2010), *Omega* 38(3-4), 145-156.
* Tone, K. and Tsutsui, M. (2014), *Omega* 42(1), 124-131.
* MaxDEA Team (2026). *Innovative Two-Stage and Generalized Network DEA*. MaxDEA Software Ltd.
  (flexible-synergy two-stage model and generalized network model; not peer reviewed).

## License

MIT
