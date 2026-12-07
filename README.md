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

# node scores of the classical and additive models need not be unique, or defined:
# scores by order of priority, with lower and upper bounds
node_efficiency(ndea(power_companies, net), priority = "distribution")
```

`plot()` draws a network, or the node scores of a result (one DMU or the mean):

```r
plot(ndea(power_companies, net, model = "sbm", rts = "vrs"), dmu = "B")
```

<img src="man/figures/network.png" alt="Three linked nodes with their efficiency scores" width="600" />

Targets and reference DMUs (peers) show what an inefficient DMU could reach, and who
it is compared with in each node:

```r
r <- ndea(power_companies, net)
r$targets$z          # projected intermediates; also $x and $y
reference_sets(r)    # dmu, node, peer, lambda
```

Targets are available for `"classical"`, `"sbm"`, `"fixed_intermediate"` and
`ndea_dynamic()`, reference sets for these and `"additive"`.

## Models

All models accept any serial, parallel or mixed network, under constant or
variable returns to scale.

| `model =` | What it does | Orientation |
|---|---|---|
| `"classical"` (default) | Centralized radial model (Kao and Hwang, 2008; Liang, Cook and Zhu, 2008): one technology per node; produced intermediates are at least as large as the used ones (`link = "disposable"`, default) or equal to them (`link = "free"`). | input, output |
| `"additive"` | Additive decomposition (Chen, Cook, Li and Zhu, 2009): system efficiency as a weighted mean of node efficiencies, with an optional minimum weight per node (`min_share`). | input, output |
| `"leader_follower"` | Decentralized (Stackelberg) model (Liang, Cook and Zhu, 2008): nodes are scored in order of `priority`, each keeping the scores of those before it. | input, output |
| `"sbm"` | Network slacks-based measure (Tone and Tsutsui, 2009) with free or fixed links and node weights; node scores, slacks and projections. | input, output, none |
| `"fixed_intermediate"` | Radial model with intermediates held at their observed values (Faere and Grosskopf, 2000, type). | input, output |
| `"generalized"` | Experimental. Flexible-synergy model (MaxDEA Team, 2026, not peer reviewed): stand-alone node efficiencies, one conservation constraint on the total value of the intermediates, synergy loss `D*`. | input, output |

## Shared inputs and undesirable outputs

Inputs that serve several nodes, with only their total known, are declared in
`network()`. The model chooses how each DMU divides them, within optional bounds
(Chen, Du, Sherman and Zhu, 2010; `model = "additive"`):

```r
inputs <- c("assets", "it", "employees")
net <- network(
  node("deposit", inputs = inputs, z_out = "deposits"),
  node("loan", inputs = inputs, z_in = "deposits", outputs = c("profit", "recovered")),
  shared = list(assets = list(deposit = c(0.4, 0.6)),
                it = list(deposit = c(0.25, 0.75)),
                employees = list(deposit = c(0.55, 0.75)))
)
node_efficiency(ndea(us_banks, net, model = "additive", rts = "vrs"))
```

Undesirable outputs, such as emissions or bad loans, are declared per node,
`node(..., bad_outputs = "co2")`, for the slacks-based models (`model = "sbm"` and
`ndea_dynamic()`; Tone, 2003).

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
| `"additive"`, shared inputs, CRS and VRS | Chen, Du, Sherman and Zhu (2010), Tables 2 to 5, 27 banks: system scores and the score of the stage that takes priority | system scores: all 6 printed decimals (within 1e-6); stage scores within 1e-4, except one (bank 16, CRS: printed 0.8084, package 0.8080, confirmed by the dual program). The other stage's scores are not compared: the paper computes them from stage weights of a different optimal solution |
| `"sbm"`, VRS, free links | Tone and Tsutsui (2009), Table 4: system and node scores, projected links | all 3 printed decimals |
| `"sbm"`, VRS, fixed links | Tone and Tsutsui (2009), Table 3: system and node scores | system scores: all 3 printed decimals; two node scores differ by one unit in the third decimal (the printed data are rounded) |
| `"sbm"`, CRS, free links | Tone and Tsutsui (2009), Tables 5 to 7 | all 3 printed decimals |

Table numbers refer to the working paper version (GRIPS Discussion Paper 07-08).

`"classical"` with `link = "free"` and `"fixed_intermediate"` were also compared with an older MaxDEA
version on simulated data (30 DMUs; input orientation, CRS and VRS; two-stage
process for `"classical"`, three-node chain for both): differences below 1e-6.

Compared with the CRAN package DJL (3.9) on 20 simulated data sets of 30 DMUs
(`data-raw/compare_DJL.R`), with differences below 1e-8: `"classical"` for a two-stage
process (input and output orientation, CRS and VRS), and the slacks-based measure for
a single node (input, output and non-oriented, CRS and VRS) and for two nodes without
links (input and output orientation).

`"leader_follower"` was compared with DJL on the same data and `taiwan_insurance`
(input and output orientation, CRS and VRS, either stage leading). Under CRS the
differences are below 1e-8. Under VRS they are below 1e-8 for a copy of the DJL function
in which two lines are corrected (explained in `data-raw/compare_DJL.R`), leaving out
four cases in which DJL finds no solution; DJL 3.9 itself gives other follower scores for part
of the DMUs. For more than two nodes, the scores equal those of independently written
dual programs (CRS).

Not compared with published results or other software: output-oriented and
non-oriented `"sbm"` with linked nodes, output-oriented VRS `"additive"`, output-oriented
`"fixed_intermediate"`, and `"generalized"`. These are tested against
independent linear programs or against properties the models must satisfy.

Undesirable outputs were compared with the CRAN package deaR (1.5.4,
`data-raw/compare_deaR.R`), with differences below 1e-8: the example of Tone (2003) as
replicated by deaR, and 20 simulated data sets of 30 DMUs for a single node (input,
output and non-oriented, CRS and VRS) and for two nodes without links (input and
output orientation). With linked nodes there is nothing to compare with; the system
scores equal those of an independently written linear program (all orientations, CRS
and VRS, free and fixed links).

`ndea_dynamic()` with several periods has not been compared with published results
either. Its overall
scores equal those of an independently written linear program (all orientations,
CRS and VRS, free and fixed links), and with one period it equals `"sbm"`.

## Sources and attribution

This is an independent implementation of published methods; it is not affiliated
with MaxDEA Software Ltd. and contains no MaxDEA code, text or data.

* Kao, C. and Hwang, S.-N. (2008), *European Journal of Operational Research* 185(1), 418-429.
* Liang, L., Cook, W. D. and Zhu, J. (2008), *Naval Research Logistics* 55(7), 643-653.
* Faere, R. and Grosskopf, S. (2000), *Socio-Economic Planning Sciences* 34(1), 35-49.
* Chen, Y., Cook, W. D., Li, N. and Zhu, J. (2009), *European Journal of Operational Research* 196(3), 1170-1176.
* Chen, Y., Du, J., Sherman, H. D. and Zhu, J. (2010), *European Journal of Operational Research* 207(1), 339-349.
* Tone, K. (2003), GRIPS Research Report Series I-2003-0005.
* Tone, K. and Tsutsui, M. (2009), *European Journal of Operational Research* 197(1), 243-252.
* Tone, K. and Tsutsui, M. (2010), *Omega* 38(3-4), 145-156.
* Tone, K. and Tsutsui, M. (2014), *Omega* 42(1), 124-131.
* MaxDEA Team (2026). *Innovative Two-Stage and Generalized Network DEA*. MaxDEA Software Ltd.
  (flexible-synergy two-stage model and generalized network model; not peer reviewed).

## License

MIT. The data set `oecd_hospitals` is an extract of OECD Health Statistics; reuse it only with the
acknowledgment given in its help page.
