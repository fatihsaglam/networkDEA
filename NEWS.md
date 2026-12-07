# networkDEA (development)

* New `model = "sbm"`: network slacks-based measure of Tone and Tsutsui (2009) for
  any network, with free or fixed links (`link`), node weights (`omega`), input, output
  and non-oriented versions, node scores, slacks, reference sets and projections.
  Reproduces the published tables.
* New `model = "additive"`: additive efficiency decomposition of Chen et al. (2009) for any
  network, CRS and VRS, with an optional minimum node weight (`min_share`). Reproduces the published tables.
* New `model = "leader_follower"`: decentralized (Stackelberg) model of Liang, Cook and
  Zhu (2008) for any network and order of the nodes (`priority`).
* New `node_efficiency()`: node efficiencies of the `"classical"` (CRS) and `"additive"`
  models by order of priority, with lower and upper bounds that show whether they are unique.
* New `ndea_dynamic()`: dynamic network slacks-based measure of Tone and Tsutsui (2010,
  2014) for panel data. Carry-overs (good, bad, free, fixed) are declared with the new
  `carry` argument of `node()`.
* Inputs shared by several nodes in unknown proportions: new argument `shared` of
  `network()`, for `model = "additive"` (Chen, Du, Sherman and Zhu, 2010). Reproduces the published
  system scores. `node_efficiency()` reports the proportions (`input_shares`).
* Undesirable outputs: new argument `bad_outputs` of `node()`, for `model = "sbm"` and
  `ndea_dynamic()` (Tone, 2003).
* New `reference_sets()`: table of the peers of every DMU and node, with their intensities.
  `model = "additive"` now returns intensities (`lambda`), and `"classical"` and
  `"fixed_intermediate"` also targets of the intermediates (`targets$z`).
* New `plot()` methods: diagram of a network, and of the node efficiencies of a DMU or
  their means, for results of `ndea()`, `node_efficiency()` and `ndea_dynamic()`.
* New data set `oecd_hospitals`: hospitals of 18 OECD countries, 2015 to 2019.
* The default model is now `"classical"`; `"generalized"` is marked experimental.
* `model = "classical"` has two versions. `link = "disposable"` (default): produced
  intermediates are at least the used ones, the model of Kao and Hwang (2008).
  `link = "free"`: they are equal, which reproduces MaxDEA. Before, the documentation
  described the second version while the code solved the first.
* New data sets `taiwan_insurance` (Kao and Hwang, 2008), `power_companies`
  (Tone and Tsutsui, 2009) and `us_banks` (Wang, Gopal and Zionts, 1997).

* Single entry point: `ndea(data, network, model = c("generalized", "classical",
  "fixed_intermediate"), ...)`. Two-stage models are two-node networks.
* `model = "classical"`: classical centralized model with rigid synergy (Kao-Hwang),
  generalized to arbitrary networks, CRS and VRS (under VRS the intensities of every
  node sum to one; produced and used intermediates are equal). Matches the classical two-stage model and the "Free Intermediate
  Type" network option of an older MaxDEA version (simulated data, differences < 1e-6;
  input orientation checked for CRS and VRS, on a two-stage process and a three-node chain).
* `model = "fixed_intermediate"`: network DEA with fixed intermediates
  (Faere-Grosskopf type); input-oriented CRS/VRS scores match an older MaxDEA
  version (differences < 1e-6).
* Removed `ndea_two_stage()` and `ndea_fixed()`. Reference sets, targets and
  multipliers of the former flexible-synergy two-stage function are not carried
  over to the generalized model yet.

# networkDEA 0.1.0

* First release.
* `ndea_two_stage()`: two-stage network DEA, flexible synergy (CRS/VRS, input/output
  orientation) and classical rigid synergy (CRS).
* `ndea()` with `node()` / `network()`: generalized network DEA for arbitrary
  serial/parallel node structures, with synergy-loss `D*` and node weights.
* Not yet available: reference sets and projections for the generalized model,
  FDEF-based models, classical (rigid) two-stage model under VRS.
