# networkDEA (development)

* New `model = "sbm"`: network slacks-based measure of Tone and Tsutsui (2009) for
  any network, with free or fixed links (`link`), node weights (`omega`), input, output
  and non-oriented versions, node scores, slacks, reference sets and projections.
  Reproduces the published tables.
* New `model = "additive"`: additive efficiency decomposition of Chen et al. (2009) for any
  network, CRS and VRS, with an optional minimum node weight (`min_share`). Reproduces the published tables.
* New `node_efficiency()`: node efficiencies of the `"classical"` (CRS) and `"additive"`
  models by order of priority, with lower and upper bounds that show whether they are unique.
* The default model is now `"classical"`; `"generalized"` is marked experimental.
* Fixed `model = "classical"`: the code required produced intermediates to be *at least*
  the used ones, while the documentation (and the comparison with MaxDEA) uses equality.
  Scores could differ, mainly under VRS. The inequality, which is the model of Kao and
  Hwang (2008), is available as `link = "disposable"`.
* New data sets `taiwan_insurance` (Kao and Hwang, 2008) and `power_companies`
  (Tone and Tsutsui, 2009).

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
