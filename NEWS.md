# networkDEA (development)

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
