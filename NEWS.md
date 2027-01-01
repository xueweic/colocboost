# colocboost 1.0.11

## LD-free colocalization

* Updated how ColocBoost groups traits and evaluates evidence for shared signals
  when analyzing summary statistics without an LD reference.
* For analyses in which all traits lack an LD reference, ColocBoost now screens
  trait-specific signals (uCoS) using a regional Bonferroni correction and
  normalizes their evidence using a reference sample size of 1,000.

## Performance

* Improved computational efficiency and reduced memory usage for large-scale
  multi-trait colocalization analyses.

## Bug fixes

* Fixed minor issues with variant alignment, reference panel matching, and plotting.
