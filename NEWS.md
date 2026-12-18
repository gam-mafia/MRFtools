# MRFtools 0.0-7

## New features

* `mrf_penalty()` now supports proper second-order random walks (PRW2) with a
  fixed range. Use `"prw2"` for equally spaced time steps, `"cprw2"` for
  continuous time with arbitrary spacing, or `"cprw2_d"` to include derivatives.
