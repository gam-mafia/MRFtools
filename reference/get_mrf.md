# Extract a fitted MRF

Extract a fitted MRF

## Usage

``` r
get_mrf(object, ...)

# S3 method for class 'bam'
get_mrf(object, ...)

# S3 method for class 'gamm'
get_mrf(object, ...)

# S3 method for class 'gamm4'
get_mrf(object, ...)

# S3 method for class 'gam'
get_mrf(object, term, ...)
```

## Arguments

- object:

  An object from which to extract the fitted MRF. Currently only for
  objects of classes `gam`, `bam`, and `gamm`, and GAMMs fitted by
  [`gamm4::gamm4()`](https://rdrr.io/pkg/gamm4/man/gamm4.html).

- ...:

  Arguments passed to other methods.

- term:

  Character. The fitted smooth label, such as `"s(node)"` or
  `"ti(node)"`.

## Value

An `"mrf.smooth"` object. For a single-margin
[`mgcv::ti()`](https://rdrr.io/pkg/mgcv/man/te.html) term, this is its
MRF margin, which contains the original penalty in `xt$penalty` when
supplied. The fitted tensor term holds the coefficient indices and the
rescaled fitting penalty.
