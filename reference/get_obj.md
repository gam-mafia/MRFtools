# Extract the object stored with an MRF penalty

Extract the object stored with an MRF penalty

## Usage

``` r
get_obj(object)

# S3 method for class 'mrf_config'
get_obj(object)

# S3 method for class 'mrf_penalty'
get_obj(object)
```

## Arguments

- object:

  an object of class `"mrf_penalty"` or `"mrf_config"`.

## Value

The object stored in the penalty configuration, or `NULL` if none was
stored. For `"prw2"`, `"cprw2"` and `"cprw2_d"` this is the sorted
numeric grid, including prediction locations supplied in `at_nodes`.
Each location appears once, including for `"cprw2_d"`, where
[`get_labels()`](https://gam-mafia.github.io/MRFtools/reference/get_labels.md)
also includes a second set of labels for derivatives.
