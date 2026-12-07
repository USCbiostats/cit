# cit: Causal Inference Test

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24952763.svg)](https://doi.org/10.5281/zenodo.24952763)

The causal inference test (CIT) is a hypothesis test for mediation: whether a
potential mediator G (for example gene expression or DNA methylation) carries
part of a known causal effect of an instrumental variable L (for example a DNA
variant) on an outcome T. It returns a p-value, the maximum of the p-values for
its component conditions (an intersection-union test), and permutation-based FDR
values with confidence intervals when many tests are run.

* `cit.cp()` continuous outcome, `cit.bp()` binary outcome, `cit.cox()` survival outcome
* one mediator or several tested jointly; covariates for the outcome (`CT`) and mediator (`CG`) models
* `robust = TRUE` (CIT v2) prevents a pair from being called causal in both directions;
  recommended when reverse causation is a concern
* `fdr.cit()` for permutation-based q-values across many tests

## Installation

```r
# CRAN release (2.3.2)
install.packages("cit")
# development version
remotes::install_github("USCbiostats/cit")
# a specific GitHub release
remotes::install_github("USCbiostats/cit@v3.1.2")
```

## Citing cit

Releases on GitHub are archived on Zenodo. To cite the software, use the DOI of the release you used,
for example

Millstein J, Ye M (2026). cit: Causal Inference Test, version 3.1.2. Zenodo.
[doi:10.5281/zenodo.24952764](https://doi.org/10.5281/zenodo.24952764)

The DOI [10.5281/zenodo.24952763](https://doi.org/10.5281/zenodo.24952763) covers all releases
and resolves to the latest. `citation("cit")` also lists the papers below.

## References

Millstein J, Chen GK, Breton CV (2016). cit: hypothesis testing software for mediation
analysis in genomic applications. *Bioinformatics* 32(15):2364-2365.

Millstein J, Zhang B, Zhu J, Schadt EE (2009). Disentangling molecular relationships with
a causal inference test. *BMC Genetics* 10:23.
