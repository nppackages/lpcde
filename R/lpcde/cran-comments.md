## Release summary

This update to lpcde 1.1.0 fixes the R-devel native routine registration
diagnostic. All .Call wrappers use registered symbols, and initialization
now requires symbol-based lookup.

The update also corrects the two local regressions, handling of ties,
multivariate derivatives, bandwidth selection, jackknife covariance and
uniform confidence bands. Both supplied and selected bandwidths now use
the sample standard deviation of each variable. NEWS and the manual
document numerical changes that can affect existing analyses.

## R CMD check results

Checked the 1.1.0 source archive on Ubuntu Linux x86_64.

* R 4.6.2, R CMD check --no-manual, 0 errors, 0 warnings, 0 notes.
* R-devel (2026-12-28 r91183), R CMD check --as-cran, 0 errors, 0 warnings, 0 notes.
  The native routine registration check passed.

## Reverse dependencies

The CRAN package index on 2026-12-29 listed no reverse dependencies
in Depends, Imports, LinkingTo, Suggests or Enhances.
