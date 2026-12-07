## Submission

This is a major update of cit, from 2.3.2 to 3.1.3. The changes are listed in NEWS.md. They include:

- new functions `cit.cox()` (survival outcomes) and `cit.effects()` (mediation effect estimates);
- new options in `cit.cp()` and `cit.bp()`;
- changed defaults, all documented in NEWS.md under "Changes in results".

The maintainer is unchanged. Mingzhi Ye is added as an author.

## Test environments

- local macOS 14 (aarch64), R 4.6.2: `R CMD check --as-cran`
- win-builder: R-devel (2026-11-17 r90926 ucrt) and R-release (4.6.2)
- macOS builder (mac.R-project.org): R 4.6.1 Patched, macOS 26.6 (aarch64)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are no reverse dependencies on CRAN.
