## Status

Not submitted. This file records the pre-submission checks (#84) for the
v1.0.0 submission, which follows the maintainer's sign-off (#85). The checks
are repeated on the release candidate, and this file is updated with their
results before it is used.

## Test environments

Version 0.8.2.9000, December 2026:

* Local: Windows 11, R 4.6.2, `R CMD check --as-cran --no-manual`.
* GitHub Actions, `R CMD check --as-cran --no-manual`: Windows and macOS
  (R 4.6.2); Ubuntu (R devel; R 4.6.2; R 4.5.3, oldrel-1; R 4.5.0, the
  minimum; R 4.6.2 without 'lavaan' and 'mmrm').

Version 0.8.0.9000, October 2026, to be repeated:

* win-builder: R-release (R 4.6.1), 1 note, whose causes in the package have
  been fixed. No result was received for R-devel.
* mac-builder: macOS (Apple M1), R 4.6.1 Patched, no notes.

## R CMD check results

GitHub Actions, at commit 767921b of December 23, 2026, without the CRAN
incoming checks: 0 errors | 0 warnings | 0 notes. To be repeated: the contrast
figures (#198) and the changes for #84 came later.

Local: 0 errors | 0 warnings | 2 notes. A third note, an import that the code
did not use, was fixed, and the package was checked again without its examples,
tests, and vignettes.

* CRAN incoming feasibility:
  * This is a new submission.
  * "Version contains large components" does not apply to a release version.
  * Two URLs at ojs.lib.ua.edu: the server's certificate expired on
    December 20, 2026. Both pages exist.
  * A URL at eric.ed.gov may be listed with "Connection was reset": the
    server resets a request now and then and answers the next one.
* Examples with CPU or elapsed time above 5 s: the computer was at full load
  with other programs. No example takes 5 s on GitHub Actions.

Not yet run: R's check of the HTML version of the manual, which
`--no-manual` leaves out. It is to be read in win-builder's log.

win-builder may also list "Engelenburg" as misspelled in DESCRIPTION. It is
the surname of the author of van Engelenburg (1999), cited there.

Tests that take long are skipped on CRAN. The other tests and the examples
exercise every exported function.
