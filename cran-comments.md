## Test environments

* Local Ubuntu 24.04, R 4.3.3, `R CMD check --as-cran` on the built tarball.
* GitHub Actions (rhub / win-builder style): macOS and Windows on R release, Ubuntu on R release and R devel. Each run is `R CMD check --as-cran`. The PDF manual is built in the local check. The GitHub Actions runs pass `--no-manual` because those runners do not carry a full TeX tree.

## R CMD check results

There were no ERRORs or WARNINGs.

The incoming-feasibility check reports one NOTE: this is a new submission.

Two further NOTEs appear only on this Ubuntu build of R, and not from the package:

* `unable to verify current time`. The clock check could not reach a time server from this machine.
* Compilation used `-mno-omit-leaf-frame-pointer`. Ubuntu's `Makeconf` puts that flag in `CXX17FLAGS`. `src/Makevars` does not set it. CRAN's toolchain does not add it, and the GitHub Actions R builds do not either.

The C++ specification check is OK. It prints the standard line that not all R platforms support C++17, which is what `SystemRequirements: C++17` asks for. The HTML version of the manual was checked with HTML Tidy and reported no problems.

Examples for every exported function finish in well under a second. The spelling word list is clean. `DESCRIPTION` cites Nepaul and Stern (2026) as `<doi:10.1017/pan.2026.10034>`. The project site, the article, and the replication-package URLs in `DESCRIPTION` resolve.

## Resubmission

This is a resubmission of version 0.1.0. It fixes the invalid file URIs in `README.md`. The links to `docs/attitudedyn_user_guide.pdf` and `python/docs/user_guide.md` are now absolute GitHub URLs. Those paths are listed in `.Rbuildignore` and are not in the package tarball.

The previous upload was not accepted because `License: MIT + file LICENSE` shipped the full MIT text in `LICENSE`, which `R CMD check` reported as `License stub is invalid DCF`. `LICENSE` is now the two-line stub:

    YEAR: 2026
    COPYRIGHT HOLDER: Gabriel Mihalache

The full MIT text is in `LICENSE.md` at the repository root. That file is listed in `.Rbuildignore` and is not included in the package tarball.

## Resubmission (version 0.1.1)

Thank you for the review. This resubmission addresses both points.

1. Reference format. The description now encloses only the year in parentheses: "The Nepaul-Stern Model of Attitude Stability and Constraint, Nepaul and Stern (2026) <doi:10.1017/pan.2026.10034>,".

2. Authors@R. `Authors@R` now lists every author, contributor and copyright holder with the appropriate roles:

* Gabriel Mihalache [aut, cre] is the author and maintainer of the package.
* Alecia Nepaul [ctb] and Steven Stern [ctb] are the authors of the Fortran replication package (Harvard Dataverse, <doi:10.7910/DVN/DUCHYS>) that the model recursion and likelihood in this package follow. They are listed as contributors.
* Frances Y. Kuo [ctb, cph] and Stephen Joe [ctb, cph] wrote the Sobol direction numbers (file new-joe-kuo-6.21201) used for the Sobol draws. The direction-number table in `src/core/src/sobol_polynomials.inc` comes from their data, and their BSD copyright notice and licence are kept in `src/core/src/draws.cpp` and reproduced in the new `inst/COPYRIGHTS`. They are listed as contributors and copyright holders.

The package contains no other code copied or derived from other authors. The Philox generator is written for this package from the published algorithm, and optimisation uses `stats::optim()`. The generated `Author` field lists the same people and roles.
