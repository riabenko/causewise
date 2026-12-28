# geoliftlocal

A modified version of [causewise](https://github.com/causewise/causewise) 3.0.1,
the continuation of GeoLift by its original author. This repository is a fork of
causewise; its `main` branch holds the package below, not the original.

It has the same functions and arguments as causewise, with these changes:

- a faster choice of the ridge penalty, with the same results
- conformal intervals that don't end where the search for their ends stops
- block placebo intervals with an AR(1) model of the errors:
  `method = "block_placebo"`
- `DailyConfidenceIntervals = FALSE` skips the interval of each day to save time
- `scale_controls = TRUE` rescales the control markets to the test markets' size
  before fitting, against bias from shared growth; on by default with
  `method = "block_placebo"`
- markets with higher power rank first in `GeoLiftMarketSelection()`

Details are in [NEWS.md](NEWS.md). The package is called geoliftlocal, not
causewise, so both can be installed. Load only one of them per R session, because
their functions have the same names.

## Installation

```r
install.packages("remotes")
remotes::install_github("riabenko/causewise")
```

It has some C++ code, so installing it needs a compiler: Xcode's command line
tools on a Mac, Rtools on Windows. From a clone of this repository, run
`R CMD INSTALL .` instead.

## Example

```r
library(geoliftlocal)

lift <- GeoLift(
  Y_id = "Y", data = geo_data, locations = c("chicago", "portland"),
  treatment_start_time = 91, treatment_end_time = 105,
  model = "Ridge", alpha = 0.05,
  ConfidenceIntervals = TRUE, method = "block_placebo"
)
```

causewise's own documentation is at [causewise.dev](https://causewise.dev).

## License and attribution

MIT, like causewise and GeoLift (© Meta Platforms, Inc. and its affiliates). The
original copyright notices are kept in the source code and in `inst/COPYRIGHTS`.
causewise and GeoLift were created by Arturo Esquerra; all authors are listed in
[DESCRIPTION](DESCRIPTION).

This is not an official version of either package. It is maintained by Evgeniy
([@riabenko](https://github.com/riabenko)), so please don't report its problems to
the authors of causewise or GeoLift.
