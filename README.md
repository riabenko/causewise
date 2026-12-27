# geoliftlocal

A local build of [causewise](https://github.com/causewise/causewise) 3.0.1, the
continuation of GeoLift, with a few changes built in:

- a faster choice of the ridge penalty, with the same results
- conformal intervals that don't end where the search for their ends stops
- block placebo intervals: `method = "block_placebo"`
- `DailyConfidenceIntervals = FALSE` skips the interval of each day to save time
- `scale_controls = TRUE` rescales the control markets to the test markets' size
  before fitting, against bias from shared growth
- markets with higher power rank first in `GeoLiftMarketSelection()`

Details are in [NEWS.md](NEWS.md). It has its own name, so it can be installed
beside causewise and GeoLift. Load only one of them per R session, because their
functions have the same names.

```r
library(geoliftlocal)

lift <- GeoLift(
  Y_id = "Y", data = geo_data, locations = c("chicago", "portland"),
  treatment_start_time = 91, treatment_end_time = 105,
  model = "Ridge", alpha = 0.05,
  ConfidenceIntervals = TRUE, method = "block_placebo"
)
```

To install it again after a change, run this in the folder that contains
`geoliftlocal`:

```bash
R CMD INSTALL geoliftlocal
```

causewise's own documentation is at [causewise.dev](https://causewise.dev).

## License and attribution

MIT, like causewise and GeoLift (© Meta Platforms, Inc. and its affiliates). The
original copyright notices are kept in the source code and in `inst/COPYRIGHTS`.
This is not an official version of either package.
