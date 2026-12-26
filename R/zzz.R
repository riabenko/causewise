# Copyright (c) 2026 causewise authors.
# This source code is licensed under the MIT license found in the
# LICENSE file in the root directory of this source tree.

.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    pkgname, " ", utils::packageVersion(pkgname),
    ": a local build of causewise 3.0.1 (GeoLift) with extra fixes, see ",
    "news(package = \"", pkgname, "\")."
  )
}
