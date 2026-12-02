# spatbiome 0.1.1

- Added the `alternative` argument to `ARShift()` for testing co-clustering
  (`"clustering"`, the default), avoidance (`"segregation"`), or either
  (`"two.sided"`). `"greater"` and `"less"` remain accepted as aliases for
  `"clustering"` and `"segregation"`, respectively.
- Reduced the default number of random shifts in `ARShift()` from 999 to 499.
- Updated the package description to use “Area-corrected Random Shift” and
  clarified that the inhomogeneous cross-K option (`type = "inhom"`) is
  experimental and was outside the scope of the manuscript.
- Removed a duplicate internal function for generating a random shift.
- Added the manuscript's spatial association test script, streamlined the
  manuscript simulation scripts, and listed `mcprogress` in `Suggests`.
  The example simulation script now uses `system.file()` to locate
  `datagen.R` in the installed package.
- Changed the README examples to use two workers instead of five and
  regenerated their figures.
