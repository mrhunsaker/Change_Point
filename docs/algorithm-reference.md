# Change-point algorithm reference

The implementation is a collection of R functions in `R_Code/`. The main entry point is `cp_wrapper()`, which coordinates candidate change-point generation, statistical tests, plotting, and slope summaries.

## Load the implementation

From the repository root:

```r
setwd("path/to/Change_Point")
source("R_Code/Compiler.r")
```

The compiler sources the component functions into the current R environment. It is case-sensitive on many systems: the tracked filename is `Compiler.r`, not `Compiler.R`.

## Main entry point

```r
result <- cp_wrapper(Data, isDiscrete, test, Crit)
```

- `Data`: an uncumulated, ordered column of observations. For discrete-trial data, each row is one trial measurement. For continuous-time data, each row is a successive inter-event interval.
- `isDiscrete`: `1` for discrete-trial observations; `0` for successive real-valued intervals.
- `test`: statistical comparison used to evaluate candidate splits:
  - `1`: binomial/random-rate test (discrete counts must be integer-valued);
  - `2`: Kolmogorov–Smirnov comparison of distributions;
  - `3`: t-test comparison of means;
  - `4`: chi-square test (binary 0/1 data only; not valid for continuous intervals).
- `Crit`: decision threshold for the implementation's logit criterion. The source comments give approximately 1.3 to 6 as a typical range, corresponding roughly to increasingly stringent evidence thresholds.

If optional arguments are omitted, the wrapper may prompt interactively. For reproducible scripted analysis, pass all arguments explicitly.

## Input file format

The wrapper supports a text-file input path as well as an in-memory data object. The documented file format is tab-delimited ASCII text, one observation per line, with a `.txt` extension. Supply a quoted path when using a file. Data must be in uncumulated form; do not pre-cumulate it before passing it to the wrapper.

Example:

```r
# Example only: replace with a file containing your own observations.
cp_wrapper("my_observations.txt", isDiscrete = 1, test = 3, Crit = 1.3)
```

## Internal functions

| Function | Role |
|---|---|
| `cp_wrapper()` | Main coordinator; checks inputs, selects candidate-generation and test routines, and produces the cumulative-record visualization and slope summary. |
| `cpc()` | Generates candidate locations for continuous-time cumulative records from inter-event intervals. |
| `cpd()` | Generates candidate locations for discrete-trial cumulative records. |
| `cpt()` | Evaluates candidate splits with a t-test-based procedure. |
| `ks()` | Evaluates candidate splits using a Kolmogorov–Smirnov comparison. |
| `slopes()` | Converts change-point coordinates into stepwise segment slopes for plotting. |
| `chi2logit()`, `trun()`, `xstep()`, `ystep()`, `rrc()`, `rrd()` | Supporting test, transformation, and plotting routines sourced by the compiler. |

The component routines are implementation details; prefer calling `cp_wrapper()` for the complete analysis rather than calling them independently unless you are studying or extending the algorithm.

## Interpretation and validation

The output is an algorithmic estimate of changes in a cumulative record, not an automatic explanation of why behavior changed. Inspect the raw sequence and cumulative plot, verify that the selected test matches the measurement scale and distributional assumptions, and report the threshold and all analysis choices. The source contains legacy R idioms and statistical approximations; validate results against a known example before using them for consequential research conclusions.

## Repository examples

The `Test_Data/` folder contains six example text files. Use these to check that the compiler loads and the wrapper executes in your R environment. Do not assume example results generalize to a different measurement process.

[Source: Compiler.r](https://github.com/mrhunsaker/Change_Point/blob/master/R_Code/Compiler.r) · [Source: cp_wrapper.r](https://github.com/mrhunsaker/Change_Point/blob/master/R_Code/cp_wrapper.r) · [All R source files](https://github.com/mrhunsaker/Change_Point/tree/master/R_Code)