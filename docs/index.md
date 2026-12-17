# Change Point Analysis in R

This repository contains an R implementation of a change-point algorithm attributed in the project README to Randy Gallistel. It is intended for evaluating individual learning curves in behavioral experiments.

## Purpose and scope

Change-point analysis identifies a location in an ordered sequence where the pattern of observations changes. For individual learning curves, an estimated transition can help characterize when performance begins to differ from an earlier segment. The statistical meaning depends on the algorithm implementation, the selected test, and the measurement process.

This repository is a collection of R functions, not a Shiny application or a general-purpose time-series package.

## Load the functions

The compiler is tracked at `R_Code/Compiler.r`. From the repository root:

```r
source("R_Code/Compiler.r")
```

The filename's capitalization matters on case-sensitive file systems. The compiler sources component functions into the current R environment.

## Main analysis

The principal wrapper is `cp_wrapper()`. Its inputs distinguish discrete-trial observations from successive inter-event intervals and select the test used to compare candidate segments. See the [algorithm reference](algorithm-reference.md) for the documented signature, test codes, input format, and component functions.

A minimal file-based example is:

```r
cp_wrapper("my_observations.txt", isDiscrete = 1, test = 3, Crit = 1.3)
```

Use uncumulated observations in their original order. Do not pre-cumulate the input unless the function documentation explicitly requests it.

## Recommended analysis practice

- Preserve the original observation order; change-point methods depend on sequence.
- Plot the raw learning curve before interpreting an estimated transition.
- Record how each observation, session, and phase is defined.
- Select a test compatible with the measurement scale and its assumptions.
- Report the selected test, threshold, preprocessing, and any exclusions.
- Treat the result as an estimated transition, not proof of a causal effect.

## Test data and troubleshooting

The `Test_Data/` directory contains example text files. Use them to verify that the compiler loads and the wrapper executes in your R environment. For reproducibility issues, include the R version, exact source/analysis commands, a small non-sensitive example dataset, and the complete error or output.

## Technical references

- [Algorithm and function reference](algorithm-reference.md)
- [R source directory](https://github.com/mrhunsaker/Change_Point/tree/master/R_Code)
- [Example datasets](https://github.com/mrhunsaker/Change_Point/tree/master/Test_Data)
- [Repository README](https://github.com/mrhunsaker/Change_Point/blob/master/README.md)
