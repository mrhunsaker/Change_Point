# Change Point Analysis in R

This repository contains an R implementation of the change-point algorithm attributed in the project README to Randy Gallistel. It is intended for evaluating individual learning curves in behavioral experiments.

## Purpose

Change-point analysis identifies a point in an ordered sequence at which the pattern of observations changes. In an individual learning-curve context, the estimated transition can help characterize when performance begins to differ from the earlier phase. The exact statistical interpretation depends on the algorithm implementation and the assumptions of the underlying method.

This repository is a collection of R functions, not a Shiny application or a general-purpose time-series package.

## Load the functions

The compiler is tracked at `R_Code/Compiler.r`. From the repository root, source it to load the component functions into the current R workspace.

```r
# Set the working directory to the downloaded repository folder,
# then run the project compiler script.
source("R_Code/Compiler.r")
```

After sourcing the compiler, inspect the functions made available in the workspace and follow their argument conventions in the source comments and examples. This documentation does not invent function names or parameter meanings that are not specified in the repository's short README.

## Recommended analysis practice

- Preserve the original observation order; change-point methods depend on sequence.
- Plot the raw learning curve before interpreting an estimated transition.
- Record the definition of each observation, phase, and session.
- Check that the data structure and scale match the assumptions of the implementation.
- Report the algorithm and any preprocessing decisions alongside the estimated change point.
- Avoid treating a detected transition as proof of a causal effect without an appropriate experimental design.

## Source and questions

The implementation and current instructions are in the [GitHub repository](https://github.com/mrhunsaker/Change_Point). For questions or reproducibility issues, include a small example dataset, the R version, the exact commands used, and the resulting output or error.

## Technical reference

- [Algorithm and function reference](algorithm-reference.md)
- [R source directory](https://github.com/mrhunsaker/Change_Point/tree/master/R_Code)
- [Example datasets](https://github.com/mrhunsaker/Change_Point/tree/master/Test_Data)


## Technical reference

- [Algorithm and function reference](algorithm-reference.md)
- [R source directory](https://github.com/mrhunsaker/Change_Point/tree/master/R_Code)
- [Example datasets](https://github.com/mrhunsaker/Change_Point/tree/master/Test_Data)
