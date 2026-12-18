Change_Point
============

Change Point Algorithm from Randy Gallistel rewritten in R for evaluating individual learning curves in behavioral experiments.

Download all the files and run the Compiler.R function to define the functions in the workspace.


Automated validation
--------------------

The `.github/workflows/r-validation.yml` workflow parses every tracked R source file on pushes and pull requests to `master`. This is a syntax check only; it does not establish statistical correctness or reproduce the published analysis. Add regression cases for the change-point algorithms before treating the workflow as a full test suite.
