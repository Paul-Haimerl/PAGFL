# PAGFL v. 1.2.0

## Resubmission

This version fixes the UndefinedBehaviorSanitizer error reported on M1-SAN (`PAGFL-package.cpp:3300:28: runtime error: inf is outside the range of representable values of type 'unsigned int'`). An exactly zero ADMM residual made the convergence ratio infinite before it was converted to an unsigned integer. The same pattern in a second routine and an empty-matrix column access found during a clang ASan/UBSan run of the full test suite are also fixed. The full test suite now runs cleanly under clang ASan/UBSan.

## R CMD check results

0 errors \| 0 warnings \| 0 notes

## Github CI tests passed:

-   windows-latest (devel)
-   windows-latest (oldrel)
-   windows-latest (release)
-   macOS-latest (release)
-   ubuntu-latest (devel)
-   ubuntu-latest (oldrel-1)
-   ubuntu-latest (release)

## Unit-test coverage

94.7%
