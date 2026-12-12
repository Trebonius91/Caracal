Source files that are not part of the Caracal build (not listed in
src/Makefile). They are kept here for reference only and are not
compiled. Moved here from src/ in December 2026:

 - build_spline2.f90:    subroutine build_spline2, variant of
                         build_spline (s values read from file); not called
 - interp_spline2.f90:   subroutine interp_spline2, variant of
                         interp_spline; not called
 - lm_func_mod.f90:      older variant of subroutine lm_function (same
                         name as in lm_function.f90, with wiggle scoring);
                         cannot be compiled together with lm_function.f90
 - number.f90:           function number (string to integer); not called
 - project_hess_int.f90: variant of subroutine project_hess (same name as
                         in project_hess.f90); cannot be compiled together
                         with project_hess.f90
 - qmdffopt.f90:         program qmdffopt (optimization of QMDFF
                         parameters with dimer structures), unfinished:
                         compiles, but does not link (calls the
                         non-existing subroutine "initial")
