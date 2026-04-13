#!/bin/bash

INCLUDE_PATH=/opt/homebrew/opt/hdf5/include
LIBRARY_PATH=/opt/homebrew/opt/hdf5/lib

hermi=hermite_polynomial.f90
main=chi_ijk.f90

gfortran params.f90 tools.f90 \
       utils.f90 ${hermi} ${main} \
      -I$INCLUDE_PATH -L$LIBRARY_PATH\
      -lhdf5 -lhdf5_fortran -g -fcheck=all -Wall -fbacktrace 2> error.log

./a.out

rm a.out
rm **.mod
