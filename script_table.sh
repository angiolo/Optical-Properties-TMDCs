#!/bin/bash

main=create_table_omp.f90

INCLUDE_PATH=/opt/homebrew/opt/hdf5/include
LIBRARY_PATH=/opt/homebrew/opt/hdf5/lib

gfortran utils.f90 params.f90\
         tools.f90 hamiltonian.f90 matrix_element.f90\
         ${main} -I$INCLUDE_PATH -L$LIBRARY_PATH\
         -lhdf5 -lhdf5_fortran -framework Accelerate\
         -g -fcheck=all -Wall -fbacktrace 2> logfile

./a.out
