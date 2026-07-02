#!/bin/bash

module reset
module load NRIS/GPU

# Compiler + MPI stack
module load gompi/2024a

# Libraries matching this stack
module load FFTW/3.3.10-GCC-13.3.0
module load HDF5/1.14.5-gompi-2024a
module load GSL/2.8-GCC-13.3.0
module load CFITSIO/4.4.1-GCCcore-13.3.0

#module list