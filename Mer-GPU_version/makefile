# programming environment
COMPILER := nvcc

# MPI include flags from the currently loaded gompi/OpenMPI module
# Important: evaluate this only inside the Olivia ARM/accel shell.
MPI_INCLUDE = $(shell mpic++ --showme:compile)

# CUDA library directory on Olivia Grace-Hopper/SBSA
CUDA_LIBDIR := $(EBROOTCUDA)/targets/sbsa-linux/lib

# local installs: CFITSIO and HEALPix built manually on Olivia/aarch64
CFITSIO_DIR := $(HOME)/software/cfitsio
HEALPIX_DIR := $(HOME)/software/Healpix_3.83

INCLUDE = \
	-I. \
	$(MPI_INCLUDE) \
	-I$(EBROOTHDF5)/include \
	-I$(EBROOTGSL)/include \
	-I$(EBROOTFFTW)/include \
	-I$(EBROOTCUDA)/include \
	-I$(CFITSIO_DIR)/include \
	-I$(HEALPIX_DIR)/include \
	-I$(HEALPIX_DIR)/include/healpix_cxx \
	-I$(HEALPIX_DIR)/include/libsharp \
	-I../LATfield2 \
	-I../hiclass_new/include

LIB := \
	-L$(EBROOTHDF5)/lib \
	-L$(EBROOTGSL)/lib \
	-L$(EBROOTFFTW)/lib \
	-L$(CUDA_LIBDIR) \
	-L$(CFITSIO_DIR)/lib \
	-L$(HEALPIX_DIR)/lib \
	-L../hiclass_new \
	-lclass \
	-lhdf5 \
	-lgsl \
	-lgslcblas \
	-lfftw3 \
	-lcufft \
	-lchealpix \
	-lcfitsio \
	-lm

HPXCXXLIB := -lhealpix_cxx -lsharp -lcfitsio

# target and source
EXEC         := gevolution
SOURCE       := main.cu
HEADERS      := $(wildcard *.hpp)

# mandatory compiler settings (LATfield2)
DLATFIELD2   := -DFFT3D -DHDF5

# optional compiler settings (LATfield2)
DLATFIELD2   += -DH5_HAVE_PARALLEL
#DLATFIELD2   += -DEXTERNAL_IO # enables I/O server (use with care)
#DLATFIELD2   += -DSINGLE      # switches to single precision, use LIB -lfftw3f

# optional compiler settings (gevolution)
DGEVOLUTION  := -DPHINONLINEAR
DGEVOLUTION  += -DBENCHMARK
DGEVOLUTION  += -DEXACT_OUTPUT_REDSHIFTS
#DGEVOLUTION  += -DVELOCITY      # enables velocity field utilities
DGEVOLUTION  += -DCOLORTERMINAL
#DGEVOLUTION  += -DCHECK_B
DGEVOLUTION  += -DHAVE_CLASS -DHAVE_HICLASS_BG    # requires LIB -lclass
DGEVOLUTION  += -DHAVE_HEALPIX  # requires LIB -lchealpix
DGEVOLUTION  += -DGRADIENT_ORDER=1
#DGEVOLUTION  += -DDEBUG_ALIGNMENT

# further compiler options
OPT          := -O2 -std=c++17 -g -ccbin mpic++ -arch=sm_90 --extended-lambda -Xcompiler -fopenmp

$(EXEC): $(SOURCE) $(HEADERS) makefile
	$(COMPILER) $< -o $@ $(OPT) $(DLATFIELD2) $(DGEVOLUTION) $(INCLUDE) $(LIB)

unit-tests: unit_tests.cu $(HEADERS) makefile
	$(COMPILER) $< -o $@ $(OPT) $(DLATFIELD2) $(DGEVOLUTION) $(INCLUDE) $(LIB) -DGADGET_LENGTH_CONVERSION=1 -DGADGET_VELOCITY_CONVERSION=1
	
lccat: lccat.cpp
	$(COMPILER) $< -o $@ $(OPT) $(DGEVOLUTION) $(INCLUDE)
	
lcmap: lcmap.cpp
	$(COMPILER) $< -o $@ $(OPT) $(DGEVOLUTION) $(INCLUDE) $(LIB) $(HPXCXXLIB)

run-tests: unit-tests
	rm -f test_output_*
	srun -N 1 -n 4 -C gpu -A sm97 --time=5:00 --partition=debug ./unit-tests -n 2 -m 2 -Ngrid 128 -Npcl 2097152 -bench 8


# makefile for Olivia
olivia:
	srun --account=nn12015k \
	     --partition=accel \
	     --gpus=0 \
	     --mem=8G \
	     --time=00:10:00 \
	     bash -lc 'cd $$HOME/Mercury/Mer-GPU_version && source ./modules.sh && make clean && make'

WORKDIR := /cluster/work/projects/nn12015k/testing_mer
LOGDIR  := $(WORKDIR)/logs

run:
	mkdir -p $(WORKDIR) $(LOGDIR)
	rsync -av ./$(EXEC) ./gpu-bind.sh $(WORKDIR)/.
	LOGFILE="$(LOGDIR)/run_$$(date +%Y%m%d_%H%M%S).log"; \
	echo "Saving output to $$LOGFILE"; \
	srun -N 1 -n 4 --cpus-per-task=8 \
	     --account=nn12015k \
	     --partition=accel \
	     --gpus-per-node=4 \
	     --time=00:10:00 \
	     --mem=8G \
	     --cpu-bind=cores \
	     bash -lc 'source $$HOME/Mercury/Mer-GPU_version/modules.sh && export LD_LIBRARY_PATH=$$EBROOTHDF5/lib:$$EBROOTGSL/lib:$$EBROOTFFTW/lib:$$EBROOTCUDA/targets/sbsa-linux/lib:$$HOME/software/cfitsio/lib:$$HOME/software/Healpix_3.83/lib:$$LD_LIBRARY_PATH && export OMP_NUM_THREADS=8 && export OMP_PLACES=cores && cd $(WORKDIR) && if [ "$${SLURM_PROCID:-0}" = "0" ]; then /usr/bin/time -f "\nreal\t%E\nuser\t%U\nsys\t%S" ./gpu-bind.sh ./$(EXEC) -n 2 -m 2 -s ./test.ini; else ./gpu-bind.sh ./$(EXEC) -n 2 -m 2 -s ./test.ini; fi' \
	     2>&1 | tee "$$LOGFILE"


profile: $(EXEC)
	mkdir -p $(WORKDIR)
	rsync -av ./$(EXEC) ./gpu-bind.sh ./nsys_wrapper.sh $(WORKDIR)/.
	srun -N 16 -n 64 --cpus-per-task=72 \
	     --account=nn12015k \
	     --partition=accel \
	     --gpus-per-node=4 \
	     --time=00:40:00 \
	     --cpu-bind=cores \
	     bash -lc 'source $$HOME/Mercury/Mer-GPU_version/modules.sh && export LD_LIBRARY_PATH=$$EBROOTHDF5/lib:$$EBROOTGSL/lib:$$EBROOTFFTW/lib:$$EBROOTCUDA/targets/sbsa-linux/lib:$$HOME/software/cfitsio/lib:$$HOME/software/Healpix_3.83/lib:$$LD_LIBRARY_PATH && export OMP_NUM_THREADS=72 && export OMP_PLACES=cores && cd $(WORKDIR) && ./gpu-bind.sh ./nsys_wrapper.sh ./$(EXEC) -n 8 -m 8 -s ./test.ini'


brun: $(EXEC)
	mkdir -p $(WORKDIR) $(LOGDIR)
	rsync -av ./$(EXEC) ./gpu-bind.sh $(WORKDIR)/.
	LOGFILE="$(LOGDIR)/brun_$$(date +%Y%m%d_%H%M%S).log"; \
	echo "Saving output to $$LOGFILE"; \
	srun -N 16 -n 64 --cpus-per-task=8 \
	     --account=nn12015k \
	     --partition=accel \
	     --gpus-per-node=4 \
	     --time=01:00:00 \
	     --mem=256G \
	     --cpu-bind=cores \
	     bash -lc 'source $$HOME/Mercury/Mer-GPU_version/modules.sh && export LD_LIBRARY_PATH=$$EBROOTHDF5/lib:$$EBROOTGSL/lib:$$EBROOTFFTW/lib:$$EBROOTCUDA/targets/sbsa-linux/lib:$$HOME/software/cfitsio/lib:$$HOME/software/Healpix_3.83/lib:$$LD_LIBRARY_PATH && export OMP_NUM_THREADS=8 && export OMP_PLACES=cores && cd $(WORKDIR) && if [ "$${SLURM_PROCID:-0}" = "0" ]; then /usr/bin/time -f "\nreal\t%E\nuser\t%U\nsys\t%S" ./gpu-bind.sh ./$(EXEC) -n 8 -m 8 -s ./test.ini; else ./gpu-bind.sh ./$(EXEC) -n 8 -m 8 -s ./test.ini; fi' \
	     2>&1 | tee "$$LOGFILE"
clean:
	-rm -f $(EXEC) lccat lcmap unit-tests



###   Small test settings

# run:
# 	mkdir -p $(WORKDIR)
# 	rsync -av ./$(EXEC) ./gpu-bind.sh $(WORKDIR)/.
# 	srun -N 1 -n 4 --cpus-per-task=72 \
# 	     --account=nn12015k \
# 	     --partition=accel \
# 	     --gpus-per-node=4 \
# 	     --time=00:10:00 \
# 	     --mem=256G \
# 	     --cpu-bind=cores \
# 	     bash -lc 'source $$HOME/Mercury/Mer-GPU_version/modules.sh && export LD_LIBRARY_PATH=$$EBROOTHDF5/lib:$$EBROOTGSL/lib:$$EBROOTFFTW/lib:$$EBROOTCUDA/targets/sbsa-linux/lib:$$HOME/software/cfitsio/lib:$$HOME/software/Healpix_3.83/lib:$$LD_LIBRARY_PATH && export OMP_NUM_THREADS=8 && export OMP_PLACES=cores && cd $(WORKDIR) && ./gpu-bind.sh ./$(EXEC) -n 2 -m 2 -s ./test.ini'