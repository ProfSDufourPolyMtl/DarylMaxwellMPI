# Jeu de compilateurs et emplacement des librairies pour DarylMaxwellMPI

# GNU
DARYL_F90 = /opt/mpigcc-3.0.4/bin/mpif90
DARYL_CC  = /opt/mpigcc-3.0.4/bin/mpicc

DARYL_F90FLAGS = -cpp -O2 -m64 -ffixed-form
DARYL_CCFLAGS  = -O2 -m64

# INTEL
# DARYL_F90 = ifort
# DARYL_CC  = icc

# DARYL_F90FLAGS = -cpp -O2 -m64 -FI
# DARYL_CCFLAGS  = -O2 -m64

# DEBUGGAGE
# DARYL_F90 = ifort
# DARYL_CC  = icc

# DARYL_F90FLAGS = -cpp -O2 -FI -m64 -assume realloc_lhs -check all -traceback -warn all -fstack-protector -assume protect_parens -#implicitnone -nofor-main
# DARYL_CCFLAGS  = -O2 -m64

# Chemin absolu pour les librairies

ANN_PATH     = /opt/ann_1.1.2
BLAS_PATH    = /opt/BLAS
LAPACK_PATH  = /opt/lapack-3.5.0
METIS_PATH   = /opt/metis-4.0.3
PARDISO_PATH = /opt/pardiso
MPI_PATH     = /opt/mpigcc-3.0.4

# Nom des librairies pour chaque chemin

ANN_LIB      = -L$(ANN_PATH)/lib/ -lANN
BLAS_LIB     = -L$(BLAS_PATH)/ -lblas
LAPACK_LIB   = -L$(LAPACK_PATH)/ -llapack
METIS_LIB    = -L$(METIS_PATH)/ -lmetis
PARDISO_LIB  = -L$(PARDISO_PATH)/ -lpardiso $(BLAS_LIB) $(LAPACK_LIB) -lgfortran -fopenmp -lpthread -lm
MPI_LIB      = -L$(MPI_PATH)/lib/ -lmpichf90
