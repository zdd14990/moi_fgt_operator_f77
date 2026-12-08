# Standalone Makefile for moi_fgt_operator_f77 (pure fixed-form .f + allocatable)
# Zero modules, zero .mod files, zero external BLAS/LAPACK/C/Python dependencies.

FC = gfortran
AR = ar
FFLAGS = -O3 -std=legacy -fallow-argument-mismatch -w

ifeq ($(OS),Windows_NT)
  EXE = .exe
  LDFLAGS = -Wl,--stack,67108864
else
  EXE =
  UNAME_S := $(shell uname -s)
  ifeq ($(UNAME_S),Darwin)
    LDFLAGS = -Wl,-stack_size,0x2000000
  else
    LDFLAGS =
  endif
endif

COM = src/common
BFGT = src/bfgt
MOI = src/moi

COMOBJS = \
	$(COM)/prini_new.o \
	$(COM)/cumsum.o \
	$(COM)/fmmcommon2d.o \
	$(COM)/pts_tree_nd.o \
	$(COM)/tree_routs_nd.o \
	$(COM)/besseljs3d.o \
	$(COM)/legeexps.o \
	$(COM)/chebexps.o \
	$(COM)/polytens.o \
	$(COM)/voltab2d.o \
	$(COM)/voltab3d.o \
	$(COM)/tree_data_routs_nd.o \
	$(COM)/tensor_prod_routs_nd.o \
	$(COM)/lapack_f77.o \
	$(COM)/blas_f77_bridge.o \
	$(COM)/tree_vol_coeffs_nd.o \
	$(COM)/fgtterms.o

BFGTOBJS = \
	$(BFGT)/boxfgt.o \
	$(BFGT)/boxfgt_target.o \
	$(BFGT)/bfgt_volrouts.o \
	$(BFGT)/bfgt_pwrouts.o \
	$(BFGT)/bfgt_local.o

MOIOBJS = \
	$(MOI)/moi_tree2d.o \
	$(MOI)/moi_boxfgt2d.o

OBJS = $(COMOBJS) $(BFGTOBJS) $(MOIOBJS)
STATICLIB = libmoi_boxfgt.a
TEST_BIN = test_moi_boxfgt2d$(EXE)

.PHONY: all lib test clean

all: lib $(TEST_BIN)

lib: $(STATICLIB)

$(STATICLIB): $(OBJS)
	$(AR) rcs $(STATICLIB) $(OBJS)

%.o: %.f
	$(FC) $(FFLAGS) -c $< -o $@

$(TEST_BIN): test/test_moi_boxfgt2d.o $(STATICLIB)
	$(FC) $(FFLAGS) test/test_moi_boxfgt2d.o $(STATICLIB) $(LDFLAGS) -o $(TEST_BIN)

test: $(TEST_BIN)
	./$(TEST_BIN)

clean:
	rm -f $(COM)/*.o $(BFGT)/*.o $(MOI)/*.o test/*.o $(STATICLIB) $(TEST_BIN)
