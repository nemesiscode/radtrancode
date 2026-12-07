#############################
# Input Variable Validation #
#############################


## Default Variable Values ##
# Variables assigned with `?=` only use the stated value if they are
# not already present in the environment. Either as environment variables
# or set during the call to `make`

LIB ?= ../../build/lib
BIN ?= ../../build/bin
RADSRC ?= ../../radtran


## Required Variables ##

ifeq ($(strip $(FCOMP)),)
$(error Variable 'FCOMP' holds the fortran compiler to be used. It must be set as an environment variable, or as a variable during the call to `make`)
endif


## Suggested Variables ##

ifeq ($(strip $(FCFLAGS1)),)
$(warning Variable 'FCFLAGS1' holds flags used by the fortran compiler (not shared with FOVGreg). It is currently unset or empty.)
endif

ifeq ($(strip $(STATIC_FLAG)),)
$(warning Variable 'STATIC_FLAG' holds flags used by the fortran compiler (shared with FOVGreg). It is currently unset or empty.)
endif


##########################
# Set Compiler and Flags #
##########################

FC      = $(FCOMP)
FCFLAGS = $(FCFLAGS1) $(STATIC_FLAG)

AR      = ar
RANLIB  = ranlib
ARFLAGS = rcs

OBJDIR  = obj

F_SOURCES = \
	dadd_mat.f \
	dludcmp.f \
	dlubksb.f \
	dmatinv.f \
	dmult_mat.f \
	dgaussj.f \
	gaussj.f \
	dinvertm.f \
	dcholdc.f \
	dcholsl.f \
	dludcmp1.f \
	gaussjd.f \
	dinvmarq.f \
	dmult_vec.f

INCDIR = ../includes
INCLUDES = $(INCDIR)/arrdef.f

OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY = $(LIB)/matrices.a

# Target definitions

.PHONY: all clean touch lib bin

all: lib

clean:
	rm -rf $(OBJDIR)
	rm -f $(LIBRARY)

touch:
	touch $(F_SOURCES)

$(LIB):
	mkdir -p $(LIB)

lib: $(LIBRARY)

$(OBJDIR) :
	mkdir -p $(OBJDIR)

# Compile each file individually
$(OBJDIR)/%.o: %.f $(INCLUDES) | $(OBJDIR)
	$(FC) $(FCFLAGS) -c $< -o $@

# Pack them into the library
$(LIBRARY): $(OBJ) | $(LIB)
	$(AR) $(ARFLAGS) $@ $^

