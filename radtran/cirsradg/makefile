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

PROGRAMS := CIRSdrvg_wave CIRSdrvg_wavePY
BINARIES := $(addprefix $(BIN)/,$(PROGRAMS))


FRECIPES = $(LIB)/libfrecipes.a

F_SOURCES= \
	check_limits.f \
	cirsrtfg_wave.f \
	cirsradg_wave.f \
	close_scat.f \
	get_kg.f \
	get_klblg.f \
	map2pro.f \
	map2xvec.f \
	noverlapg.f \
	noverlapg1.f \
	rankg.f \
	rankk.f \
	sort2g.f \
	adjustgrad.f \
	subpathg.f 

INCDIR = ../includes
INCLUDES = 

OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY = $(LIB)/cirsradg.a


# Target definitions

.PHONY: all clean touch lib bin

all: lib

clean:
	rm -rf $(OBJDIR)
	rm -f $(LIBRARY)
	rm -f $(BINARIES)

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


# ------------------------------------------------------------
# Executables
# ------------------------------------------------------------

$(BIN) :
	mkdir -p $(BIN)

bin : $(BINARIES)


SHARED_LINKABLES := $(LIB)/cirsrad.a $(LIB)/path.a $(LIB)/radtran.a $(LIB)/scatter.a \
	$(LIB)/rtm_util.a $(LIB)/spec_data.a $(LIB)/matrices.a $(LIB)/argparse.a

Source.CIRSdrvg_wave := cirsdrvg_wave.f
Linkables.CIRSdrvg_wave := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.CIRSdrvg_wavePY := cirsdrvg_wavePY.f
Linkables.CIRSdrvg_wavePY := $(LIBRARY) $(LIB)/lnemesis.a $(SHARED_LINKABLES) $(FRECIPES)

define PROGRAM_template
$(BIN)/$(1): $$(Source.$(1)) $$(Linkables.$(1)) | $(BIN)
	$$(FC) $$(FCFLAGS) -o $$@ $$(Source.$(1)) $$(Linkables.$(1))
endef

$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_template,$(program))))
