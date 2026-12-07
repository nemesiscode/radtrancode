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

PROGRAMS := Dust_profile Nemesisprofile Parah2_profile Mod_profile Path Profile \
	Interp_prf Convert_prf Write_path
BINARIES := $(addprefix $(BIN)/,$(PROGRAMS))


F_SOURCES = \
	addgas.f \
	atm.f \
	atmg.f \
	cell.f \
	cloudlayer.f \
	complayer.f \
	ncomplayer.f \
	ncomplayerA.f \
	ncomplayerB.f \
	cubint.f \
	layer.f \
	layerg.f \
	mewlayer.f \
	muselayer.f \
	newgrav.f \
	newlayer.f \
	uranlayer.f \
	rdmod.f \
	rddmod.f \
	rdamform.f \
	read_grav.f \
	reflatm.f \
	rfpmod.f \
	rfcmod.f \
	sngatm.f \
	verint.f \
	verint_dp.f \
	verintg.f \
	calcmolwt.f \
	adjustvmr.f \
	wrlbld.f \
	XhydrostatP.f \
	XhydrostatH.f \
	deflectray.f \
	findnear.f \
	quadsolve.f \
	sphintercept.f \
	sproduct.f \
	traceray.f \
	raystart.f

INCDIR = ../includes
INCLUDES= $(INCDIR)/pathcom.f $(INCDIR)/laycom.f $(INCDIR)/laygrad.f \
	$(INCDIR)/arrdef.f

OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY= $(LIB)/path.a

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


SHARED_LINKABLES_1 := $(LIB)/radtran.a $(LIB)/spec_data.a $(LIB)/rtm_util.a $(LIB)/argparse.a

SHARED_LINKABLES_2 := $(LIB)/rtm_util.a $(LIB)/argparse.a

Source.Dust_profile := dust_profile.f
Linkables.Dust_profile := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Nemesisprofile := nemesisprofile.f
Linkables.Nemesisprofile := $(LIBRARY) $(LIB)/rtm_util.a $(LIB)/argparse.a

Source.Parah2_profile := parah2_profile.f
Linkables.Parah2_profile := $(LIBRARY) $(LIB)/ciatable.a $(SHARED_LINKABLES_2)

Source.Mod_profile := mod_profile.f
Linkables.Mod_profile := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Path := path.f
Linkables.Path := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Profile := profile.f
Linkables.Profile := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Interp_prf := interp_prf.f
Linkables.Interp_prf := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Convert_prf := convert_prf.f
Linkables.Convert_prf := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Write_path := write_path.f
Linkables.Write_path := $(LIBRARY) $(SHARED_LINKABLES_2)

define PROGRAM_template
$(BIN)/$(1): $$(Source.$(1)) $$(Linkables.$(1)) | $(BIN)
	$$(FC) $$(FCFLAGS) -o $$@ $$(Source.$(1)) $$(Linkables.$(1))
endef

$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_template,$(program))))









