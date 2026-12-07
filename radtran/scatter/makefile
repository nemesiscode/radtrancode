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

PROGRAMS := Makephase Normxsc Readphase Testray Test_pmat6 Testsubfithg
BINARIES := $(addprefix $(BIN)/,$(PROGRAMS))


FRECIPES = $(LIB)/libfrecipes.a

F_SOURCES = \
	abend.f \
	add.f \
	addp.f \
	calc_pmat6.f \
	double1.f \
	dmie.f \
	dmiess.f \
	get_hg.f \
	get_theta.f \
	get_input.f \
	get_xsecA.f \
	hansen.f \
	henyey.f \
	fluxint.f \
	fluxintf.f \
	fluxintsolA.f \
	hgaverage.f \
	hgaveragelimb.f \
	subhgphas.f \
	locate.f \
	idown.f \
	interp_phase.f \
	iup.f \
	kk_new_sub.f \
	matinv8.f \
	matrices.f \
	miescat.f \
	mrqmin.f \
	mrqcof.f \
	mrqminl.f \
	mrqcofl.f \
	phase1.f \
	phasint2.f \
	rayleigha.f \
	rayleighj.f \
	rayleighls.f \
	ramanh2.f \
	raman_wallace_srom.f \
	calc_raman.f \
	rayleighv.f \
	rayleighv_ignatiev.f \
	read_hg.f \
	read_xsc.f \
	readphlay.f \
	refice.f \
	refindex.f \
	scloud8.f \
	scloud11wave.f \
	scloud12wave.f \
	scloud12wavex.f \
	scloud11flux.f \
	scloud11fluxA.f \
	subfithgm.f \
	modmakephase.f \
	ramanxsec.f \
	ramanjsource.f \
	deltaipol.f

INCDIR = ../includes
INCLUDES = 

OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY = $(LIB)/scatter.a

# Target definitions

.PHONY: all clean touch lib 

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



SHARED_LINKABLES := $(LIB)/rtm_util.a $(LIB)/path.a $(LIB)/argparse.a

Source.Makephase := makephase.f
Linkables.Makephase := $(LIBRARY) $(LIB)/rtm_util.a $(LIB)/argparse.a $(FRECIPES)

Source.Normxsc := normxsc.f
Linkables.Normxsc := $(LIBRARY) $(LIB)/rtm_util.a $(LIB)/argparse.a

Source.Readphase := readphase.f
Linkables.Readphase := $(LIBRARY) $(LIB)/rtm_util.a $(LIB)/argparse.a $(FRECIPES)

Source.Testray := testray.f
Linkables.Testray := $(LIBRARY) $(LIB)/rtm_util.a $(LIB)/argparse.a $(FRECIPES)

Source.Test_pmat6 := test_pmat6.f
Linkables.Test_pmat6 := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.Testsubfithg := testsubfithg.f
Linkables.Testsubfithg := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

define PROGRAM_template
$(BIN)/$(1): $$(Source.$(1)) $$(Linkables.$(1)) | $(BIN)
	$$(FC) $$(FCFLAGS) -o $$@ $$(Source.$(1)) $$(Linkables.$(1))
endef

$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_template,$(program))))






