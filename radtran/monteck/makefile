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

PROGRAMS := Monteck Testnewpath
BINARIES := $(addprefix $(BIN)/,$(PROGRAMS))


FRECIPES = $(LIB)/libfrecipes.a


F_SOURCES = \
	arctan.f \
	calcalt.f \
	deflect.f \
	gentabsck.f \
	gentabsck1.f \
	gethg.f \
	hitsun.f \
	henyeymc.f \
	interphg.f \
	modvec.f \
	newpath.f \
	taupath.f \
	phasprob.f \
	readdust.f \
	readprof.f \
	mcphotonck.f \
	calctaugrad.f \
	odpath.f \
	interp_pt.f \
	radclose.f \
	hitsphere.f \
	intpath.f \
	yrotate.f

INCDIR= ../includes
INCLUDES= 

OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY = $(LIB)/monteck.a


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




SHARED_LINKABLES := $(LIB)/path.a $(LIB)/radtran.a $(LIB)/cirsrad.a $(LIB)/scatter.a \
	$(LIB)/rtm_util.a $(LIB)/argparse.a

Source.Monteck := monteck.f
Linkables.Monteck := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.Testnewpath := testnewpath.f
Linkables.Testnewpath := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

define PROGRAM_template
$(BIN)/$(1): $$(Source.$(1)) $$(Linkables.$(1)) | $(BIN)
	$$(FC) $$(FCFLAGS) -o $$@ $$(Source.$(1)) $$(Linkables.$(1))
endef

$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_template,$(program))))


