#############################
# Input Variable Validation #
#############################


## Default Variable Values ##
# Variables assigned with `?=` only use the stated value if they are
# not already present in the environment. Either as environment variables
# or set during the call to `make`

LIB ?= ../build/lib
BIN ?= ../build/bin
RADSRC ?= ../radtran


## Required Variables ##

ifeq ($(strip $(FCOMP)),)
$(error Variable 'FCOMP' holds the fortran compiler to be used. It must be set as an environment variable, or as a variable during the call to `make`)
endif


## Suggested Variables ##

ifeq ($(strip $(FCFLAGS1_FOVGREG)),)
$(warning Variable 'FCFLAGS1_FOVGREG' holds flags used by the fortran compiler (not shared outside FOVGreg). It is currently unset or empty.)
endif

ifeq ($(strip $(STATIC_FLAG)),)
$(warning Variable 'STATIC_FLAG' holds flags used by the fortran compiler (shared outside FOVGreg). It is currently unset or empty.)
endif


##########################
# Set Compiler and Flags #
##########################

FC      = $(FCOMP)
FCFLAGS = $(FCFLAGS1_FOVGREG) $(STATIC_FLAG)

AR      = ar
RANLIB  = ranlib
ARFLAGS = rcs

OBJDIR  = obj

PROGRAMS := Test_driver_FOV_nick_pos Outputfov
BINARIES := $(addprefix $(BIN)/,$(PROGRAMS))

F_SOURCES = \
	FOV_ReadIn.f \
	FOV_Rotation.f \
	verint.f \
	computeFOVgreg.f

OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY = $(LIB)/lgregfov.a

# target definitions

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


SHARED_LINKABLES := $(LIB)/rtm_util.a $(LIB)/argparse.a

Source.Test_driver_FOV_nick_pos := test_driver_FOV_nick_pos.f
Linkables.Test_driver_FOV_nick_pos := $(LIBRARY) $(SHARED_LINKABLES)

Source.Outputfov := outputfov.f
Linkables.Outputfov := $(LIBRARY) $(SHARED_LINKABLES)

define PROGRAM_template
$(BIN)/$(1): $$(Source.$(1)) $$(Linkables.$(1)) | $(BIN)
	$$(FC) $$(FCFLAGS) -o $$@ $$(Source.$(1)) $$(Linkables.$(1))
endef

$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_template,$(program))))


