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

PROGRAMS := CIRSdrv_wave CIRSdrv_wavePY Lbldrv_wave
BINARIES := $(addprefix $(BIN)/,$(PROGRAMS))


FRECIPES = $(LIB)/libfrecipes.a

F_SOURCES = \
	cirsconv.f \
	lblconv.f \
	lblconv1.f \
	lblconv2.f \
	cirsrad_wave.f \
	cirsrad_waveS.f \
	cirsrtf.f \
	cirsrtf_wave.f \
	cirsrtf_waveS.f \
	calcsoltau.f \
	close_scat.f \
	findloc.f \
	mradfield.f \
	get_k.f \
	get_klbl.f \
	get_albedo.f \
	get_scatter.f \
	opensol.f \
	init_solar_wave.f \
	get_solar_wave.f \
	get_xsec.f \
	get_xsec_red.f\
	overlap.f \
	rank.f \
	read_khead.f \
	read_klist.f \
	read_klblhead.f \
	read_klbllist.f \
	subpath.f \
	limbscatter.f \
	scatsource.f \
	scatsourcesol.f \
	subcirsrtf_wave.f \
	subcirsrtf_waveS.f \
	dumpflux.f \
	streamflux.f \
	impflux.f \
	dumpfluxsol.f \
	impfluxsol.f \
	openflux.f \
	combineflux.f \
	interpem.f \
	calc_angle.f \
	polar2cartesian.f \
	subview.f \
	init_cont.f \
	calctempparam.f \
	calc_cont.f \
	lblrtf_wave.f \
	lblrad_wave.f \
	calc_fine.f \
	readsurfem.f \
	readprfheight.f

INCDIR = ../includes
INCLUDES = $(INCDIR)/bincom.f $(INCDIR)/dbcom.f $(INCDIR)/laycom.f \
	$(INCDIR)/pathcom.f $(INCDIR)/arrdef.f $(INCDIR)/ciacom.f

OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY = $(LIB)/cirsrad.a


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



SHARED_LINKABLES := $(LIB)/path.a $(LIB)/scatter.a $(LIB)/radtran.a $(LIB)/spec_data.a \
	$(LIB)/ciatable.a $(LIB)/matrices.a $(LIB)/rtm_util.a $(LIB)/lnemesis.a $(LIB)/argparse.a

Source.CIRSdrv_wave := cirsdrv_wave.f
Linkables.CIRSdrv_wave := $(LIBRARY) $(wordlist 1,7,$(SHARED_LINKABLES)) $(LIB)/argparse.a $(FRECIPES)

Source.CIRSdrv_wavePY := cirsdrv_wavePY.f
Linkables.CIRSdrv_wavePY := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.Lbldrv_wave := lbldrv_wave.f
Linkables.Lbldrv_wave := $(LIBRARY) $(wordlist 1,7,$(SHARED_LINKABLES)) $(LIB)/argparse.a $(FRECIPES)

define PROGRAM_template
$(BIN)/$(1): $$(Source.$(1)) $$(Linkables.$(1)) | $(BIN)
	$$(FC) $$(FCFLAGS) -o $$@ $$(Source.$(1)) $$(Linkables.$(1))
endef

$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_template,$(program))))



