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

PROGRAMS := NemesisX Nemesis NemesisPT Nemesisdisc NemesisL NemesisMCS Generatespx \
	GeneratespxL GenerateMCSspx Convertitertomre Testack Testackx Calc_chisq Testbrown \
	Testsrom
BINARIES := $(addprefix $(BIN)/,$(PROGRAMS))


FRECIPES = $(LIB)/libfrecipes.a

F_SOURCES = \
	coreret.f \
	coreretPT.f \
	coreretdisc.f \
	write_covariance.f \
	checkfiles.f \
	calc_gain_matrix.f \
	readrefiplan.f \
	readnextspavX.f \
	writenextspavX.f \
	writemvec.f \
	readnextinfo.f \
	readrefhead.f \
	assess.f \
	subprofretg.f \
	calc_phiret.f \
	calc_phiprior.f \
	calc_chi.f \
	writextmp.f \
	readxtmp.f \
	readapriori.f \
	rmodapriori.f \
	wavesetb.f \
	wavesetc.f \
	mod_scatter.f \
	readkkhead.f \
	readkklblhead.f \
	forwarderr.f \
	forwardavfovX.f \
	forwardavfovMCS.f \
	forwardnogX.f \
	forwardnogXVenus.f \
	forwardnogXrdw.f \
	forwardnoglbl.f \
	forwardnoglblL.f \
	forwardPT.f \
	forwardnogPT.f \
	forwarddisc.f \
	forwardnogL.f \
	forwardnogMCS.f \
	calcnextxn.f \
	setup.f \
	gwritepat.f \
	gwritepatsrom.f \
	extractsrom.f \
	extracttwocloud.f \
	calc_serr.f \
	writeout.f \
	writeoutp.f \
	calcfwderr.f \
	readsurfem.f \
	readraw.f \
	writeraw.f \
	writerawx.f \
	coreretL.f \
	coreretMCS.f \
	forwardavfovL.f \
	gsetrad.f \
	gsetradV.f \
	gsetradL.f \
	gsetradPT.f \
	gsetraddisc.f \
	interpolateMCS.f \
	interpolateMCSnog.f \
	computeFOVA.f \
	computeFOVB.f \
	gsetradMCS.f \
	gwritepatL.f \
	gwritepatV.f \
	gwritepatSO.f \
	gwritepatMCS.f \
	gwritepatPT.f \
	gwritepatdisc.f \
	readdrvh.f \
	scankkx.f \
	stripvar.f \
	rankwave.f \
	intradfield.f \
	npvar.f \
	logflag.f \
	check_iteration.f \
	check_profile.f \
	setifix.f \
	readcell.f \
	readnextiter.f \
	getradius.f \
	getcloud21.f \
	ackermanmarley.f \
	ackermanmarleyx.f \
	ackermanmarleyx1.f \
	calc_input_files.f \
	tbrownrc.f \
	extractcb.f \
	gwritepatcb.f \
	readmmr.f \
	readrdw.f \
	splang.f \
	splangint.f \
	interpvivien.f \
	modifych4kark.f \
	modifych4irwin.f \
	modifynh3irwin.f \
	modifych4sromovsky.f \
	parmentierguillot1.f \
	lineav.f

INCDIR = $(RADSRC)/includes

# Ideally would get actual include list for each *.f file, as it stands
# editing any of these means that everything will be recompiled
INCLUDES = \
	$(INCDIR)/bincom.f \
	$(INCDIR)/lincom.f \
	$(INCDIR)/pathcom.f \
	$(INCDIR)/parcom.f \
	$(INCDIR)/dbcom.f \
	$(INCDIR)/arrdef.f \
	$(INCDIR)/ciacom.f \
	arraylen.f



OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY = $(LIB)/lnemesis.a

# ------------------------------------------------------------
# Targets
# ------------------------------------------------------------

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

$(OBJDIR):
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



$(BIN):
	mkdir -p $(BIN)

bin: $(BINARIES)


# NOTE: 
# When adding libraries, dependency order should be respected.
# Otherwise compilation fails when using `gfotran` with "-fcheck=all".
# E.G. path.a(calcmolwt.o) requires radtran.a(getmass.o), so
# path.a should be linked BEFORE radtran.a.


SHARED_LINKABLES := $(LIB)/cirsradg.a $(LIB)/cirsrad.a $(LIB)/scatter.a $(LIB)/path.a \
	$(LIB)/radtran.a $(LIB)/matrices.a $(LIB)/spec_data.a $(LIB)/rtm_util.a \
	$(LIB)/ciatable.a $(LIB)/argparse.a

Source.NemesisX := nemesis.f
Linkables.NemesisX := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.Nemesis := nemesis.f
Linkables.Nemesis := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.NemesisPT := nemesisPT.f
Linkables.NemesisPT := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.Nemesisdisc := nemesisdisc.f
Linkables.Nemesisdisc := $(LIBRARY) $(wordlist 1,8,$(SHARED_LINKABLES)) $(LIB)/argparse.a $(FRECIPES)

Source.NemesisL := nemesisL.f
Linkables.NemesisL := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.NemesisMCS := nemesisMCS.f
Linkables.NemesisMCS := $(LIBRARY) $(SHARED_LINKABLES) $(LIB)/lgregfov.a $(FRECIPES)

Source.Generatespx := generatespx.f
Linkables.Generatespx := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.GeneratespxL := generatespxL.f
Linkables.GeneratespxL := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.GenerateMCSspx := generateMCSspx.f
Linkables.GenerateMCSspx := $(LIBRARY) $(SHARED_LINKABLES) $(LIB)/lgregfov.a $(FRECIPES)

Source.Convertitertomre := convertitertomre.f
Linkables.Convertitertomre := $(LIBRARY) $(SHARED_LINKABLES) $(FRECIPES)

Source.Testack := testack.f
Linkables.Testack := $(LIBRARY) $(wordlist 4,5,$(SHARED_LINKABLES)) $(wordlist 7,10,$(SHARED_LINKABLES)) $(FRECIPES)

Source.Testackx := testackx.f
Linkables.Testackx := $(LIBRARY) $(wordlist 4,5,$(SHARED_LINKABLES)) $(wordlist 7,10,$(SHARED_LINKABLES)) $(FRECIPES)

Source.Calc_chisq := calc_chisq.f
Linkables.Calc_chisq := $(LIBRARY) $(LIB)/rtm_util.a $(LIB)/argparse.a $(FRECIPES)

Source.Testbrown := testbrown.f
Linkables.Testbrown := $(LIBRARY) $(LIB)/rtm_util.a $(LIB)/argparse.a $(FRECIPES)

Source.Testsrom := testsrom.f
Linkables.Testsrom := $(LIBRARY) $(LIB)/path.a $(LIB)/rtm_util.a $(LIB)/argparse.a $(FRECIPES)

define PROGRAM_template
$(BIN)/$(1): $$(Source.$(1)) $$(Linkables.$(1)) | $(BIN)
	$$(FC) $$(FCFLAGS) -o $$@ $$(Source.$(1)) $$(Linkables.$(1))
endef

$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_template,$(program))))















