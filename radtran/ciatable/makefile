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

#Testcalcpara
PROGRAMS := Makeciatable Makeisotable Makefptable Makefptable_allcia Testfracpara \
	Testh2h2v2s 
BINARIES := $(addprefix $(BIN)/,$(PROGRAMS))


F_SOURCES = \
      nh2h2.f \
      nh2he.f \
      npartsum.f \
      calcpara.f \
      calcfracpara.f \
      ch4ch4_s.f \
      h2ch4_s.f \
      h2ch4_sub.f \
      h2h2_v0s.f \
      h2h2_v1s.f \
      h2h2_v2s.f \
      h2he_v0s.f \
      h2he_v1s.f \
      n2ch4_s.f \
      n2h2_s.f \
      n2h2_sub.f \
      n2n2_s.f \
      pindex.f

INCDIR = ../includes
INCLUDES = $(INCDIR)/ciacom.f


OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY = $(LIB)/ciatable.a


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


SHARED_LINKABLES := $(LIB)/argparse.a

Source.Makeciatable := makeciatable.f
Linkables.Makeciatable := $(LIBRARY) $(SHARED_LINKABLES)

Source.Makeisotable := makeisotable.f
Linkables.Makeisotable := $(LIBRARY) $(SHARED_LINKABLES)

Source.Makefptable := makefptable.f
Linkables.Makefptable := $(LIBRARY) $(SHARED_LINKABLES)

Source.Makefptable_allcia := makefptable_allcia.f
Linkables.Makefptable_allcia := $(LIBRARY) $(SHARED_LINKABLES)

Source.Testfracpara := testfracpara.f
Linkables.Testfracpara := $(LIBRARY) $(SHARED_LINKABLES)

Source.Testh2h2v2s := testh2h2v2s.f
Linkables.Testh2h2v2s := $(LIBRARY) $(SHARED_LINKABLES)

#Source.Testcalcpara := testcalcpara.f
#Linkables.Testcalcpara := $(LIBRARY)

define PROGRAM_template
$(BIN)/$(1): $$(Source.$(1)) $$(Linkables.$(1)) | $(BIN)
	$$(FC) $$(FCFLAGS) -o $$@ $$(Source.$(1)) $$(Linkables.$(1))
endef

$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_template,$(program))))








