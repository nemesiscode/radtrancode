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

PROGRAMS := Merge Merge_multi_ascending Sortlines Cp_lines Cp_lines_seq \
	Selecttempseqcp Selecttempseqcploop Sort_lines_seq Cp_lines_seq_modwid \
	Cp_lines_seq_modwidJ Li_lines Extract_exo_diag Inv_scan Makeband Makedb \
	Appenddb Makedbloop Scan Mergeband Modifyband Pl_lines Pl_elines Select Convertlines \
	Selecttemp Selecttempseq Selecttempseqtop Selecttempseqtopbuff Selecttempseqtopbuffloop \
	Selecttempseqtoploop Selecttemploop Summary Write_xsec Stitchseqtable
BINARIES := $(addprefix $(BIN)/,$(PROGRAMS))


FRECIPES = $(LIB)/libfrecipes.a

F_SOURCES = \
	edline.f \
	edset.f \
	edsetnull.f \
	fndwav.f \
	lblband.f \
	liness.f \
	loadbuffer.f \
	partf.f \
	rdgas.f \
	rdiso.f \
	rdkey.f \
	rdkey_band.f \
	rdkey_corrk.f \
	rdline.f \
	printline.f \
	init_partf.f \
	read_bands.f \
	read_del.f \
	read_yam.f \
	write_band.f \
	add_line_buff.f \
	read_line_buff.f \
	jwids.f

INCDIR = ../includes
INCLUDES = $(INCDIR)/bincom.f $(INCDIR)/dbcom.f \
	$(INCDIR)/lincom.f $(INCDIR)/pathcom.f $(INCDIR)/arrdef.f

OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY = $(LIB)/spec_data.a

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



#SHARED_LINKABLES := $(LIB)/rtm_util.a $(LIB)/path.a $(LIB)/radtran.a $(LIB)/argparse.a

SHARED_LINKABLES_1 := $(LIB)/rtm_util.a $(LIB)/argparse.a

SHARED_LINKABLES_2 := $(LIB)/rtm_util.a $(LIB)/path.a $(LIB)/argparse.a

SHARED_LINKABLES_3 := $(LIB)/rtm_util.a $(LIB)/path.a $(LIB)/radtran.a $(LIB)/argparse.a

Source.Merge := merge.f
Linkables.Merge := $(LIBRARY) $(LIB)/rtm_util.a

Source.Merge_multi_ascending := merge_multi_ascending.f
Linkables.Merge_multi_ascending := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Sortlines := sortlines.f
Linkables.Sortlines := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Cp_lines := cp_lines.f
Linkables.Cp_lines := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Cp_lines_seq := cp_lines_seq.f
Linkables.Cp_lines_seq := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Selecttempseqcp := selecttempseqcp.f
Linkables.Selecttempseqcp := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Selecttempseqcploop := selecttempseqcploop.f
Linkables.Selecttempseqcploop := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Sort_lines_seq := sort_lines_seq.f
Linkables.Sort_lines_seq := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Cp_lines_seq_modwid := cp_lines_seq_modwid.f
Linkables.Cp_lines_seq_modwid := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Cp_lines_seq_modwidJ := cp_lines_seq_modwidJ.f
Linkables.Cp_lines_seq_modwidJ := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Li_lines := li_lines.f
Linkables.Li_lines := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Extract_exo_diag := extract_exo_diag.f
Linkables.Extract_exo_diag := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Inv_scan := inv_scan.f
Linkables.Inv_scan := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Makeband := makeband.f
Linkables.Makeband := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Makedb := makedb.f
Linkables.Makedb := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Appenddb := appenddb.f
Linkables.Appenddb := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Makedbloop := makedbloop.f
Linkables.Makedbloop := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Scan := scan.f
Linkables.Scan := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Mergeband := mergeband.f
Linkables.Mergeband := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Modifyband := modifyband.f
Linkables.Modifyband := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Pl_lines := pl_lines.f
Linkables.Pl_lines := $(LIBRARY) $(SHARED_LINKABLES_3)

Source.Pl_elines := pl_elines.f
Linkables.Pl_elines := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Select := select.f
Linkables.Select := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Convertlines := convertlines.f
Linkables.Convertlines := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Selecttemp := selecttemp.f
Linkables.Selecttemp := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Selecttempseq := selecttempseq.f
Linkables.Selecttempseq := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Selecttempseqtop := selecttempseqtop.f
Linkables.Selecttempseqtop := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Selecttempseqtopbuff := selecttempseqtopbuff.f
Linkables.Selecttempseqtopbuff := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Selecttempseqtopbuffloop := selecttempseqtopbuffloop.f
Linkables.Selecttempseqtopbuffloop := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Selecttempseqtoploop := selecttempseqtoploop.f
Linkables.Selecttempseqtoploop := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Selecttemploop := selecttemploop.f
Linkables.Selecttemploop := $(LIBRARY) $(SHARED_LINKABLES_2)

Source.Summary := summary.f
Linkables.Summary := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Write_xsec := write_xsec.f
Linkables.Write_xsec := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Stitchseqtable := stitchseqtable.f
Linkables.Stitchseqtable := $(LIBRARY) $(SHARED_LINKABLES_1)

define PROGRAM_template
$(BIN)/$(1): $$(Source.$(1)) $$(Linkables.$(1)) | $(BIN)
	$$(FC) $$(FCFLAGS) -o $$@ $$(Source.$(1)) $$(Linkables.$(1))
endef

$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_template,$(program))))
	




 





























