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

PROGRAMS :=  Aground Ave_table Channel_ave_table Calc_fnktablec \
	Calc_fnktablec_dp Calc_lbltable Zerotable Aband_ktable Aband_ktablec Direct_ktable \
	Direct_ktablec Par_ktable Conv_spec Convert_table Li_spec Pl_spec Radtrans \
	Read_table Read_lbltable Concat_table Concat_lbl_table Combi_ktable Combi_ktable1 \
	Concat_table_temperature Cut_table Mod_table Mod_tableco2 Mod_table1 Mod_table1a \
	Mod_table1b Mod_table1c Mod_table2 Table_trans 


BINARIES := $(addprefix $(BIN)/,$(PROGRAMS))


FRECIPES = $(LIB)/libfrecipes.a

F_SOURCES = \
	baillynh3.f \
	bboff.f \
	bright.f \
	getmass.f \
	calc_dop_width.f \
	chico2.f \
	burchco2.f \
	hartmannch4.f \
	hartmannch4A.f \
	hartmannch4B.f \
	hartmann_r.f\
    hirtzig.f \
    hirtzig_b.f \
	calc_esum2.f \
	init_lco.f \
	calc_lco.f \
	calc_esum5.f \
	calc_fkdist_wavec.f \
	calc_fkdist_wavec_dp.f \
	calc_lor_width.f \
	calc_mlk1_k.f \
	co2cia.f \
	n2n2cia.f \
	n2h2cia.f \
	calc_mlk2_k.f \
	calc_nlte.f \
	calc_nlte_t.f \
	calc_pcoeff.f \
	calc_gvk_k.f \
	nciacon.f \
	ciacon.f \
	co2cia.f \
	e3.f \
	e3interp.f \
	tran_eks.f \
	voigtf_eks.f \
	subline.f \
	linecontrib.f \
	fparacon.f \
	nparacon.f \
	nparacon_all.f \
	ciaread.f \
	ch4cont.f \
	nh3cont.f \
	chico2.f \
	burchco2.f \
	conray.f \
	transet.f \
	roughk.f \
	finefitk.f \
	display.f \
	dpexp.f \
	dslvf.f \
	esumset.f \
	fit_mlband.f \
	gascon.f \
	ngascon.f \
	genrads.f \
	godson_lor.f \
	goody_lor.f \
	gvoico2.f \
	humlic.f \
	intrpk.f \
	fpread.f \
	fpread_all.f \
	kml.f \
	lbl_kcont.f \
	lbl_kdists.f \
	lbl_fknew.f \
	lbl_fknew_dp.f \
	lbl_know.f \
	loadbins.f \
	malkmus_lor.f \
	ml_lacis.f \
	n2n2cia.f \
	n2h2cia.f \
	newconv.f \
	planck.f \
	planckg.f \
	planck_wave.f \
	planckg_wave.f \
	invplanck_wave.f \
	rdlbld.f \
	readdustod.f \
	read_ktable.f \
	read_rodgers.f \
	read_scatter1.f \
	read_xsec.f \
	read_voigt.f \
	slvf.f \
	getnh3.f \
	tau_mg_lor.f \
	tau_goody_voigt1.f \
	tgv3.f \
	tau_eks.f \
	tran_curve.f \
	tran_ml.f \
	voigt_interp.f \
	vvweiss.f \
	tkark.f \
	zgauleg.f \
	getavbins.f \
	getavbinsc.f \
	open_k.f \
	open_kc.f \
	write_k.f \
	reservegas.f \
	readbass1.f \
	interpbass1.f \
	read_ozone_serdyuchenko.f \
	interp_ozone_serdyuchenko.f \
	interp_c2h2_xsections.f \
	interp_c2h6_xsections.f \
	interp_c4h2_xsections.f \
	interp_c3h8_xsections.f \
	interp_ch4_xsections.f \
	interp_co_xsections.f \
	interp_geh4_xsections.f \
	interp_h2o_xsections.f \
	interp_nh3_xsections.f \
	interp_ph3_xsections.f \
	benreuven.f \
	interp_c2h2_xsections.f \
	hmin_ff.f \
	hmin_bf.f

INCDIR = ../includes
INCLUDES = \
	$(INCDIR)/arrdef.f \
	$(INCDIR)/bincom.f \
	$(INCDIR)/dbcom.f \
	$(INCDIR)/ciacom.f \
	$(INCDIR)/laycom.f \
	$(INCDIR)/pathcom.f \
	$(INCDIR)/lincom.f \
	$(INCDIR)/parcom.f

OBJ     = $(addprefix $(OBJDIR)/,$(F_SOURCES:.f=.o))
LIBRARY = $(LIB)/radtran.a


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



#SHARED_LINKABLES := $(LIB)/spec_data.a $(LIB)/rtm_util.a $(LIB)/scatter.a $(LIB)/path.a \
#	$(LIB)/cirsrad.a $(LIB)/lnemesis.a $(LIB)/matrices.a $(LIB)/ciatable.a

SHARED_LINKABLES_1 := $(LIB)/spec_data.a $(LIB)/rtm_util.a $(LIB)/argparse.a

SHARED_LINKABLES_2 := $(LIB)/spec_data.a $(LIB)/rtm_util.a $(LIB)/scatter.a $(LIB)/path.a $(LIB)/argparse.a

SHARED_LINKABLES_3 := $(LIB)/spec_data.a $(LIB)/rtm_util.a $(LIB)/scatter.a $(LIB)/path.a $(LIB)/cirsrad.a $(LIB)/argparse.a

SHARED_LINKABLES_4 := $(LIB)/rtm_util.a $(LIB)/cirsrad.a  $(LIB)/lnemesis.a $(LIB)/matrices.a $(LIB)/argparse.a

Source.Aground := aground.f
Linkables.Aground := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Ave_table := ave_table.f
Linkables.Ave_table := $(LIBRARY) $(SHARED_LINKABLES_2) $(LIB)/matrices.a $(FRECIPES)

Source.Channel_ave_table := channel_ave_table.f
Linkables.Channel_ave_table := $(LIBRARY) $(SHARED_LINKABLES_3) $(LIB)/matrices.a $(FRECIPES)

Source.Calc_fnktablec := calc_fnktablec.f
Linkables.Calc_fnktablec := $(LIBRARY) $(SHARED_LINKABLES_2) $(LIB)/matrices.a $(FRECIPES)

Source.Calc_fnktablec_dp := calc_fnktablec_dp.f
Linkables.Calc_fnktablec_dp := $(LIBRARY) $(SHARED_LINKABLES_3) $(LIB)/matrices.a $(FRECIPES)

Source.Calc_lbltable := calc_lbltable.f
Linkables.Calc_lbltable := $(LIBRARY) $(SHARED_LINKABLES_2) $(LIB)/matrices.a $(FRECIPES)

Source.Zerotable := zerotable.f
Linkables.Zerotable := $(LIBRARY) $(SHARED_LINKABLES_3) $(LIB)/matrices.a $(FRECIPES)

Source.Aband_ktable := aband_ktable.f
Linkables.Aband_ktable := $(LIBRARY) $(SHARED_LINKABLES_4) $(FRECIPES)

Source.Aband_ktablec := aband_ktablec.f
Linkables.Aband_ktablec := $(LIBRARY) $(SHARED_LINKABLES_4) $(FRECIPES)

Source.Direct_ktable := direct_ktable.f
Linkables.Direct_ktable := $(LIBRARY) $(LIB)/rtm_util.a $(LIB)/matrices.a $(LIB)/argparse.a $(FRECIPES)

Source.Direct_ktablec := direct_ktablec.f
Linkables.Direct_ktablec := $(LIBRARY) $(LIB)/rtm_util.a $(LIB)/matrices.a $(LIB)/argparse.a $(FRECIPES)

Source.Par_ktable := par_ktable.f
Linkables.Par_ktable := $(LIBRARY) $(LIB)/rtm_util.a $(LIB)/matrices.a $(LIB)/argparse.a $(FRECIPES)

Source.Conv_spec := conv_spec.f
Linkables.Conv_spec := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Convert_table := convert_table.f
Linkables.Convert_table := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Li_spec := li_spec.f
Linkables.Li_spec := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Pl_spec := pl_spec.f
Linkables.Pl_spec := $(LIBRARY) $(SHARED_LINKABLES_1)

Source.Radtrans := radtrans.f
Linkables.Radtrans := $(LIBRARY) $(SHARED_LINKABLES_3) $(LIB)/matrices.a $(FRECIPES)

Source.Read_table := read_table.f
Linkables.Read_table := $(LIBRARY) $(SHARED_LINKABLES_2) $(LIB)/ciatable.a $(FRECIPES)

Source.Read_lbltable := read_lbltable.f
Linkables.Read_lbltable := $(LIBRARY) $(SHARED_LINKABLES_2) $(LIB)/ciatable.a $(FRECIPES)

Source.Concat_table := concat_table.f
Linkables.Concat_table := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Concat_lbl_table := concat_lbl_table.f
Linkables.Concat_lbl_table := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Combi_ktable := combi_ktable.f
Linkables.Combi_ktable := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Combi_ktable1 := combi_ktable1.f
Linkables.Combi_ktable1 := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Concat_table_temperature := concat_table_temperature.f
Linkables.Concat_table_temperature := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Cut_table := cut_table.f
Linkables.Cut_table := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Mod_table := mod_table.f
Linkables.Mod_table := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Mod_tableco2 := mod_tableco2.f
Linkables.Mod_tableco2 := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Mod_table1 := mod_table1.f
Linkables.Mod_table1 := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Mod_table1a := mod_table1a.f
Linkables.Mod_table1a := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Mod_table1b := mod_table1b.f
Linkables.Mod_table1b := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Mod_table1c := mod_table1c.f
Linkables.Mod_table1c := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Mod_table2 := mod_table2.f
Linkables.Mod_table2 := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

Source.Table_trans := table_trans.f
Linkables.Table_trans := $(LIBRARY) $(SHARED_LINKABLES_2) $(FRECIPES)

define PROGRAM_template
$(BIN)/$(1): $$(Source.$(1)) $$(Linkables.$(1)) | $(BIN)
	$$(FC) $$(FCFLAGS) -o $$@ $$(Source.$(1)) $$(Linkables.$(1))
endef

$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_template,$(program))))





	




























