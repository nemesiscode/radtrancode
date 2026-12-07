#!/usr/bin/env bash

# Use strict mode
set -o nounset -o pipefail -o errexit



#############
# FUNCTIONS #
#############

function get_abspath() {
	# Usage: get_abspath <path> [<path> ...]
	# Writes absolute paths of <path> arguments to stdout
	for item in $@; do
		echo "$(readlink -fn ${item})"
	done
}

function get_dir() {
	# Usage: get_dir <path> [<path> ...]
	# Writes (absolute) parent directories of <path> arguments to stdout
	abspaths=($(get_abspath $@))
	for item in "${abspaths[@]}"; do
		echo "$(dirname ${item})"
	done
}

function all_items_in_file() {
	# Usage: all_items_in_file <path> <str> [<str> ...]
	# Checks if all <str> are present in the file at <path>

	local n_args=$#
	local n_items=$((n_args-1))
	local path=$1
	local -a items=("${@:2}")
	local -a target_set=()
	
	#echo "n_args=${n_args}"
	#echo "n_items=${n_items}"
	#echo "path=${path}"
	#echo "items=${items[@]}"
	
	# If target path is not a file, not identical
	if [ ! -e "${path}" ] || [ ! -f "${path}" ]; then
		return ${FALSE}
	fi
	
	# read in the previous options
	readarray -t target_set < "${path}"
	#echo "target_set=${target_set[@]}"
	
	#echo "#items = ${#items[@]}"
	#echo "#target_set = ${#target_set[@]}"
	
	# If have different number of options, definitely not identical
	if [ ! "${#items[@]}" -eq "${#target_set[@]}" ]; then
		return ${FALSE}
	fi
	
	local n_to_check=${n_items}
	
	# Check options
	for item in ${items[@]}; do
		for target in ${target_set[@]}; do
			if [ "${item}" == "${target}" ]; then
				n_to_check=$((n_to_check-1))
				#echo "    item=${item} target=${target} SAME n_to_check=${n_to_check}"
				break
			else
				:
				#echo "    item=${item} target=${target} DIFF n_to_check=${n_to_check}"
			fi
		done
	done
	
	if [ ! "${n_to_check}" -eq 0 ]; then
		return ${FALSE}
	fi
	
	return ${TRUE}
}

function save_strings() {
	# Usage: save_strings <path> <str> [<str> ...]
	# Saves strings <str> to <path> such that they can be
	# read by `readarray -t <path>`
	
	local n_args=$#
	local n_items=$((n_args-1))
	local path=$1
	local -a items=("${@:2}")
	
	if [ "${n_args}" -eq 0 ]; then
		return
	fi
	
	if [ "${n_items}" -eq 0 ]; then
		echo "" > ${path}
	else
		echo "${items[0]}" > ${path}
	fi
	
	for item in ${items[@]:1}; do
		echo "${item}" >> ${path}
	done
}

function print_usage_short() {
	cat <<- EOF
		Usage:
		    ${SCRIPT_NAME} [-c] [-d] [-h] [-b <path>] [-f <path>] [-i <path>] [-r <path>] [--no-install] [--isys <int>] 
	EOF
}

function print_usage() {
	cat <<- EOF
		$(print_usage_short)

		Options:
		    -b --build-dir <path> (default = ${BUILD_DEST})
		        Path to the folder in which to place build products (binaries and libraries)

		    -c --clean
		        If present, will perform a clean build (will remove all build products before compilation)
		
		    -d --debug
		        If present, will compile with debugging information.
		
		    -f --fcomp <path> ${FCOMP:+(default = ${FCOMP})}
		        The path to the fortran compiler to use. Must be present if no default is specified
		
		    --fflag-debug <str> (default = ${DEBUG_FCFLAGS})
		        Value to set debugging compilation flags to, will overwrite defaults. These will be added to static flags if '--debug' is present.
		
		    --fflag-static <str> (default = '${STATIC_FLAG}')
		        Value to set static compilation flags to, will overwrite defaults. Static flags are shared by FOVGreg and Nemesis compilation runs.
		
		    --fflag-nemesis <str> (default = '${FCFLAGS1}')
		        Value to set nemesis compilation flags to, will overwrite defaults. Not used by FOVGreg compilation runs.
		
		    --fflag-fovgreg <str> (default = '${FCFLAGS1_FOVGREG}')
		        Value to set FOVGreg compilation flags to, will overwrite defaults. Not used by Nemesis compilation runs.
		
		    -h --help
		        If present, will print this usage information.
		
		    -i --install-dir <path> (default = ${INSTALL_DEST})
		        Path to the folder in which to install libraries and binaries (will use '<install-dir>/bin' and '<install-dir>/lib').
		
		    --isys <int> (default = ${ISYS}) [NOTE: Usually, ISYS=1 if '--fcomp' is some sort of 'ifort' compiler, or 4 otherwise]
		        The fortran record size of an integer, defined differently by different compilers, must set correctly for fortran compatibility.
		        If compilation fails, try swapping between 1 and 4.
		
		    --log-bin <path> (default = ${LOG_FILES[BIN]})
		        Path to log file for binary compilation
		
		    --log-lib <path> (default= ${LOG_FILES[LIB]})
		        Path to log file for library compilation
		
		    --no-build
		        If present, will not perform any build steps (use with --clean to delete build products)
		
		    --no-install
		        If present, will not install libraries or binaries, but they will be built into '--build-dir'
		
		    -r --repo-dir <path> (default = ${REPO_DIR})
		        Path to the repository directory.
		
		    --xflag-debug <str>
		        Additional debugging compilation flags. These are appended to '--fflag-debug' and combined with '--fflag-static' if '--debug' is present.
		
		    --xflag-static <str>
		        Additional flags to add to the shared compilation flags, these are appended to '--fflag-static'. Can be specified multiple times.
		
		    --xflag-nemesis <str>
		        Additional flags to add to the nemesis compilation flags, these are appended to '--fflag-nemesis'. Can be specified multiple times.
		
		    --xflag-fovgreg <str>
		        Additional flags to add to the FOVGreg compilation flags, these are appeneded to '--fflag-fovgreg'. Can be specified multiple times.
		
	EOF
}

function print_args() {
	echo "# ARGUMENTS #"
	
	echo "    BUILD_DEST = ${BUILD_DEST}"
	if [ "${DO_CLEAN}" == "${TRUE}" ]; then echo "    DO_CLEAN = TRUE"; else echo "    DO_CLEAN = FALSE"; fi
	if [ "${DEBUG_EXEC}" == "${TRUE}" ]; then echo "    DEBUG_EXEC = TRUE"; else echo "    DEBUG_EXEC = FALSE"; fi
	echo "    FCOMP = ${FCOMP}"
	echo "    STATIC_FLAG = ${STATIC_FLAG}"
	echo "    FCFLAGS1 = ${FCFLAGS1}"
	echo "    FCFLAGS1_FOVGREG = ${FCFLAGS1_FOVGREG}"
	echo "    INSTALL_DEST = ${INSTALL_DEST}"
	echo "    ISYS = ${ISYS}"
	echo "    LOG_FILES = ${LOG_FILES[@]}"
	if [ "${DO_INSTALL}" == "${TRUE}" ]; then echo "    DO_INSTALL = TRUE"; else echo "    DO_INSTALL = FALSE"; fi
	echo "    REPO_DIR = ${REPO_DIR}"
	
	echo "# END ARGUMENTS #"
}

function parse_args() {
	

	# Parse input arguments
	while getopts ':-:r:i:f:l:b:cdh' opt; do
		#echo "OPTIND=${OPTIND}"
		#echo "OPTARG=${OPTARG-}"
		#echo "opt=${opt}"
		
		arg_prefix='-'
		arg=${opt}
		val="${OPTARG-}"
		if [ "${arg}" == "-" ]; then
			arg_prefix='--'
			arg=${OPTARG%%=*}
			val=${OPTARG#*=}
		fi
		#echo "arg=${arg}"
		#echo "val=${val}"
		
		case ${arg} in
			
			b | build-dir)
				BUILD_DEST=${val}
				;;
			no-build)
				DO_BUILD_LIBS="${FALSE}"
				DO_BUILD_BINS="${FALSE}"
				;;
			c | clean)
				DO_CLEAN=${TRUE}
				;;
			d | debug)
				DEBUG_EXEC=${TRUE}
				;;
			f | fcomp)
				FCOMP=${val}
				;;
			fflag-debug)
				DEBUG_FCFLAGS=${val}
				;;
			fflag-static)
				STATIC_FLAG=${val}
				;;
			fflag-nemesis)
				FCFLAGS1=${val}
				;;
			fflag-fovgreg)
				FCFLAGS1_FOVGREG=${val}
				;;
			h | help)
				print_usage
				exit 0
				;;
			i | install-dir)
				INSTALL_DEST=${val}
				;;
			isys)
				ISYS=${val}
				;;
			log-bin)
				${LOG_FILES[BIN]}=${val}
				;;
			log-lib)
				${LOG_FILES[LIB]}=${val}
				;;
			no-install)
				DO_INSTALL=${FALSE}
				;;
			r | repo-dir)
				REPO_DIR=${val}
				;;
			xflag-debug)
				DEBUG_FCFLAGS="${DEBUG_FCFLAGS} ${val}"
				;;
			xflag-static)
				STATIC_FLAG="${STATIC_FLAG} ${val}"
				;;
			xflag-nemesis)
				FCFLAGS1="${FCFLAGS1} ${val}"
				;;
			xflag-fovgreg)
				FCFLAGS1_FOVGREG="{FCFLAGS1_FOVGREG} ${val}"
				;;
			?)
				echo "Unrecognised option '${arg_prefix}${val}'"
				print_usage
				exit 1
				;;
			*)
				echo "Unrecognised option '${arg_prefix}${arg}'"
				print_usage
				exit 1
				;;
		esac
		
	done
	echo "Finished reading arguments."
	echo ""
	print_args
}

#############
# Constants #
#############

TRUE=0
FALSE=1
SCRIPT_DIR="$(get_dir $0)"
SCRIPT_NAME="$(basename $0)"
REPO_DIR="${SCRIPT_DIR}" # As default, the script is at the top-level directory of the repository


####################
# SCRIPT VARIABLES #
####################

#---------------------#
#- Variable defaults -#
#---------------------#

DEBUG_EXEC="${DEBUG_EXEC:-${FALSE}}"
DO_INSTALL="${DO_INSTALL:-${TRUE}}"
DO_CLEAN="${DO_CLEAN:-${FALSE}}"
DO_BUILD_LIBS="${TRUE}"
DO_BUILD_BINS="${TRUE}"

if [[ "${PATH}" =~ (^|:)${HOME}/\.local/bin($|:) ]]; then
	INSTALL_DEST="${INSTALL_DEST:-${HOME}/.local}"
else
	INSTALL_DEST="${INSTALL_DEST:-}"
fi

BUILD_DEST="${BUILD_DEST:-${REPO_DIR}/build}"
FCOMP_PREV_CMD_FPATH="${BUILD_DEST}/fcomp_cmd.prev"
FCOMP_FOVGREG_PREV_CMD_FPATH="${BUILD_DEST}/fcomp_fovgreg_cmd.prev"

# Files to store build logs in
declare -rA LOG_FILES=(
	[LIB]="${REPO_DIR}/make_all_lib.log"
	[BIN]="${REPO_DIR}/make_all_bin.log"
)

#-----------------------------#
#- FORTRAN compiler defaults -#
#-----------------------------#
# FCOMP - Used in makefiles to set the fortran compiler (FC) variable
# STATIC_FLAG - Used in all makefiles to set common fortran compiler flags
# FCFLAGS1 - Used in makefiles to set the fortran compiler flags (FCFLAGS) for everything that is not fovgreg
# FCFLAGS1_FOVGREG - Used in the fovgreg makefile to set the fortran compiler flags
# DEBUG_FCFLAGS - Added to STATIC_FLAG when debugging is enabled


ISYS=4
FCOMP=""
STATIC_FLAG=""
FCFLAGS1=""
FCFLAGS1_FOVGREG=""
DEBUG_FCFLAGS=""

possible_fortran_compilers=(
	gfortran
	ifort
)
declare -rA fortran_compiler_isys_values=(
	[gfortran]=4
	[ifort]=1
)

# If there is no default fortran compiler then try to find one
if [ -z "${FCOMP}" ]; then 
	for fortran_compiler in ${possible_fortran_compilers[@]}; do
		FCOMP="$(command -v ${fortran_compiler})"
		if [ -n "${FCOMP}" ]; then 
			ISYS=${fortran_compiler_isys_values[${fortran_compiler}]}
			break
		fi
	done
fi

# Try to set default flags depending upon compiler being used
case "${FCOMP}" in
	*ifort*)
		STATIC_FLAG="-mcmode=large"
		FCFLAGS1="-i-dynamic -cm -zero -w -extend-source"
		FCLAGS1_FOVGREG="-i-dynamic -cm -zero -w -w90 -w95 -FR"
		NO_DEBUG_STATIC_FLAGS="-O3"
		DEBUG_STATIC_FLAGS="-O0 -g -traceback"
		;;
	*gfortran*)
		STATIC_FLAG="-mcmodel=large -fallow-argument-mismatch -fallow-invalid-boz -std=legacy -ffpe-trap=invalid,zero,overflow"
		FCFLAGS1="-ffixed-line-length-none"
		FCFLAGS1_FOVGREG="-ffree-form"

		# NOTE: Using "-fcheck=all" means that the compiler will check the calls to functions and procedures
		# no matter if they are invoked or not. Which means compilation will fail if some files are not linked
		# properly.
		NO_DEBUG_STATIC_FLAGS="-O3"
		DEBUG_STATIC_FLAGS="-O0 -g -fcheck=all -fbacktrace" # -Wall -Wextra -finit-real=snan -finit-integer=-999999999
		;;
	*)
		echo "Unknown FORTRAN compiler '${FCOMP}', no default flags have been set"
		;;
esac



parse_args $@



if [ ! "${-#*i}" == "$-" ]; then # if we are not in an interactive session, complain but try anyway
	echo "##########################################################"
	echo "# COMPILE IN AN INTERACTIVE SESSION TO AVOID STRANGENESS #"
	echo "##########################################################"
fi




if [ -z "${FCOMP}" ]; then 
	echo "Fortran compiler has not been specified, use '--fcomp' to specify the fortran compiler to use."
fi
if [ ! -e "${FCOMP}" ] && [ -z "$(command -v ${FCOMP})" ]; then
	echo "Fortran compiler has been specified, but is is not an executable file or a command. Use the '--fcomp' to specify the compiler to use."
fi

###############################
# Variables based upon inputs #
###############################

RADREPO="${REPO_DIR}" # If RADREPO is the same as REPO_DIR inside this script
RADSRC=${REPO_DIR}/radtran

# Build folder and variables

BIN=${BUILD_DEST}/bin
LIB=${BUILD_DEST}/lib

# Install folder and variables
if [ -n "${INSTALL_DEST}" ]; then
	INSTALL_BIN=${INSTALL_DEST}/bin
	#INSTALL_LIB=${INSTALL_DEST}/lib/radtrancode # Libraries are statically linked so do not need to install them
else
	echo "No installation destination, therefore will not install binaries."
	DO_INSTALL="${FALSE}"
	INSTALL_BIN=""
	#INSTALL_LIB=""
fi

# Setting for value of ${REPO_DIR}/radtran/rtm_util/isys.f
ISYS_FILE="${REPO_DIR}/radtran/rtm_util/isys.f"


if [ ${DEBUG_EXEC} -eq ${TRUE} ]; then
	echo "Debugging executable enabled, adding debugging flags to static flags."
	STATIC_FLAG="${STATIC_FLAG} ${DEBUG_STATIC_FLAGS}"
	echo "STATIC_FLAG = ${STATIC_FLAG}"
else
	STATIC_FLAG="${STATIC_FLAG} ${NO_DEBUG_STATIC_FLAGS}"
fi



echo "###########################################"
echo "Compiler information:"
echo "  FCOMP=${FCOMP}"
echo "    STATIC_FLAG=${STATIC_FLAG}" 
echo "    FCFLAGS1=${FCFLAGS1}"
echo "    FCFLAGS1_FOVGREG=${FCFLAGS1_FOVGREG}"
#echo "  ARFLAGS=${ARFLAGS}"
echo ""
echo "Using compiler versions:"
echo "--------------- FORTRAN ---------------"
$FCOMP --version | head -n 1
echo "---------------------------------------"
echo "###########################################"

# Tell user about the compiler we are using
case "${FCOMP}" in
	*ifort*)
		echo "ifort has not been tested with its default flags yet, compilation may fail and require updating of default flags."
		;;
	*gfortran*)
		FC_VERSION="$(${FCOMP} --version | head -n 1 | cut -d ' ' -f 5)"
		case "${FC_VERSION}" in
			5.2.* | 7.4.* | 8.4.* | 10.3.* | 13.* )
				echo "gfortran version '${FC_VERSION}' should work with default flags."
				;;
			*)
				echo "gfortran version '${FC_VERSION}' has not been tested with default flags, compilation may fail."
				;;		
		esac
		;;
	
	*)
		echo "Unknown FORTRAN compiler '${FCOMP}', this compiler has not been tested. Use with caution."
		;;
esac

#####################################
## Set up environment for building ##
#####################################

# Export variables required by makefiles etc.
export RADREPO RADSRC LIB BIN FCOMP STATIC_FLAG FCFLAGS1 FCFLAGS1_FOVGREG


echo "Setting unlimited stack size"
ulimit -s unlimited


# Set ISYS value if not already the correct value
if [[ $(grep -o 'ISYS=[[:digit:]]' ${ISYS_FILE}) != "ISYS=${ISYS}" ]]; then
	echo "Setting ISYS=${ISYS} in '${ISYS_FILE}'"
	sed -i -r -e "s/ISYS=./ISYS=${ISYS}/g" ${ISYS_FILE}
else
	echo "ISYS=${ISYS} already set in '${ISYS_FILE}'"
fi


## Declare variables to hold all of the static data

declare -ra LIB_SRC_DIRS=(
	argparse
	FOVgreg
	frecipes
	radtran/matrices
	radtran/rtm_util
	radtran/spec_data
	radtran/path
	radtran/scatter
	radtran/radtran
	radtran/ciatable
	radtran/cirsrad
	radtran/cirsradg
	nemesis
)

declare -ra BIN_SRC_DIRS=(
	radtran/spec_data
	radtran/path
	radtran/scatter
	radtran/radtran
	radtran/ciatable
	radtran/cirsrad
	radtran/cirsradg
	nemesis
)


declare -rA DIRS=(
	[LIB]="${LIB}"
	[BIN]="${BIN}"
)


## Ensure expected directories are set up correctly

for KEY in ${!DIRS[@]}; do
	DIR="${DIRS[${KEY}]}"
	if [ -z "${DIR}" ]; then 
		echo "ERROR: Path for ${KEY} is defined as an empty string. Exiting..."
		exit 1
	elif [ -e "${DIR}" ] && [ ! -d "${DIR}" ]; then
		echo "ERROR: Path for ${KEY}, '${DIR}' exists but is not a directory. Exiting..."
		exit 1
	elif [ ! -e "${DIR}" ]; then
		echo "Path for ${KEY} does not exist, creating directory..."
		mkdir -p "${DIR}"
	else
		echo "Path for ${KEY} exists and is a directory at '${DIR}'"
	fi
done

## Rotate log files if we already have some

for KEY in ${!LOG_FILES[@]}; do
	VAL="${LOG_FILES[${KEY}]}"
	if [ -e "${VAL}" ]; then
		echo "Rotating ${KEY} log file at '${VAL}'"
		mv "${VAL}" "${VAL}.prev"
		touch "${VAL}"
	fi
done

# Turn off parts of strict mode, we want the process to complete and
# print out errors if they happen.
set +o nounset -o pipefail +o errexit


## Begin building NEMESIS

echo "Building NEMESIS..."

this_dir="${PWD}"
trap "cd ${this_dir}" EXIT # If anything fails, go back to original directory

# Hold all the cleaned directories in an associative array so we don't clean them twice
declare -A cleaned_dirs
declare -A lib_comp_state
declare -A bin_comp_state

declare -A lib_comp_fail_msg
declare -A bin_comp_fail_msg


declare -A lib_log_start_ln
declare -A lib_log_end_ln
declare -A bin_log_start_ln
declare -A bin_log_end_ln

compilation_successful="${TRUE}"

for DIR in "${LIB_SRC_DIRS[@]}"; do
	#echo "  making libraries from '${REPO_DIR}/${DIR}'"
	
	lib_log_start_ln["${DIR}"]="$(wc -l ${LOG_FILES[LIB]} | awk '{print $1}')"
	echo -e "\n\n#\n# IN '${REPO_DIR}/${DIR}'\n#" >> ${LOG_FILES[LIB]}
	
	cd "${REPO_DIR}/${DIR}"
	
	# If the options are different we need to recompile
	fcomp_prev_path="_fcomp_lib_prev.log"
	if [ "${DIR}" == "FOVgreg" ]; then
		readarray fcomp_current <<<"${FCOMP} ${STATIC_FLAG} ${FCFLAGS1_FOVGREG}"
	else
		readarray fcomp_current <<<"${FCOMP} ${STATIC_FLAG} ${FCFLAGS1}"
	fi
	
	all_items_in_file "${fcomp_prev_path}" ${fcomp_current[@]}
	fcomp_prev_identical=$?
	
	# Clean for recompile if needed
	if ( [ "${DO_CLEAN}" -eq "${TRUE}" ] || [ "${fcomp_prev_identical}" -eq "${FALSE}" ] ) && [ "${cleaned_dirs[${DIR}]:-${FALSE}}" -eq "${FALSE}" ]; then
		cleaned_dirs["${DIR}"]="${TRUE}"
		make clean >> ${LOG_FILES[LIB]} 2>&1
		if [ "$?" -eq "${TRUE}" ]; then
			: # skip
			#echo "Clean SUCCEEDED"
		else
			#echo "Clean FAILED"
			lib_comp_state["${DIR}"]="${FALSE}"
			lib_comp_fail_msg["${DIR}"]="'make clean' failed."
		fi
	fi
	
	# Compile
	if [ "${DO_BUILD_LIBS}" -eq "${FALSE}" ]; then
		echo "SKIPPED   library compilation ${DIR}"
	else
		make lib >> ${LOG_FILES[LIB]} 2>&1
		if [ "$?" -eq "${TRUE}" ]; then
			#echo "Compilation SUCCEEDED"
			lib_comp_state["${DIR}"]="${TRUE}"
		else
			#echo "Compilation FAILED"
			lib_comp_state["${DIR}"]="${FALSE}"
			lib_comp_fail_msg["${DIR}"]="'make lib' failed."
		fi
	
		# Save options
		save_strings "${fcomp_prev_path}" ${fcomp_current[@]}
	fi
	
	lib_log_end_ln["${DIR}"]="$(wc -l ${LOG_FILES[LIB]} | awk '{print $1}')"
	
	
	if [ "${DO_BUILD_LIBS}" -eq "${FALSE}" ]; then
		echo "SKIPPED   library compilation ${DIR}"
	else
		# report compilation state
		ln_start=${lib_log_start_ln["${DIR}"]}
		ln_end=${lib_log_end_ln["${DIR}"]}
		if [ "${lib_comp_state[${DIR}]}" -eq "${TRUE}" ]; then
			#echo "SUCCEEDED '${DIR}' library compilation. Log at '${LOG_FILES[LIB]}' lines ${ln_start} to ${ln_end}"
			echo "SUCCEEDED library compilation '${DIR}'"
		else
			echo "FAILED    library compilation '${DIR}'"
			echo "    Reason: ${lib_comp_fail_msg["${DIR}"]}"
			echo "    Log   : '${LOG_FILES[LIB]}' lines ${ln_start} to ${ln_end}"
			compilation_successful="${FALSE}"
		fi
	fi
	
done

for DIR in "${BIN_SRC_DIRS[@]}"; do
	#echo "  making binaries from '${REPO_DIR}/${DIR}'"
	
	bin_log_start_ln["${DIR}"]="$(wc -l ${LOG_FILES[BIN]} | awk '{print $1}')"
	echo -e "\n\n#\n# IN '${REPO_DIR}/${DIR}'\n#" >> ${LOG_FILES[BIN]}
	
	cd "${REPO_DIR}/${DIR}"
	
	# If the options are different we need to recompile
	fcomp_prev_path="_fcomp_bin_prev.log"
	if [ "${DIR}" == "FOVgreg" ]; then
		readarray fcomp_current <<<"${FCOMP} ${STATIC_FLAG} ${FCFLAGS1_FOVGREG}"
	else
		readarray fcomp_current <<<"${FCOMP} ${STATIC_FLAG} ${FCFLAGS1}"
	fi
	
	all_items_in_file "${fcomp_prev_path}" ${fcomp_current[@]}
	fcomp_prev_identical=$?
	
	# Clean for recompile if needed
	if ( [ "${DO_CLEAN}" -eq "${TRUE}" ] || [ "${fcomp_prev_identical}" -eq "${FALSE}" ] ) && [ "${cleaned_dirs[${DIR}]:-${FALSE}}" -eq "${FALSE}" ]; then
		cleaned_dirs["${DIR}"]="${TRUE}"
		make clean >> ${LOG_FILES[BIN]} 2>&1
		if [ "$?" -eq "${TRUE}" ]; then
			: # skip
			#echo "Clean SUCCEEDED"
		else
			#echo "Clean FAILED"
			bin_comp_state["${DIR}"]="${FALSE}"
			bin_comp_fail_msg["${DIR}"]="'make clean' failed."
		fi
	fi
	
	
	# Compile
	if [ "${DO_BUILD_BINS}" -eq "${FALSE}" ]; then
		echo "SKIPPED   binary compilation ${DIR}"
	else
		make bin >> ${LOG_FILES[BIN]} 2>&1
		if [ "$?" -eq "${TRUE}" ]; then
			#echo "Compilation SUCCEEDED"
			bin_comp_state["${DIR}"]="${TRUE}"
		else
			#echo "Compilation FAILED"
			bin_comp_state["${DIR}"]="${FALSE}"
			bin_comp_fail_msg["${DIR}"]="'make bin' failed."
		fi
		# Save options
		save_strings "${fcomp_prev_path}" ${fcomp_current[@]}
	fi
	
	
	bin_log_end_ln["${DIR}"]="$(wc -l ${LOG_FILES[BIN]} | awk '{print $1}')"
	
	if [ "${DO_BUILD_BINS}" -eq "${FALSE}" ]; then
		echo "SKIPPED   binary compilation ${DIR}"
	else
		# Report compilation state
		ln_start=${bin_log_start_ln["${DIR}"]}
		ln_end=${bin_log_end_ln["${DIR}"]}
		if [ "${bin_comp_state[${DIR}]}" -eq "${TRUE}" ]; then
			#echo "SUCCEEDED '${DIR}' binary compilation. Log at '${LOG_FILES[BIN]}$' lines ${ln_start} to ${ln_end}"
			echo "SUCCEEDED binary compilation '${DIR}'"
		else
			echo "FAILED    binary compilation '${DIR}'"
			echo "    Reason: ${bin_comp_fail_msg["${DIR}"]}"
			echo "    Log   : '${LOG_FILES[BIN]}' lines ${ln_start} to ${ln_end}"
			compilation_successful="${FALSE}"
		fi
	fi
done

cd "${this_dir}"
trap - EXIT # remove trap

echo "Compilation Finished"
echo ""


compilation_warnings="$(grep -nH 'Warning:' ${LOG_FILES[@]})"
compilation_errors="$(grep -nH 'Error:' ${LOG_FILES[@]})"

if [ -n "${compilation_warnings}" ]; then
	echo "### START WARNINGS ###"
	echo "${compilation_warnings}"
	echo "###  END WARNINGS  ###"
	echo ""
fi

if [ -n "${compilation_errors}" ]; then
	echo "### START ERRORS ###"
	echo "${compilation_errors}"
	echo "###  END ERRORS  ###"
	echo ""
	
	compilation_successful="${FALSE}"
fi


if [ "${compilation_successful}" -eq "${TRUE}" ]; then
	echo "Compilation Succeeded"
	if [ "${DO_BUILD_BINS}" -eq "${TRUE}" ]; then
		echo "    Built binaries can be found in ${BIN}"
	fi
	if [ "${DO_BUILD_LIBS}" -eq "${TRUE}" ]; then
		echo "    Built libraries can be found in ${LIB}"
	fi
	if [ "${DO_INSTALL}" == "${TRUE}" ]; then
		if [ "${DO_BUILD_BINS}" -eq "${TRUE}" ]; then
			echo "    Copying binaries from '${BIN}' to '${INSTALL_BIN}'"
			cp "${BIN}"/* "${INSTALL_BIN}"
		fi
		#if [ "${DO_BUILD_LIBS}" -eq "${TRUE}" ]; then
		#	echo "    Copying libraries from '${LIB}' to '${INSTALL_LIB}'" # Libraries are statically linked so do not need to install them
		#	cp "${LIB}"/* "${INSTALL_LIB}"
		#fi
	else
		echo "Not installing binary and library files as '--no-install' was passed."
	fi
else
	echo "Compilation Failed"
	echo "    See logs of individual library and binary compilation steps for more details."
fi
