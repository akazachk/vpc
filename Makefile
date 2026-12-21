### Makefile for vpc project
# If there are errors, debug with
#   make --just-print
# or check defined variables with
#   make --print-data-base
# You can also use
#   make --warn-undefined-variables
### Shell type ###
# REMEMBER: use hard tabs only in a makefile
HOSTNAME := $(shell hostname)
UNAME := $(shell uname)
ARCH := $(shell uname -m)
ifeq ($(ARCH),x86_64)
	ARCH=x86-64
endif
ifeq ($(UNAME),Linux)
  CC     = g++
  SYSTEM = ${ARCH}_linux
endif
ifeq ($(UNAME),Darwin)
  CC     = clang++
  SYSTEM = ${ARCH}_osx
endif
RM = rm -f

### Build type ###
# Choose 'debug' or 'release'
# Can also be chosen through make "BUILD_CONFIG=XX" from command line 
# Or one can call make debug or make release directly
BUILD_CONFIG = release
BUILD_CONFIG = debug

### Variables user should set ###
ifeq ($(REPOS_DIR),)
	REPOS_DIR=${PWD}/..
endif
PROJ_DIR=${PWD}
#COIN_VERSION = 2.9
#COIN_VERSION = 2.9r2376
#COIN_VERSION = 2.10
COIN_VERSION = trunk
ifeq (${COIN_OR_HOME},)
	COIN_OR = $(PROJ_DIR)/lib/Cbc-$(COIN_VERSION)
else
	COIN_OR = ${COIN_OR_HOME}
endif
#COIN_OR = ${REPOS_DIR}/coin-or/Cbc-trunk_test

ifeq ($(USER),otherperson)
  #COIN_OR = enter/dir/here

  # Optional (for testing branch and bound or enabling certain functions):
  #GUROBI_DIR = enter/dir/here
  #GUROBI_LINK="gurobi80"
  #CPLEX_DIR = enter/dir/here
endif

# For RF
ifeq ($(USER),"queen")
 CPLEX_DIR = /opt/ibm/ILOG/CPLEX_Studio128/cplex
endif

# rossobianco
ifeq ($(USER),kazaalek)
  GUROBI_LINK = gurobi91
	GUROBI_DIR = ${GUROBI_HOME}
  #CPLEX_DIR = /home/ibm/cplex/20.1/cplex
	CPLEX_DIR = ${CPLEX_HOME}
	COIN_OR = /local_workspace/$(USER)/coin-or/Cbc-$(COIN_VERSION)
endif

ifeq ($(USER),akazachkov)
	ifeq ($(UNAME),Linux)
	  not_hpg =
		ifeq ($(HOSTNAME),ISE-D41L3Q3)
			not_hpg = true
		endif
		ifeq ($(HOSTNAME),rupert0)
			not_hpg = true
		endif
		ifeq ($(HOSTNAME),rupert1)
			not_hpg = true
		endif
		ifeq ($(HOSTNAME),rupert2)
			not_hpg = true
		endif
		ifeq ($(HOSTNAME),rupert3)
			not_hpg = true
		endif
		ifeq ($(HOSTNAME),rupert4)
			not_hpg = true
		endif
		ifeq ($(HOSTNAME),rupert5)
			not_hpg = true
		endif
		ifeq ($(HOSTNAME),rupert6)
			not_hpg = true
		endif

		ifdef not_hpg
			GUROBI_LINK = ${GRB_LINK}
			GUROBI_DIR = ${GUROBI_HOME}
			CPLEX_DIR = ${CPLEX_HOME}
		else
			# HiPerGator
			COIN_OR = ${HOME}/repos/coin-or/Cbc-$(COIN_VERSION)
			GUROBI_LINK = gurobi95
			GUROBI_DIR = ${GUROBI_LOCAL}
			CPLEX_DIR = ${CPLEX_HOME}
			CONDA_LIB = ${HOME}/.conda/envs/vpc/lib
		endif
	endif
	# MacStudio
  ifeq ($(UNAME),Darwin)
    GUROBI_LINK = gurobi110
    GUROBI_DIR = ${GUROBI_HOME}
    CPLEX_DIR = ${CPLEX_HOME}
  endif
endif

ifeq ($(USER),akazachk)
	# ComputeCanada
  ifeq ($(UNAME),Linux)
	  COIN_OR = ${HOME}/projects/def-alodi/$(USER)/coin-or/Cbc-$(COIN_VERSION)
    GUROBI_LINK = gurobi91
    GUROBI_DIR = ${GUROBI_LOCAL}
    CPLEX_DIR = ${CPLEX_HOME}
  endif
  ifeq ($(UNAME),Darwin)
    GUROBI_LINK = gurobi130
    GUROBI_DIR = ${GUROBI_HOME}
    CPLEX_DIR = ${CPLEX_HOME}
  endif
endif

# Options for solvers
USE_COIN   = 1
USE_CLP    = 1
USE_CBC    = 1
USE_GUROBI = 1
USE_CPLEX  = 0
USE_CLP_SOLVER = 1
USE_CPLEX_SOLVER = 0
CALC_COND_NUM = 0
# Eigen (header-only) for computing Farkas certificates of cuts in src/cut/strengthen.cpp; set EIGEN_DIR to the directory holding Eigen/
USE_EIGEN = 0
EIGEN_DIR = /usr/include/eigen3

# Concerning executable
EXECUTABLE_STUB = vpc
SRC_DIR = src
MAIN_SRC = main.cpp
DIR_LIST = $(SRC_DIR) $(SRC_DIR)/branch $(SRC_DIR)/cut $(SRC_DIR)/disjunction $(SRC_DIR)/utility

# Code version
VPC_VERSION 		= $(shell git log -1 --pretty=format:"%H")
VPC_CBC_VERSION = $(shell git -C ${COIN_OR}/Cbc log -1 --pretty=format:"%H")
VPC_CLP_VERSION = $(shell git -C ${COIN_OR}/Clp log -1 --pretty=format:"%H")

SOURCES = \
		branch/CbcBranchStrongDecision.cpp \
		branch/CbcCompareBFS.cpp \
		branch/OsiChooseStrongCustom.cpp \
    utility/nbspace.cpp \
    utility/OsiProblemData.cpp \
    utility/preprocess.cpp \
    utility/SolverHelper.cpp \
		utility/utility.cpp \
		utility/VPCSolverInterface.cpp \
		branch/VPCEventHandler.cpp \
		cut/CglVPC.cpp \
		cut/CutHelper.cpp \
		cut/CutIO.cpp \
    cut/PRLP.cpp \
    disjunction/Disjunction.cpp \
    disjunction/DisjunctionUtility.cpp \
    disjunction/PartialBBDisjunction.cpp \
    disjunction/SplitDisjunction.cpp \
    disjunction/DisjunctionIO.cpp \
    disjunction/VPCDisjunction.cpp

# For running tests (need not include these or main if releasing code to others)
DIR_LIST += $(SRC_DIR)/test
SOURCES += test/analysis.cpp test/BBHelper.cpp test/DisjunctionHelper.cpp 
ifeq ($(CALC_COND_NUM), 1)
	SOURCES += test/condition_number.cpp
endif

### Set build values based on user variables ###
ifeq ($(BUILD_CONFIG),debug)
  # "Debug" build - no optimization, include debugging symbols, and keep inline functions
	SOURCES += utility/debug.cpp utility/vpc_debug.cpp
  OUT_DIR = Debug
  DEBUG_FLAG = -g3
  OPT_FLAG = -O0
  DEFS = -DTRACE -DPRINT_LP_WITH_CUTS -DVPC_VERSION="\#${VPC_VERSION}"
  # message-length sets line wrapping for error messages; 0 = no line wrapping
	# PIC stands for "position-independent code" to generate machine code that
	# can be loaded at different memory addresses, such as by using relative rather than absolute jumps
	# which is needed for shared libraries
  EXTRA_FLAGS = -fmessage-length=0 -fPIC
  ifeq ($(CC),g++)
    ifneq ($(USE_CPLEX),1)
      EXTRA_FLAGS += -fkeep-inline-functions 
    endif
  endif
endif
ifeq ($(BUILD_CONFIG),release)
  # "Release" build - maximum optimization, no debug symbols
  OUT_DIR = Release
  DEBUG_FLAG = 
  OPT_FLAG = -O3
  DEFS = -DVPC_VERSION="\#${VPC_VERSION}"
  EXTRA_FLAGS = -fmessage-length=0 -ffast-math -fPIC
endif
ifeq ($(USE_COIN),1)
  DEFS += -DUSE_COIN
endif
ifeq ($(USE_CLP),1)
  DEFS += -DUSE_CLP
  DEFS += -DVPC_CLP_VERSION="\#${VPC_CLP_VERSION}"
endif
ifeq ($(USE_CLP_SOLVER),1)
  DEFS += -DUSE_CLP_SOLVER
endif
ifeq ($(USE_CBC),1)
  DEFS += -DUSE_CBC
  DEFS += -DVPC_CBC_VERSION="\#${VPC_CBC_VERSION}"
  SOURCES += test/CbcHelper.cpp
endif
ifeq ($(USE_GUROBI),1)
  DEFS += -DUSE_GUROBI
  SOURCES += test/GurobiHelper.cpp
  GUROBI_INC="${GUROBI_DIR}/include"
  GUROBI_LIB="${GUROBI_DIR}/lib"
endif
ifeq ($(USE_CPLEX),1)
  DEFS += -DIL_STD -DUSE_CPLEX
  SOURCES += test/CplexHelper.cpp
  CPLEX_INC = $(CPLEX_DIR)/include
  CPLEX_LIB = $(CPLEX_DIR)/lib/$(SYSTEM)/static_pic
endif
ifeq ($(USE_CPLEX_SOLVER),1)
  DEFS += -DUSE_CPLEX_SOLVER
endif
ifeq ($(COIN_VERSION),2.10)
  DEFS += -DCBC_VERSION_210PLUS -DSAVE_NODE_INFO
endif
ifeq ($(COIN_VERSION),trunk)
  DEFS += -DCBC_VERSION_210PLUS -DCBC_TRUNK -DSAVE_NODE_INFO
endif
ifeq ($(CALC_COND_NUM),1)
	DEFS += -DCALC_COND_NUM
endif

# Farkas certificates of disjunctive cuts and monoidal strengthening (library code: nothing in the default vpc run calls it)
SOURCES += cut/strengthen.cpp utility/verify.cpp
ifeq ($(USE_EIGEN),1)
  DEFS += -DUSE_EIGEN
  SOURCES += utility/eigen.cpp
endif

EXECUTABLE = $(OUT_DIR)/$(EXECUTABLE_STUB)

# It is important that the only thing that changes about these directories
# is OUT_DIR depending on whether it is the debug or release build
# This is because later (building dependencies, archive file, cleaning, etc.)
# depends on this fact (when doing *_debug targets)
OBJ_DIR = $(OUT_DIR)/$(SRC_DIR)
OUT_DIR_LIST = $(addprefix $(OUT_DIR)/,$(DIR_LIST))
OBJECTS = $(SOURCES:.cpp=.o)
OUT_OBJECTS = $(addprefix $(OBJ_DIR)/,$(OBJECTS))
MAIN_OBJ = $(addprefix $(OBJ_DIR)/,$(MAIN_SRC:.cpp=.o))

# Catch2 unit tests (`make unit_test`): every src/test/Test*.cpp, plus the one Catch main in src/test/unit_test_main.cpp,
# linked with the project objects (not main.o) into $(OUT_DIR)/vpc_unit_test.
# These are not part of $(EXECUTABLE), so the default build does not change.
# Helpers used only by the tests (e.g., the cut-validity check in src/test/CutValidity.cpp) are listed in UNIT_TEST_HELPER_SOURCES.
UNIT_TEST_HELPER_SOURCES = test/CutValidity.cpp
UNIT_TEST_SOURCES = test/unit_test_main.cpp $(UNIT_TEST_HELPER_SOURCES) $(patsubst $(SRC_DIR)/%,%,$(sort $(wildcard $(SRC_DIR)/test/Test*.cpp)))
UNIT_TEST_OBJECTS = $(addprefix $(OBJ_DIR)/,$(UNIT_TEST_SOURCES:.cpp=.o))
UNIT_TEST_EXECUTABLE = $(OUT_DIR)/$(EXECUTABLE_STUB)_unit_test
# Arguments passed to the Catch2 binary, e.g., make unit_test UNIT_TEST_ARGS="[smoke]"
UNIT_TEST_ARGS =

# Set includes
APPLINCLS = -Iinclude -Iinclude/test -Iinclude/common

APPLLIB = -lm -lz -lbz2 -lreadline
ifeq ($(UNAME),Linux)
	ifeq ($(USER),akazachkov)
		ifneq (${CONDA_LIB},)
			APPLLIB += -L${CONDA_LIB}
	  endif
	endif
endif

# Linker
CFLAGS = -Wall -MMD -MP
CFLAGS += -m64 $(DEBUG_FLAG) $(OPT_FLAG) $(EXTRA_FLAGS)
CXXFLAGS = $(CFLAGS) -std=c++17
#CXXFLAGS = $(CFLAGS) -std=c++17 -Wextra -Wpedantic
CXXLINKFLAGS += -std=c++17
ifeq ($(CC),clang++)
  CXXFLAGS += -Wno-gnu-zero-variadic-macro-arguments
  #CXXFLAGS += -stdlib=libc++ 
  #CXXLINKFLAGS += -stdlib=libc++ 
  APPLLIB += -framework Accelerate
endif
ifeq ($(CC),g++)
  ifneq (${ENV_BLAS_LIB},)
    APPLLIB += -L${ENV_BLAS_LIB} -lblas
  endif
  ifneq (${ENV_LAPACK_LIB},)
    APPLLIB += -L${ENV_LAPACK_LIB} -llapack
  endif
endif

# Set up COIN-OR stuff
ifeq ($(USE_COIN),1)
	# If not defined for the environment, define CBC / BCP here
	ifeq ($(BUILD_CONFIG),debug)
		CBC = $(COIN_OR)/buildg
	endif
	ifeq ($(BUILD_CONFIG),release)
		CBC = $(COIN_OR)/build
	endif
	CBClib = $(CBC)/lib
	# When switching from svn to coinbrew, the new include directory is coin-or not coin
	ifeq ($(COIN_VERSION),trunk)
		CBCinc = $(CBC)/include/coin-or
  else
		CBCinc = $(CBC)/include/coin
	endif
	APPLINCLS += -isystem $(CBCinc)
	# all_cuts_on and heuristics_on in Cbc (src/test/CbcHelper.cpp) add the cut generators and heuristics of the cbc executable.
	# Cbc trunk exports the executable's setup code from commit 6ea8f548 (2026-11-12) on (the newest piece is the parameter STOPCUTSDEPTH);
	# with it, CBC_TRUNK_6EA8F548PLUS is defined and the trunk executable's defaults are used.
	# With any other Cbc (2.10.x, or an older trunk), the Cbc 2.10.12 executable's defaults, written out in CbcHelper.cpp, are used.
	# CBC_DEFAULTS=2.10.12 forces the latter with any Cbc (rebuild CbcHelper.cpp after changing it, e.g., make clean first).
	CBC_DEFAULTS ?= auto
	ifeq ($(filter auto 2.10.12,$(CBC_DEFAULTS)),)
$(error CBC_DEFAULTS must be auto or 2.10.12, not $(CBC_DEFAULTS))
	endif
	ifeq ($(COIN_VERSION)$(CBC_DEFAULTS),trunkauto)
		ifeq ($(shell grep -qs STOPCUTSDEPTH $(CBCinc)/CbcParam.hpp && grep -qs resolveRootCutSettings $(CBCinc)/CbcSolverCutSetup.hpp && echo yes),yes)
			DEFS += -DCBC_TRUNK_6EA8F548PLUS
		endif
	endif
	# Say which set is used, once (not when only passing on to make debug or make release, nor for a Cbc that is not installed)
	#ifneq ($(wildcard $(CBCinc)),)
	#	ifeq ($(filter debug release,$(MAKECMDGOALS)),)
	#		ifneq ($(filter -DCBC_TRUNK_6EA8F548PLUS,$(DEFS)),)
#$(info Cbc in $(CBCinc): bb_strategy all_cuts_on and heuristics_on use the Cbc trunk executable defaults (>= 6ea8f548))
#			else
#$(info Cbc in $(CBCinc): bb_strategy all_cuts_on and heuristics_on use the Cbc 2.10.12 executable defaults)
#			endif
#		endif
#	endif
	APPLLIB += -L$(CBClib)
  CXXLINKFLAGS += -Wl,-rpath $(CBClib)
	ifeq ($(USE_CBC),1)
		#APPLLIB += -lCbcSolver
		APPLLIB += -lCbc
	endif
  ifeq ($(USE_CLP),1)
    APPLLIB += -lOsiClp
  endif
  APPLLIB += -lCgl
  APPLLIB += -lOsi
  ifeq ($(USE_CLP),1)
    APPLLIB += -lClp
  endif
  APPLLIB += -lCoinUtils
endif
ifeq ($(USE_GUROBI),1)
  APPLINCLS += -isystem ${GUROBI_INC}
  APPLLIB   += -L${GUROBI_LIB} -lgurobi_c++ -l${GUROBI_LINK} -lm
endif
ifeq ($(USE_CPLEX),1)
  APPLINCLS      += -isystem "$(CPLEX_INC)"
  APPLLIB        += -L${CPLEX_LIB} -lilocplex -lcplex -lm -lpthread -ldl
  CXXLINKFLAGS   += -Wl,-rpath $(CPLEX_LIB)
  #APPLLIB       += -lOsiCpx
endif
ifeq ($(USE_EIGEN),1)
  APPLINCLS += -isystem $(EIGEN_DIR)
endif

### Targets ###
all: | directories $(EXECUTABLE)
debug: FORCE
	@$(MAKE) "BUILD_CONFIG=debug"
release: FORCE
	@$(MAKE) "BUILD_CONFIG=release"

$(EXECUTABLE): $(MAIN_OBJ) $(OUT_OBJECTS)
		@echo ' '
		@echo 'Building target: $@'
		@echo 'Invoking' $(CC) 'linker'
		$(CC) $(DEFS) $(CXXLINKFLAGS) $(APPLINCLS) -o $@ $^ $(APPLLIB)

$(UNIT_TEST_EXECUTABLE): $(UNIT_TEST_OBJECTS) $(OUT_OBJECTS)
		@echo ' '
		@echo 'Building target: $@'
		@echo 'Invoking' $(CC) 'linker'
		$(CC) $(DEFS) $(CXXLINKFLAGS) $(APPLINCLS) -o $@ $^ $(APPLLIB)

# The tests find data/instances through VPC_PROJ_DIR (or the environment variable VPC_DIR at run time)
$(UNIT_TEST_OBJECTS): DEFS += -DVPC_PROJ_DIR="\"$(PROJ_DIR)\""

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp
		@echo ' '
		@echo 'Building target: $@'
		@echo 'Invoking' $(CC) 'compiler'
		$(CC) $(CXXFLAGS) $(DEFS) $(APPLINCLS) -c $< -o $@ 
		@echo 'Finished building: $@'

### Archive file ###
AR = ar
AR_FLAGS = -rcs
LIB_DIR=lib
archive_%:
	@$(MAKE) archive "BUILD_CONFIG=$*"

archive: | lib_directory $(OUT_DIR)/lib$(EXECUTABLE_STUB).a
	  @cp ${OUT_DIR}/lib${EXECUTABLE_STUB}.a ${LIB_DIR}/lib${EXECUTABLE_STUB}.a

$(OUT_DIR)/lib$(EXECUTABLE_STUB).a: $(OUT_OBJECTS)
		@echo ' '
		@echo 'Making archive file: $@'
		@echo 'Invoking archiver'
		$(AR) $(AR_FLAGS) $@ $^
		@echo 'Finished making archive'

### Shared object library file ###
SO_TARGET_STUB = $(LIB_DIR)/lib$(EXECUTABLE_STUB)
ifeq ($(UNAME),Linux)
  SO_TARGET = $(SO_TARGET_STUB).so
  SO_FLAGS = -shared
endif
ifeq ($(UNAME),Darwin)
  SO_TARGET = $(SO_TARGET_STUB).dylib
  #SO_FLAGS += -undefined dynamic_lookup
  SO_FLAGS += -dynamiclib
endif
shared_lib_%:
	@$(MAKE) shared_lib "BUILD_CONFIG=$*"

shared_lib: $(SO_TARGET)

$(SO_TARGET): $(OUT_OBJECTS)
		@echo ' '
		@echo 'Making shared object library file: $@'
		$(CC) $(DEFS) $(CXXLINKFLAGS) $(APPLINCLS) $(SO_FLAGS) -o $@ $^ $(APPLLIB)
		@echo 'Finished making shared object library file'

### Dependencies ###
# Dependencies (the -include says to ignore errors)
DEPENDENCIES = $(OUT_OBJECTS:.o=.d) $(MAIN_OBJ:.o=.d) $(UNIT_TEST_OBJECTS:.o=.d)
-include $(DEPENDENCIES)

### Phony ###
#.PHONY = \
#		all \
#		clean clean_debug distclean_debug clean_release distclean_release \
#		directories dir_debug dir_release dir_lib_debug dir_lib_release \
#   lib_directory \
#		print print_dep \
#		archive_debug archive_release archive

.PHONY = all clean directories distclean doxygen print test

### Docs ###
doxygen: FORCE
	@doxygen

### Cleaning ###
clean_%: FORCE
	@$(MAKE) clean "BUILD_CONFIG=$*"
distclean_%: FORCE
	@$(MAKE) distclean "BUILD_CONFIG=$*"

clean: FORCE
	@$(RM) $(MAIN_OBJ) $(OUT_OBJECTS) $(EXECUTABLE) $(OUT_DIR)/lib$(EXECUTABLE_STUB).a $(UNIT_TEST_OBJECTS) $(UNIT_TEST_EXECUTABLE)

distclean: FORCE
	@$(RM) $(MAIN_OBJ) $(OUT_OBJECTS) $(EXECUTABLE) $(DEPENDENCIES) $(OUT_DIR)/lib$(EXECUTABLE_STUB).a $(LIB_DIR)/lib$(EXECUTABLE_STUB).a $(UNIT_TEST_OBJECTS) $(UNIT_TEST_EXECUTABLE)

### Making directories that you need ###
MKDIR_P = mkdir -p

dir_%: FORCE
	@$(MAKE) directories "BUILD_CONFIG=$*"
directories: $(OUT_DIR_LIST)
$(OUT_DIR_LIST):
	$(MKDIR_P) $(OUT_DIR_LIST)

dir_lib_%: FORCE
	@$(MAKE) dir_lib "BUILD_CONFIG=$*"
dir_lib: FORCE
	$(MKDIR_P) $(LIB_DIR)
lib_directory: $(LIB_DIR)
$(LIB_DIR):
	$(MKDIR_P) $(LIB_DIR)

test_%: FORCE
	@$(MAKE) test "BUILD_CONFIG=$*"
test: FORCE
	@$(EXECUTABLE) -f test/bm23.mps.gz -d 2

# Catch2 unit tests (src/test/Test*.cpp); builds and runs $(UNIT_TEST_EXECUTABLE)
# With BUILD_CONFIG=debug (the default), COIN-OR is taken from $(COIN_OR)/buildg;
# to use a release COIN-OR build, run make unit_test_release, or pass CBC=/path/to/coin/build
unit_test_debug: FORCE
	@$(MAKE) unit_test "BUILD_CONFIG=debug"
unit_test_release: FORCE
	@$(MAKE) unit_test "BUILD_CONFIG=release"
unit_test: | directories $(UNIT_TEST_EXECUTABLE)
	cd $(PROJ_DIR) && $(UNIT_TEST_EXECUTABLE) $(UNIT_TEST_ARGS)

# Unit test for saving/loading cuts (needs only Osi, CoinUtils, and zlib)
unit_test_cutio: FORCE
	$(CC) $(CXXFLAGS) $(DEFS) $(APPLINCLS) -I$(PROJ_DIR)/include $(PROJ_DIR)/test/test_cut_io.cpp $(SRC_DIR)/cut/CutIO.cpp -o $(PROJ_DIR)/test/test_cut_io $(CXXLINKFLAGS) -L$(CBClib) -lOsi -lCoinUtils -lz
	$(PROJ_DIR)/test/test_cut_io
	@rm -f $(PROJ_DIR)/test/test_cut_io

# Unit test for the finiteness check of cuts (isCutFinite in CutHelper.hpp, used by the Gurobi user cut callback);
# header-only. Always built with -O3 -ffast-math, as the release build is, whatever BUILD_CONFIG is,
# because -ffast-math is the case the check must survive (std::isfinite can be folded to true there)
unit_test_cut_finite: FORCE
	$(CC) -Wall -O3 -ffast-math -std=c++17 -I$(PROJ_DIR)/include/common $(PROJ_DIR)/test/test_cut_finite.cpp -o $(PROJ_DIR)/test/test_cut_finite
	$(PROJ_DIR)/test/test_cut_finite; status=$$?; rm -f $(PROJ_DIR)/test/test_cut_finite; exit $$status

# Unit test for Disjunction::getSolverForTerm: the term solver includes the common inequalities (issue #98)
unit_test_disj_term: FORCE
	$(CC) $(CXXFLAGS) $(DEFS) $(APPLINCLS) -I$(PROJ_DIR)/include $(PROJ_DIR)/test/test_disjunction_term.cpp $(SRC_DIR)/disjunction/Disjunction.cpp $(SRC_DIR)/utility/SolverHelper.cpp $(SRC_DIR)/utility/utility.cpp -o $(PROJ_DIR)/test/test_disjunction_term $(CXXLINKFLAGS) -L$(CBClib) -lCbc -lCgl -lOsiClp -lClp -lOsi -lCoinUtils -lz
	$(PROJ_DIR)/test/test_disjunction_term; status=$$?; rm -f $(PROJ_DIR)/test/test_disjunction_term; exit $$status

# Check that VPCs on instances with ranged rows (miplib2/cracpb1, test/bm23_negL) are valid (issue #104)
# Needs the vpc executable of this BUILD_CONFIG to be built first, e.g., make release, then make unit_test_cut_validity BUILD_CONFIG=release
unit_test_cut_validity: FORCE
	$(CC) $(CXXFLAGS) $(DEFS) $(APPLINCLS) -I$(PROJ_DIR)/include $(PROJ_DIR)/test/test_cut_validity.cpp $(SRC_DIR)/cut/CutIO.cpp -o $(PROJ_DIR)/test/test_cut_validity $(CXXLINKFLAGS) -L$(CBClib) -lCbc -lCgl -lOsiClp -lClp -lOsi -lCoinUtils -lz
	cd $(PROJ_DIR) && test/run_cut_validity_test.sh $(EXECUTABLE) $(PROJ_DIR)/test/test_cut_validity; status=$$?; rm -f $(PROJ_DIR)/test/test_cut_validity; exit $$status

print: FORCE
	$(info UNAME: ${UNAME})
	$(info CC: ${CC})
	$(info COIN_OR: ${COIN_OR})
	$(info CPLEX_DIR: ${CPLEX_DIR})
	$(info GUROBI_DIR: ${GUROBI_DIR})
	$(info GUROBI_LINK: ${GUROBI_LINK})
	$(info USE_COIN: ${USE_COIN})
	$(info USE_CLP: ${USE_CLP})
	$(info USE_CBC: ${USE_CBC})
	$(info USE_GUROBI: ${USE_GUROBI})
	$(info USE_CPLEX: ${USE_CPLEX})
	$(info OUT_DIR: ${OUT_DIR})
	$(info DEBUG_FLAG: ${DEBUG_FLAG})
	$(info OPT_FLAG: ${OPT_FLAG})
	$(info DEFS: ${DEFS})
	$(info EXTRA_FLAGS: ${EXTRA_FLAGS})
	$(info LIB_DIR: ${LIB_DIR})
	$(info SOURCES: ${SOURCES})
	$(info OUT_OBJECTS: ${OUT_OBJECTS})
	$(info VPC_VERSION: ${VPC_VERSION})
	$(info VPC_CBC_VERSION: ${VPC_CBC_VERSION})
	$(info VPC_CLP_VERSION: ${VPC_CLP_VERSION})

print_dep: FORCE
	$(info DEPENDENCIES: ${DEPENDENCIES})

FORCE: 
