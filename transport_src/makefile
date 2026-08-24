ifndef PETSC_DIR
$(error PETSC_DIR must point to a PETSc installation)
endif
PETSC_ARCH ?= arch-linux-c-opt
include ${PETSC_DIR}/${PETSC_ARCH}/lib/petsc/conf/petscvariables
#include ${PETSC_DIR}/lib/petsc/conf/rules
#include ${PETSC_DIR}/lib/petsc/conf/test
# Compiler=mpiicpc
Compiler ?= mpicxx
CFLAGS= ${PETSC_CC_INCLUDES} ${CXX_FLAGS} ${CXXFLAGS} ${CPPFLAGS} ${PSOURCECXX} -std=c++11 -fopenmp -Wall -O3 -DNDEBUG
#-D_GLIBCXX_USE_CXX11_ABI=0

$(info VAR is $(CFLAGS))

all: transport

transport: BasicDataStructure.o UserSetting.o Transport.o main.o 
	$(Compiler) BasicDataStructure.o UserSetting.o Transport.o main.o -o transport ${PETSC_LIB} $(CFLAGS)
	
BasicDataStructure.o: BasicDataStructure.cpp
	$(Compiler)	-c BasicDataStructure.cpp $(CFLAGS)
	
UserSetting.o: UserSetting.cpp
	$(Compiler)	-c UserSetting.cpp $(CFLAGS)
	
Transport.o: Transport.cpp
	$(Compiler)	-c Transport.cpp $(CFLAGS)
	
main.o: main.cpp
	$(Compiler)	-c main.cpp $(CFLAGS)

clean:
	rm *o transport
