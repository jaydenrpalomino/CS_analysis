CC=g++
CXX=g++
CXXLD=g++
CCLD=gcc

CXXFLAGS= -g -Wall -I -I$ -pthread -fPIC -DPIC
CCFLAGS=$(CXXFLAGS)

ROOTCFLAGS   := $(shell ${ROOTSYS}/bin/root-config --cflags)
ROOTGLIBS    := $(shell ${ROOTSYS}/bin/root-config --glibs)
ROOTLDFLAGS  := $(shell ${ROOTSYS}/bin/root-config --ldflags)
CXXFLAGS += $(ROOTCFLAGS)

INCLUDES:= protonscalers.h subtract3D.h beammonitors.h main.h read_assay.h normfactor.h subtractpb.h norm_Au.h	transmission.h efficiencyfunction.h cross_section.h

OBJECTS:= protonscalers.o subtract3D.o beammonitors.o main.o read_assay.o normfactor.o subtractpb.o norm_Au.o transmission.o efficiencyfunction.o cross_section.o

LIBS  = -lm $(ROOTGLIBS) -lz -lbz2

SRCS:= protonscalers.cpp subtract3D.cpp beammonitors.cpp main.cpp read_assay.cpp normfactor.cpp subtractpb.cpp norm_Au.cpp transmission.cpp efficiencyfunction.cpp cross_section.cpp	

all: main

main:  $(SRCS) $(OBJECTS) $(INCLUDES) 
	$(CXX) -o LANSCE_Analysis $(OBJECTS) $(CXXFLAGS) $(ROOTGLIBS) $(LIBS)

%.o: %.cpp ${INCLUDES} 
	$(CXX) $(CXXFLAGS) -c $< 
%.o: %.cxx ${INCLUDES}
	$(CXX) $(CXXFLAGS) -c $< 
%.o: %.c ${INCLUDES}
	$(CXX) $(CXXFLAGS) -c $< 

clean:
	rm -f *.o LANSCE_Analysis
# DO NOT DELETE

print_env:
	@echo $(ROOTSYS)
	@echo $(ROOTCFLAGS)
	@echo $(ROOTGLIBS)
	@echo $(ROOTLDFLAGS)

