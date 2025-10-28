CC=g++
CXX=g++
CXXLD=g++
CCLD=gcc

CXXFLAGS= -g -Wall -I -I$  -pthread -fPIC -DPIC
CCFLAGS=$(CXXFLAGS)

ROOTCFLAGS   := $(shell ${ROOTSYS}/bin/root-config --cflags)
ROOTGLIBS    := $(shell ${ROOTSYS}/bin/root-config --glibs)
ROOTLDFLAGS  := $(shell ${ROOTSYS}/bin/root-config --ldflags)
CXXFLAGS += $(ROOTCFLAGS)

INCLUDES:= main.h diceboxinput.h subtractpb.h

OBJECTS:= main.o diceboxinput.o subtractpb.o

LIBS  = -lm $(ROOTGLIBS) -lz -lbz2

SRCS:= main.cpp diceboxinput.cpp subtractpb.cpp	

all: main

main:  $(SRCS) $(OBJECTS) $(INCLUDES) 
	$(CXX) -o DICEBOXINPUT_Analysis $(OBJECTS) $(CXXFLAGS) $(ROOTGLIBS) $(LIBS)

%.o: %.cpp ${INCLUDES} 
	$(CXX) $(CXXFLAGS) -c $< 
%.o: %.cxx ${INCLUDES}
	$(CXX) $(CXXFLAGS) -c $< 
%.o: %.c ${INCLUDES}
	$(CXX) $(CXXFLAGS) -c $< 

clean:
	rm -f *.o DICEBOXINPUT_Analysis
# DO NOT DELETE

print_env:
	@echo $(ROOTSYS)
	@echo $(ROOTCFLAGS)
	@echo $(ROOTGLIBS)
	@echo $(ROOTLDFLAGS)
