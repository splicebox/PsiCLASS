CXX = g++
CXXFLAGS= -Wall -O3 #-g #-std=c++11 #-Wall #-g
#CXXFLAGS= -Wall -g #-std=c++11 #-Wall #-g

# Where htslib is: HTSLIB_PREFIX if given ("make HTSLIB_PREFIX=/path/to/dir"), then the active
# conda environment, then pkg-config, then the default directories of the compiler.
ifeq ($(HTSLIB_PREFIX),)
ifneq ($(CONDA_PREFIX),)
ifneq ($(wildcard $(CONDA_PREFIX)/include/htslib/sam.h),)
	HTSLIB_PREFIX = $(CONDA_PREFIX)
endif
endif
endif

COMMA = ,
ifneq ($(HTSLIB_PREFIX),)
	LINKPATH = -I$(HTSLIB_PREFIX)/include -L$(HTSLIB_PREFIX)/lib -Wl,-rpath,$(abspath $(HTSLIB_PREFIX))/lib
	HTSLIB_LIBS = -lhts
else
	# pkg-config gives -L only for directories the system does not search, so the programs need the rpath there.
	LINKPATH = $(shell pkg-config --cflags htslib 2>/dev/null) \
		$(patsubst -L%,-Wl$(COMMA)-rpath$(COMMA)%,$(shell pkg-config --libs-only-L htslib 2>/dev/null))
	HTSLIB_LIBS = $(shell pkg-config --libs htslib 2>/dev/null || echo -lhts)
endif
LINKFLAGS = $(HTSLIB_LIBS) -lm -lpthread
DEBUG=
OBJECTS = stats.o subexon-graph.o 

#asan=1
ifneq ($(asan),)
	CXXFLAGS+=-fsanitize=address -g
	LINKFLAGS+=-fsanitize=address -ldl -g
endif

all: subexon-info combine-subexons classes vote-transcripts junc grader trust-splice add-genename addXS

subexon-info: subexon-info.o $(OBJECTS)
	$(CXX) -o $@ $(LINKPATH) $(CXXFLAGS) $(OBJECTS) subexon-info.o $(LINKFLAGS)

combine-subexons: combine-subexons.o $(OBJECTS)
	$(CXX) -o $@ $(LINKPATH) $(CXXFLAGS) $(OBJECTS) combine-subexons.o $(LINKFLAGS)

classes: classes.o constraints.o transcript-decider.o $(OBJECTS)
	$(CXX) -o $@ $(LINKPATH) $(CXXFLAGS) $(OBJECTS) constraints.o transcript-decider.o classes.o $(LINKFLAGS)

trust-splice: trust-splice.o $(OBJECTS)
	$(CXX) -o $@ $(LINKPATH) $(CXXFLAGS) $(OBJECTS) trust-splice.o $(LINKFLAGS)

vote-transcripts: vote-transcripts.o $(OBJECTS)
	$(CXX) -o $@ $(LINKPATH) $(CXXFLAGS) $(OBJECTS) vote-transcripts.o $(LINKFLAGS)

junc: junc.o
	$(CXX) -o $@ $(LINKPATH) $(CXXFLAGS) junc.o $(LINKFLAGS)

grader: grader.o
	$(CXX) -o $@ $(LINKPATH) $(CXXFLAGS) grader.o $(LINKFLAGS)

addXS: addXS.o
	$(CXX) -o $@ $(LINKPATH) $(CXXFLAGS) addXS.o $(LINKFLAGS)

add-genename: add-genename.o
	$(CXX) -o $@ $(LINKPATH) $(CXXFLAGS) add-genename.o $(LINKFLAGS)

subexon-info.o: SubexonInfo.cpp alignments.hpp alignmentFile.hpp blocks.hpp support.hpp defs.h stats.hpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
combine-subexons.o: CombineSubexons.cpp alignments.hpp alignmentFile.hpp blocks.hpp support.hpp defs.h stats.hpp SubexonGraph.hpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
stats.o: stats.cpp stats.hpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
subexon-graph.o: SubexonGraph.cpp SubexonGraph.hpp 
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
constraints.o: Constraints.cpp Constraints.hpp SubexonGraph.hpp alignments.hpp alignmentFile.hpp BitTable.hpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
transcript-decider.o: TranscriptDecider.cpp TranscriptDecider.hpp Constraints.hpp BitTable.hpp alignments.hpp alignmentFile.hpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
classes.o: classes.cpp SubexonGraph.hpp SubexonCorrelation.hpp BitTable.hpp Constraints.hpp alignments.hpp alignmentFile.hpp TranscriptDecider.hpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
trust-splice.o: GetTrustedSplice.cpp alignments.hpp alignmentFile.hpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
vote-transcripts.o: Vote.cpp TranscriptDecider.hpp alignments.hpp alignmentFile.hpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
junc.o: FindJunction.cpp alignmentFile.hpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
grader.o: grader.cpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
addXS.o: AddXS.cpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)
add-genename.o: AddGeneName.cpp
	$(CXX) -c -o $@ $(LINKPATH) $(CXXFLAGS) $< $(LINKFLAGS)

clean:
	rm -f *.o *.gch subexon-info combine-subexons trust-splice vote-transcripts junc grader add-genename addXS
