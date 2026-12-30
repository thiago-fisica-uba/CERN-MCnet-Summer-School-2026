# Build the programs and repeat the runs. It needs pythia8-config, rivet-config and yoda-config in the PATH.
CXX      ?= g++
CXXFLAGS := -O2 -std=c++17 -Wall $(filter-out -std=% -pedantic -W -Wshadow,$(shell pythia8-config --cxxflags)) \
            $(shell rivet-config --cppflags)
LDLIBS   := $(shell pythia8-config --ldflags) $(shell rivet-config --ldflags --libs)

# Some builds of Pythia, such as the one of conda-forge, do not find their data files without this variable.
export PYTHIA8DATA ?= $(shell pythia8-config --xmldoc)

PROGRAMS := bin/hello bin/ttbar bin/run_rivet
RUNS     := $(filter-out data/ttbar.yoda.gz,$(patsubst cards/%.cmnd,data/%.yoda.gz,$(wildcard cards/*.cmnd)))

.PHONY: all runs clean
.DELETE_ON_ERROR:

all: $(PROGRAMS)

bin/%: src/%.cc
	@mkdir -p $(@D)
	$(CXX) $(CXXFLAGS) $< -o $@ $(LDLIBS)

runs: $(RUNS) data/ttbar.yoda.gz

# Each run leaves its histograms and, in a text file, the final statistics of Pythia.
STATISTICS = sed -n '/Event and Cross Section/,$$p' bin/$(1).log > data/$(1).txt

data/ttbar.yoda.gz: cards/ttbar.cmnd | bin/ttbar
	bin/ttbar $< $@ > bin/ttbar.log
	$(call STATISTICS,ttbar)

# The histograms before finalization (/RAW) are dropped to keep the files small.
data/%.yoda.gz: cards/%.cmnd | bin/run_rivet
	bin/run_rivet -c $< -o bin/$*.yoda.gz > bin/$*.log
	yoda2yoda -M /RAW bin/$*.yoda.gz $@
	$(call STATISTICS,$*)

clean:
	rm -rf bin
