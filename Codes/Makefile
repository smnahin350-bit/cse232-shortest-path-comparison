# Build and run helpers.   Requires g++ (C++17) and make.
CXX      ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra
HDRS      = src/heap.hpp src/graph.hpp src/algorithms.hpp

all: bin/validate bin/experiments bin/demo

bin:
	mkdir -p bin results

bin/%: src/%.cpp $(HDRS) | bin
	$(CXX) $(CXXFLAGS) $< -o $@

validate: bin/validate
	./bin/validate

run: bin/experiments
	./bin/experiments

quick: bin/experiments
	./bin/experiments --quick --out results/quick_test.csv

demo: bin/demo
	./bin/demo

analyze:
	python3 src/analyze.py

clean:
	rm -rf bin

.PHONY: all validate run quick demo analyze clean