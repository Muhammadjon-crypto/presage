CXX ?= g++
CXXFLAGS = -O3 -march=native -std=c++17 -Wall -Wextra -fopenmp

all: afp

afp: src/main.cpp src/model.cpp src/model.h
	$(CXX) $(CXXFLAGS) -o afp src/main.cpp src/model.cpp

clean:
	rm -f afp *.csv

.PHONY: all clean
