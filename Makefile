CXX ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wpedantic

lab1: main.cpp
	$(CXX) $(CXXFLAGS) main.cpp -o lab1

.PHONY: test run clean
test: lab1
	./lab1 --self-test

# Explicit assumptions: N=6, conductivity=50, cooling top/bottom, zero-temperature outer arc.
run: lab1
	./lab1 --plot

clean:
	rm -f lab1
