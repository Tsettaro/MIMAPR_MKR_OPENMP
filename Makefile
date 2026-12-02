CXX ?= g++
NVCC ?= nvcc
CPPFLAGS ?= -Iinclude
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Wpedantic
NVCCFLAGS ?= -O2 -std=c++17 --fmad=false
CUDA_ARCH ?=
LDFLAGS ?=
LDLIBS ?=
SOURCES := $(wildcard src/*.cpp)
SERIAL_OBJECTS := $(patsubst src/%.cpp,build/serial/%.o,$(SOURCES))
OMP_OBJECTS := $(patsubst src/%.cpp,build/openmp/%.o,$(SOURCES))
CUDA_OBJECTS := $(patsubst src/%.cpp,build/cuda/%.o,$(SOURCES)) build/cuda/cuda_solver.o

.PHONY: all cuda test test-cuda benchmark clean
all: lab1_serial lab1_omp
cuda: lab1_cuda
lab1_serial: $(SERIAL_OBJECTS)
	$(CXX) $(CXXFLAGS) $(LDFLAGS) $^ $(LDLIBS) -o $@
lab1_omp: $(OMP_OBJECTS)
	$(CXX) $(CXXFLAGS) -fopenmp $(LDFLAGS) $^ $(LDLIBS) -o $@
lab1_cuda: $(CUDA_OBJECTS)
	$(NVCC) -ccbin $(CXX) $(CUDA_ARCH) -Xcompiler=-pthread $(LDFLAGS) $^ $(LDLIBS) -o $@
build/serial/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@
build/openmp/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -fopenmp -MMD -MP -c $< -o $@
build/cuda/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -pthread -DLAB1_CUDA -MMD -MP -c $< -o $@
build/cuda/%.o: src/%.cu
	@mkdir -p $(@D)
	$(NVCC) -ccbin $(CXX) $(CPPFLAGS) $(NVCCFLAGS) $(CUDA_ARCH) -MMD -MP -c $< -o $@
-include $(SERIAL_OBJECTS:.o=.d) $(OMP_OBJECTS:.o=.d) $(CUDA_OBJECTS:.o=.d)
test: all
	./lab1_serial --self-test
	OMP_NUM_THREADS=4 ./lab1_omp --self-test
test-cuda: lab1_cuda
	./lab1_cuda --self-test
benchmark: all
	python3 benchmark.py --threads 2
clean:
	rm -rf build
	rm -f lab1_serial lab1_omp lab1_cuda
