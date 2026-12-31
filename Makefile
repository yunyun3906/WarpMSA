# SPDX-License-Identifier: GPL-3.0-only
CXX ?= g++
CXXFLAGS ?= -O3 -march=native -Wall -Wextra
COMPILE = $(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++20 -fopenmp
PYTHON ?= python3
CUDA_HOME ?= /usr/local/cuda
ARCH ?= 86
NVCC ?= $(CUDA_HOME)/bin/nvcc
CUDA_COMPILE = "$(NVCC)" -std=c++17 -O3 -arch=sm_$(ARCH)
CUDA_LIBS = -L"$(CUDA_HOME)/lib64" -L"$(CUDA_HOME)/lib" -lcudart_static -ldl -lrt -pthread
SOURCES = $(addprefix src/,main.cpp profile.cpp dp.cpp tree.cpp refine.cpp gapopt.cpp score.cpp)
HEADERS = $(wildcard src/*.hpp)
PRIM = build/prim-$(ARCH).o build/consistency-$(ARCH).o
WAVE = build/wave-$(ARCH).o

.PHONY: all gpu wave check check-gpu check-wave check-accurate check-scores
check-scores:
	$(PYTHON) -B tests/score_contract.py

check-accurate: warpmsa | build
	$(COMPILE) tests/consistency.cpp -o build/consistency-test
	./build/consistency-test
	$(PYTHON) -B tests/posterior.py ./warpmsa
	$(PYTHON) -B tests/modes.py ./warpmsa

.DEFAULT_GOAL := all
all: warpmsa
gpu: warpmsa-gpu
wave: warpmsa-wave

warpmsa: $(SOURCES) $(HEADERS) Makefile
	$(COMPILE) $(SOURCES) $(LDFLAGS) -lz -o $@

build:
	mkdir -p $@

build/prim-$(ARCH).o: src/prim_device.cu src/prim_device.h Makefile | build
	$(CUDA_COMPILE) -c $< -o $@

build/consistency-$(ARCH).o: src/consistency.cu Makefile | build
	$(CUDA_COMPILE) -c $< -o $@

$(WAVE): src/wave.cu src/common.hpp Makefile | build
	$(CUDA_COMPILE) -c $< -o $@

warpmsa-gpu: $(SOURCES) $(HEADERS) src/prim_device.h $(PRIM) Makefile
	$(COMPILE) -DEXACT_CUDA $(SOURCES) $(PRIM) $(LDFLAGS) $(CUDA_LIBS) -lz -o $@

warpmsa-wave: $(SOURCES) $(HEADERS) src/prim_device.h $(PRIM) $(WAVE) Makefile
	$(COMPILE) -DEXACT_CUDA -DEXACT_WAVE $(SOURCES) $(PRIM) $(WAVE) $(LDFLAGS) $(CUDA_LIBS) -lz -o $@

build/profile-test: src/profile.cpp src/common.hpp Makefile | build
	$(COMPILE) -DEXACT_PROFILE_SELFTEST $< $(LDFLAGS) -o $@

build/score-test: src/score.cpp src/common.hpp Makefile | build
	$(COMPILE) -DEXACT_SCORE_SELFTEST $< $(LDFLAGS) -o $@

build/wave-test-$(ARCH): src/wave.cu src/common.hpp src/dp.cpp src/profile.cpp src/simd.hpp Makefile | build
	$(CUDA_COMPILE) -DEXACT_WAVE_SELFTEST -c $< -o $@.o
	$(COMPILE) src/dp.cpp src/profile.cpp $@.o $(LDFLAGS) $(CUDA_LIBS) -o $@

check: warpmsa build/profile-test build/score-test
	./build/profile-test
	./build/score-test
	$(PYTHON) tests/smoke.py ./warpmsa

check-gpu: warpmsa-gpu
	$(PYTHON) tests/smoke.py ./warpmsa-gpu --gpu
	$(PYTHON) tests/modes.py ./warpmsa-gpu --cuda

check-wave: warpmsa-wave build/wave-test-$(ARCH)
	./build/wave-test-$(ARCH)
	$(PYTHON) tests/smoke.py ./warpmsa-wave --gpu
