SHELL := /bin/sh

CXX ?= g++
MPICXX ?= mpic++
MPIRUN ?= mpirun
MPIRUN_FLAGS ?= --use-hwthread-cpus --bind-to none
VENV_PYTHON := $(HOME)/venvs/genomealign/bin/python
PYTHON ?= $(if $(wildcard $(VENV_PYTHON)),$(VENV_PYTHON),python3)
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Wpedantic
OMPFLAGS := -fopenmp
CPPFLAGS ?= -Iinclude
BUILD_DIR := build

HEADERS := $(wildcard include/*.h)
CORE_SOURCES := src/smith_waterman_serial.cpp src/smith_waterman_openmp.cpp \
                src/reference_search.cpp src/json_output.cpp src/cli.cpp
ENGINE_SOURCES := src/main.cpp $(CORE_SOURCES)
MPI_SOURCES := src/smith_waterman_mpi.cpp src/smith_waterman_hybrid.cpp $(CORE_SOURCES)
TEST_SOURCES := tests/test_smith_waterman.cpp $(CORE_SOURCES)

PROGRAM := $(BUILD_DIR)/genome_align
MPI_PROGRAM := $(BUILD_DIR)/genome_align_mpi
UNIT_TEST := $(BUILD_DIR)/test_smith_waterman

HAVE_MPI := $(shell command -v $(MPICXX) >/dev/null 2>&1 && echo yes)
ALL_TARGETS := $(PROGRAM) $(if $(HAVE_MPI),$(MPI_PROGRAM))

.PHONY: all mpi test test-cpp test-mpi test-python test-legacy benchmark clean

all: $(ALL_TARGETS)

mpi: $(MPI_PROGRAM)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(PROGRAM): $(ENGINE_SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(OMPFLAGS) $(ENGINE_SOURCES) -o $@

$(MPI_PROGRAM): $(MPI_SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(MPICXX) $(CPPFLAGS) $(CXXFLAGS) $(OMPFLAGS) $(MPI_SOURCES) -o $@

$(UNIT_TEST): $(TEST_SOURCES) $(HEADERS) | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(OMPFLAGS) $(TEST_SOURCES) -o $@

test-cpp: $(PROGRAM) $(UNIT_TEST)
	$(UNIT_TEST)
	$(PYTHON) tests/test_cli.py $(PROGRAM)

test-mpi: $(MPI_PROGRAM) $(PROGRAM)
	MPIRUN="$(MPIRUN)" MPIRUN_FLAGS="$(MPIRUN_FLAGS)" \
		$(PYTHON) tests/test_mpi.py $(PROGRAM) $(MPI_PROGRAM)

test-python: all
	$(PYTHON) -m unittest discover -s tests -p "test_py_*.py" -v

# Earlier sequential-only prototype (backend/app.py), kept for history.
test-legacy: $(PROGRAM)
	$(PYTHON) tests/test_frontend.py

test: test-cpp $(if $(HAVE_MPI),test-mpi) test-python

benchmark: all
	$(PYTHON) scripts/benchmark.py

clean:
	rm -rf $(BUILD_DIR)
