SHELL := /bin/sh

CXX ?= g++
PYTHON ?= python3
CXXFLAGS ?= -std=c++17 -O2 -Wall -Wextra -Wpedantic
CPPFLAGS ?= -Iinclude
BUILD_DIR := build
ENGINE_SOURCES := src/main.cpp src/smith_waterman_serial.cpp
TEST_SOURCES := tests/test_smith_waterman.cpp src/smith_waterman_serial.cpp
PROGRAM := $(BUILD_DIR)/genome_align
UNIT_TEST := $(BUILD_DIR)/test_smith_waterman

.PHONY: all test clean

all: $(PROGRAM)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(PROGRAM): $(ENGINE_SOURCES) include/smith_waterman.h | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(ENGINE_SOURCES) -o $@

$(UNIT_TEST): $(TEST_SOURCES) include/smith_waterman.h | $(BUILD_DIR)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(TEST_SOURCES) -o $@

test: $(PROGRAM) $(UNIT_TEST)
	$(UNIT_TEST)
	$(PYTHON) tests/test_cli.py $(PROGRAM)
	$(PYTHON) tests/test_frontend.py

clean:
	rm -rf $(BUILD_DIR)
