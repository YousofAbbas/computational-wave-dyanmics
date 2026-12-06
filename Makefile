CXX ?= c++
CXXFLAGS ?= -O3 -std=c++17 -Wall -Wextra
PYTHON ?= python3

wave: src/wave.cpp
	$(CXX) $(CXXFLAGS) $< -o $@

.PHONY: figures
figures: wave
	./wave
	$(PYTHON) render.py
