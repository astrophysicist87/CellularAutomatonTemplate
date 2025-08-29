#!/usr/bin/env bash

rm -rf build cellular_automaton test_CA1D && mkdir -p build && cd build && cmake .. && make && make install; cd ..
