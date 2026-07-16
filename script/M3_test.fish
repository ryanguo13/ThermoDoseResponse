#!/usr/bin/env fish
# Quick check of the M3 vital parts: nonequilibrium driven cycles + P3 asymmetry (R1–R4).
# Fast (no full test-suite compile). Usage:  ./script/M3_test.fish
set -l root (realpath (dirname (status --current-filename))/..)
julia --project=$root $root/script/quickcheck.jl m3
