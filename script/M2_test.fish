#!/usr/bin/env fish
# Quick check of the M2 vital parts: Wegscheider detailed balance + ensemble → CND.
# Fast (no full test-suite compile). Usage:  ./script/M2_test.fish
set -l root (realpath (dirname (status --current-filename))/..)
julia --project=$root $root/script/quickcheck.jl m2
