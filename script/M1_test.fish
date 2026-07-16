#!/usr/bin/env fish
# Quick check of the M1 vital parts: chemical-potential axis + CND core.
# Fast (no full test-suite compile). Usage:  ./script/M1_test.fish
set -l root (realpath (dirname (status --current-filename))/..)
julia --project=$root $root/script/quickcheck.jl m1
