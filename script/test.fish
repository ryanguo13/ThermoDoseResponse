#!/usr/bin/env fish
# Run the full ThermoDoseResponse test suite (all physics invariants).
# Usage:  ./script/test.fish
set -l root (realpath (dirname (status --current-filename))/..)
julia --project=$root -e 'using Pkg; Pkg.test()' $argv
