#!/usr/bin/env fish
# All vital-signs checks in one go (M1 + M2). Fast, no full test-suite compile.
# Usage:  ./script/quick.fish   (or pass m1 / m2 to run just one)
set -l root (realpath (dirname (status --current-filename))/..)
julia --project=$root $root/script/quickcheck.jl $argv
