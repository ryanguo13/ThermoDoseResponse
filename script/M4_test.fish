#!/usr/bin/env fish
# Quick check of the M4 vital parts: Bayesian inference (CND vs skew-CND), WAIC.
# Deterministic checks only (the full MCMC fit runs in the test suite / experiment 02).
# Usage:  ./script/M4_test.fish
set -l root (realpath (dirname (status --current-filename))/..)
julia --project=$root $root/script/quickcheck.jl m4
