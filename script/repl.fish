#!/usr/bin/env fish
# Drop into a Julia REPL with the package + common deps already loaded.
# Usage:  ./script/repl.fish   then e.g.  rtln10(298.15u"K")
set -l root (realpath (dirname (status --current-filename))/..)
julia --project=$root -i -e 'using ThermoDoseResponse, Unitful, Distributions'
