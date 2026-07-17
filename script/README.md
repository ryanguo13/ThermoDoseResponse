# script/ — quick commands

Helpers to exercise the vital parts of `ThermoDoseResponse` without booting the full test
suite each time. All resolve the project root from their own location, so they work from any
directory. Make them executable once: `chmod +x script/*.fish`.

| Command | What it does |
|---|---|
| `./script/quick.fish` | Fast vital-signs check of **all** implemented parts (M1–M4): axis identity, CND fit, detailed balance, ensemble → CND, driven cycles + P3 asymmetry, Bayesian CND-vs-skew + WAIC. Exit 0 iff all pass. |
| `./script/M1_test.fish` | Just the M1 vitals (chemical-potential axis + CND core). |
| `./script/M2_test.fish` | Just the M2 vitals (Wegscheider detailed balance + ensemble → CND). |
| `./script/M3_test.fish` | Just the M3 vitals (nonequilibrium driven cycles + P3 asymmetry, R1–R4). |
| `./script/M4_test.fish` | Just the M4 vitals (Bayesian CND vs skew-CND + WAIC; deterministic checks only). |
| `./script/test.fish` | Full `Pkg.test()` suite (every physics invariant; slower, compiles the test env). |
| `./script/repl.fish` | Julia REPL with `ThermoDoseResponse`, `Unitful`, `Distributions` loaded. |

Under the hood the checks live in [`quickcheck.jl`](quickcheck.jl):
`julia --project=. script/quickcheck.jl [m1|m2|m3|m4|all]`.
