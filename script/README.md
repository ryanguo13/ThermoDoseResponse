# script/ — quick commands

Helpers to exercise the vital parts of `ThermoDoseResponse` without booting the full test
suite each time. All resolve the project root from their own location, so they work from any
directory. Make them executable once: `chmod +x script/*.fish`.

| Command | What it does |
|---|---|
| `./script/quick.fish` | Fast vital-signs check of **all** implemented parts (M1 + M2): axis identity, CND fit, detailed balance, ensemble → CND. Exit 0 iff all pass. |
| `./script/M1_test.fish` | Just the M1 vitals (chemical-potential axis + CND core). |
| `./script/M2_test.fish` | Just the M2 vitals (Wegscheider detailed balance + ensemble → CND). |
| `./script/test.fish` | Full `Pkg.test()` suite (every physics invariant; slower, compiles the test env). |
| `./script/repl.fish` | Julia REPL with `ThermoDoseResponse`, `Unitful`, `Distributions` loaded. |

Under the hood the checks live in [`quickcheck.jl`](quickcheck.jl):
`julia --project=. script/quickcheck.jl [m1|m2|all]`.
