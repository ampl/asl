# Speed and memory driver `aslperf`

`aslperf` times repeated ASL evaluations on one model and reports the
memory the process and the library use. One source file is compiled
against each library: `aslperf-asl` (solvers), `aslperf-asl2`
(solvers2) and `aslperf-asl2-mt` (solvers2 with OpenMP). The driver
prints `key=value` lines; a separate runner starts one process per
build, library, reader and model, repeats and interleaves them, and
compares the results. Timing is not part of CI: times on shared machines
vary by far more than the differences worth detecting (see "Comparing
builds").

Files:

| File | Content |
|---|---|
| `aslperf.c` | the driver |
| `perfmeter.c`, `perfmeter.h` | portable clocks and memory counters (Windows, Linux, macOS) |
| `CMakeLists.txt` | the drivers and smoke tests, inside the suite or as a project of its own |
| `smoke.cmake` | the check of one smoke test |
| `models/*.mod` | generators of large models (AMPL), size parameter `N` |
| `models/make_nl.run` | writes the NL files of all generators with the default `N` |

## Building

Inside the test suite (adds the drivers and the smoke tests; with the
option off, which is the default, nothing changes):

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_ASL_TESTS=ON \
      -DBUILD_MT_LIBS=ON -DASL_TEST_PERF=ON
cmake --build build --config Release --target aslperf-asl aslperf-asl2 \
      aslperf-asl2-mt
ctest --test-dir build -C Release -L perf
```

`aslperf-asl2-mt` is built when the multithreaded library `asl2-mt` is
(`BUILD_MT_LIBS=ON`).

Against another ASL build tree, for example an earlier release whose
source has no `test/perf`, with this directory as the project:

```sh
cmake -S <other> -B <other-build> -DBUILD_MT_LIBS=ON
cmake --build <other-build> --config Release --target asl asl2 asl2-mt
cmake -S test/perf -B build-perf -DASL_SRC=<other> \
      -DASL_BUILD=<other-build> [-DASL_CONFIG=Release]
cmake --build build-perf --config Release
ctest --test-dir build-perf -C Release
```

The headers come from `ASL_SRC/src/solvers` and `src/solvers2` and from
`ASL_BUILD/include` (the generated `arith.h`), the libraries from
`ASL_BUILD/lib/<ASL_CONFIG>` (multi-configuration generators such as
Visual Studio) or `ASL_BUILD/lib`. A driver is built for each library
found there (`asl`, `asl2`, `asl2-mt`). The drivers of both settings
are compiled alike, so that they can be compared: the C runtime of the
libraries (on Windows the static one), C17, and interprocedural (link
time) optimization when `USE_LTO` is on, as ASL's own build does by
default (`-DUSE_LTO=OFF` for both when the libraries were built without
it). The libraries are searched again at every configuration, so a
changed `ASL_BUILD` takes effect in an existing build directory. The API the driver uses (readers, `hesvecth`,
`hesevalth`, `hessetupth`, `sph_opts`, `Hvcompe`, `congrd_mode`,
`tot_M1z_bytes`) is the same in the releases 1.0.x and later.

The smoke tests of a standalone build only report a `CHECK` line whose
paths differ (`-DASLPERF_STRICT_CHECKS=ON` makes it fail them, as inside
the suite), and run `sphes` and `sphsetup` serial: ASL 1.0.2 returns a
wrong product at `ihd_limit` 0 and crashes in a threaded `sphes`.

## Usage

```text
aslperf-<lib> stub reader ops [batches [min_ms [threads]]]
```

| Argument | Meaning |
|---|---|
| `stub` | the model, `stub.nl` |
| `reader` | `fg`, `fgh` or `pfgh`; solvers2 implements `fg` and `pfgh` (`pfg` is not supported: solvers installs no evaluators for it) |
| `ops` | letters, each op timed separately, in this order (`r` last) |
| `batches` | timed batches per op, 1 to 64 (default 7) |
| `min_ms` | a batch repeats the call until it takes at least this many milliseconds (default 50); 0 gives one call per batch |
| `threads` | `hesvecth` for `h` and `K`: helper threads of `hvcomp` (solvers2 `pfgh`; default 0, serial; ignored with a message elsewhere) |

Environment:

- `ASLPERF_IHD` sets `ihd_limit` before `pfgh_read` (default 12): ranges
  with more variables get no stored Hessian, and `hvcomp` then works
  without one;
- `ASLPERF_SPHES_THREADS` sets `hesevalth` and `hessetupth` (solvers2
  `pfgh`; default 0): threads of `sphes` (ops `s`, `I`) and `sphsetup`
  (`S`), as a solver's option sets them;
- `ASLPERF_SPH_OPTS` sets `sph_opts` (solvers2 `pfgh`), e.g. 256 for a
  threaded `hvinit` with `threads` > 1, 128 for serial Hessian-vector
  products;
- `ASLPERF_REPS` fixes the calls per batch of some ops instead of
  calibrating them, as `letter=count` pairs separated by commas, e.g.
  `o=64,h=8`; one batch of that many calls is the warm-up. A runner can
  pass the counts one build calibrated to another, so that both time the
  same calls.

The driver ends with status 2 and a message on stderr, before reading,
for a reader the library does not implement and for an op the reader
does not support: `h` and `K` need `fgh` or `pfgh`, `s`, `S` and `I`
need `pfgh` (in both libraries `sphsetup` needs `pfgh_read`).

| Op | Name in the output | One timed call |
|---|---|---|
| `r` | `read` | `ASL_alloc`, `jac0dim`, the reader, `ASL_free`; three times, the minimum |
| `o` | `objval` | objective 0 at a new point |
| `g` | `objgrd` | gradient of objective 0 at a new point (includes the value) |
| `c` | `conval` | all constraint bodies at a new point |
| `j` | `jacval` | the Jacobian at a new point (includes the values) |
| `h` | `hvinit`, `hvcomp` | `pfgh`: `hvinit` at a point, timed once per batch at alternating points, each time after the values and gradients there (untimed, as a solver has them before it asks for the Hessian; otherwise `hvinit` would compute the gradients); then, with `fgh` and `pfgh`, `hvcomp` per call with alternating directions at one point. `fgh` has no `hvinit` work and prints no `hvinit` line |
| `s` | `sphes` | `sphsetup` once (not timed), then `sphes` per call |
| `S` | `sphsetup` | `sphsetup` from scratch, timed once per batch: an untimed setup with other arguments (`uptri` 0) precedes it, so that it cannot reuse the last one |
| `i` | `conival` | `conival` of every constraint at a new point (CONOPT's and Knitro's per-constraint path) |
| `d` | `congrd` | `congrd` of every constraint at a new point, `congrd_mode` 1 (compact) |
| `x` | `cached` | `objval`, `conval`, `objgrd`, `jacval` at the point evaluated last: each call can reuse what the calls before computed there, so a cache of the last point that a build loses shows as a large slowdown against another build |
| `w` | `noderiv` | at a new point `objval`, `conval` with `want_deriv` 0, then `objgrd`, `jacval` (the pattern of solvers that ask for gradients only at some points) |
| `I` | `ipopt` | an Ipopt-like iteration: `xknown` at a new point, `objval`, `conval`, `objgrd`, `jacval`, then `sphes(-1, ow, y)` after `sphsetup(-1, 1, 1, 1)` |
| `K` | `knitro` | a Knitro-like iteration: `xknowne` at a new point, `objval`, `conval`, `objgrd`, `jacval`, then with `want_deriv` 2 four `hvcompe(-1, ow, y)` with alternating directions (solvers `fgh`: `hvcomp`, which has no `hvcompe`) |

"A new point": two points alternate call by call, the start point (or
0.1) moved inside the bounds and a point moved by `1e-3*(1+|x|)` (not
for a fixed variable). The alternation runs on across the batches and
starts at the second point after the untimed evaluation at the start
point, so that no call repeats the point of the call before, also with
one call per batch, and the library's caching of the last point never
turns a call into a no-op. `o` and `g` are skipped without an objective,
`c`, `j`, `i` and `d` without constraints, `x` and `w` without both.
The Hessian ops use objective 0 (none if there is no objective) and
multipliers `1 + 0.25*(i mod 4)`. `I` and `K` alternate, with the point,
the objective weight (1, 0.5) and the multipliers: the second set has
every third multiplier 0, as for inactive constraints, and the others
negative.

Each op first doubles the calls per batch from 1 until a batch takes
`min_ms` (these batches are the warm-up), then times `batches` batches
of that many calls.

## Output

One line per item, `KEY key=value ...`, in this order: `MEM phase=start`,
`PERF`, `MEM phase=read`, one or two `OP` lines per op of `ops`
(`r` excepted) and after `h` with `pfgh` a `CHECK` line, `MEM
phase=end`, `OP op=read` (if `r` is given), `DONE rc=0`. Keys may be added at the end of a line in later versions;
a parser should look keys up by name. Errors go to stderr; a missing
`DONE` line means the program ended early.

`PERF`: the model and configuration.

| Key | Value |
|---|---|
| `platform` | `windows`, `linux` or `macos` |
| `lib` | `asl` (solvers) or `asl2` (solvers2, also for `aslperf-asl2-mt`) |
| `reader` | the reader argument |
| `nvar`, `ncon`, `nobj` | `n_var`, `n_con`, `n_obj` |
| `nzc` | Jacobian nonzeros |
| `threads` | the threads in effect: the `threads` argument with solvers2 `pfgh`, else 0 |
| `sph_opts` | `sph_opts` in effect (solvers2 `pfgh`, else 0) |
| `ihd` | `ihd_limit` (`pfgh`; -1 for the other readers) |
| `sphes_threads` | `hesevalth` and `hessetupth` in effect (solvers2 `pfgh`, else 0) |

`MEM`: memory at a checkpoint, in MB (2^20 bytes) with one decimal, and
the library's count in bytes; `-1` where there is no value.

| Key | Value |
|---|---|
| `phase` | `start` (before reading), `read` (after reading), `end` (after the ops, before `ASL_free`) |
| `peak_rss_mb` | peak resident set of the process (Windows: peak working set; Linux, macOS: `ru_maxrss`); only grows |
| `peak_commit_mb` | peak private commit (Windows only); only grows |
| `private_mb` | current private commit (Windows), resident set (Linux: `VmRSS`; macOS: `task_info`) |
| `heap_live_mb` | bytes in live C heap blocks (Windows: walk of the process heap; Linux: `mallinfo2`, glibc 2.33+; macOS: `malloc_zone_statistics`) |
| `asl_m1_bytes` | the library's own count of the bytes it allocated with `M1alloc` and `mem` (`asl->i.tot_M1z_bytes`), exact; -1 before reading. Deterministic for a platform and bitness: a difference between builds is a real change |

`OP` for `objval`, `objgrd`, `conval`, `jacval`, `hvcomp`, `sphes`,
`conival`, `congrd`, `cached`, `noderiv`, `ipopt`, `knitro`:

| Key | Value |
|---|---|
| `op` | the name |
| `reps` | calls per batch after calibration |
| `batches` | timed batches |
| `min_us`, `med_us`, `max_us` | minimum, median and maximum over the batches of the time per call, microseconds (wall clock) |
| `cpu_per_wall` | process CPU time over wall time for the timed batches: about 1 for serial code, above 1 when helper threads ran, well below 1 when the machine took the CPU away (process CPU time has the scheduler's resolution, on Windows about 15.6 ms; -1 when the batches took no measurable wall time) |
| `nerror` | the sum of the error counts (`*nerror`) of the timed calls (0 for `hvcomp` and `sphes`, which have none) |
| `checksum` | `sum (1 + i mod 8) r[i]` over the result `r` of one more, untimed call at the start point and first direction (the objective value for `objval`), printed with 15 digits; compares results between builds. `r` of the ops of several calls: `conival` the values, `congrd` the gradients row by row, `cached` and `noderiv` the Jacobian (without constraints the gradient), `ipopt` the Hessian, `knitro` the last product |

`OP op=hvinit` (`pfgh` only): `reps=1`, `batches`, `min_us`, `med_us`,
`max_us` (one `hvinit` per batch, after the values and gradients at the
batch's point). It has no result and so no checksum.

`OP op=sphsetup`: `reps=1`, `batches`, `min_us`, `med_us`, `max_us`
(one setup per batch) and `sph_nz`, the count `sphsetup` returned.

`CHECK name=hvcomp_ihd0` (`pfgh` with `ihd_limit` > 0, after `hvcomp`):
two paths to one result in one process, the product at the start point
and first direction after `hvinit` with `ihd_limit` (stored Hessians of
the small ranges) and after `hvinit` with 0 (none). Keys `ihd`,
`stored` and `ihd0` (the checksums of the two products) and `rdiff`,
`max |a - b| / max(1, max |a|)`, printed with 3 digits: above about
1e-10 one of the paths is wrong.

`OP op=read`: `reps=1 batches=3`, `min_us` (the fastest of the three
reads, including `ASL_free`) and `cpu_s` (process CPU seconds of the
three).

`DONE rc=0`: the last line of a complete run.

Example (solvers2 `pfgh` on `m1` with `N = 50000`, abridged: lines of
other ops and the later keys of `PERF` left out):

```text
PERF platform=windows lib=asl2 reader=pfgh nvar=50003 ncon=50000 nobj=1 nzc=200000 threads=0
MEM phase=read peak_rss_mb=75.7 peak_commit_mb=92.9 private_mb=92.8 heap_live_mb=91.4 asl_m1_bytes=95774030
OP op=jacval reps=16 batches=7 min_us=2889.819 med_us=3415.125 max_us=3951.406 cpu_per_wall=0.94 nerror=0 checksum=51095.0060000858
OP op=hvinit reps=1 batches=7 min_us=5735.700 med_us=7795.600 max_us=10200.400
OP op=read reps=1 batches=3 min_us=206103.9 cpu_s=0.641
DONE rc=0
```

## Smoke tests

`perf.<fixture>.<lib>-<reader>` (label `perf`, run one at a time): every
op that the reader supports on `ind_gasbig`, `ind_chain` and
`ind_plcost` of `feat/nl`, with one batch of one call. `smoke.cmake`
checks that the program ends with status 0 and the line `DONE rc=0`, that
every line has the keys above, that the `MEM` phases and the `OP` lines
of the requested ops all appear, in order, that `nerror` is 0 and that
the two paths of a `CHECK` line agree (`rdiff` at most 1e-10). The
`asl2-mt` tests run `hvcomp` with 2 threads and, inside the suite,
`sphes` and `sphsetup` with 2 (`ASLPERF_SPHES_THREADS`). They
show that the driver works with the library, not how fast it is.
`perf.reject.<lib>-<reader>-<ops>` check that the driver refuses a
reader or op the library does not support (status 2).

## Models

The fixtures of the suite are small (microseconds per call, under 1 MB).
`models/` holds AMPL generators of large models that scale with `N`:

| Model | Structure | Sizes `N` | Default |
|---|---|---|---|
| `m1` | `exp(x[i]-x[i+1]) + (x[i+2]*x[i+3])^2` per row: many small ranges | 1e3 - 1e5 | 50000 |
| `m2` | `sin` of a product of 16 factors per row: ranges above `ihd_limit` 12 | 2e3 - 2e4 | 10000 |
| `m3` | 100 terms `sin(k*x[i] + x[i+1]*x[i+2])` per row: large trees on small ranges | 400 - 4000 | 2000 |
| `dv` | chains of 8 defined variables per block, shared by two constraints and the objective | 1e3 - 1e5 | 8000 |
| `lin` | 20 linear terms per row, an `exp` term in every tenth row | 1e4 - 1e5 | 30000 |
| `qp` | quadratic objective with bandwidth 10, sparse linear rows | 1e3 - 1e4 | 20000 |
| `pl` | piecewise-linear terms of linear defined variables | 1e3 - 1e4 | 10000 |

The defaults give NL files of 3 to 8 MB, meant to be read in 0.1 to
0.5 s (`m1`: about 0.2 s with solvers2 `pfgh`); three sizes of one generator give the scaling of time and
memory with `N`, which is less sensitive to machine noise than single
times. All seven NL files with the default sizes (about 40 MB, a few
seconds):

```sh
cd test/perf/models
ampl make_nl.run          # m1.nl m2.nl m3.nl dv.nl lin.nl qp.nl pl.nl
```

One file of another size with AMPL (`pl.mod` sets its own options
`linelim 0, pl_linearize 0`):

```text
ampl: model m1.mod;
ampl: let N := 100000;       # or keep the default
ampl: option presolve 0;
ampl: write gm1_1e5;         # m1_1e5.nl
```

Generated NL files are not committed (`m1` with `N = 1e5` is 14 MB).

## Comparing builds

What is compared: one case, the same library, reader, model, op and
thread settings, in two builds of ASL (a candidate and a reference such
as the last release), each with a driver compiled from the same
`aslperf.c`. Readers and libraries are not compared with each other:
they do different work (`pfgh` sets up partially separable structures
that `fg` does not), so each is compared only with itself in the other
build. The checksums and `asl_m1_bytes` tell whether the two builds
computed and allocated the same; the times, whether they took as long.

A comparison by hand, one case (with `REF` and `CAND` the two driver
directories; a runner that follows the rules below automates this):

```sh
$REF/aslperf-asl2 m1 pfgh ogcjh 7 50 > ref.1   # note reps= of each OP line
ASLPERF_REPS=o=32,g=32,c=16,j=16,h=8 $CAND/aslperf-asl2 m1 pfgh ogcjh 7 50 > cand.1
# repeat both, alternating which goes first, 5 or more times
```

Then compare per op the `min_us` of the pairs, `asl_m1_bytes` and
`nerror` exactly, and `checksum` exactly for serial runs (threaded sums
may differ in the last digits). The `reps` values above are only an
example: use those the reference printed.

Measure on a machine that runs nothing else, and compare builds measured
in the same session, never against stored times:

- one process per build, library, reader and model (process peaks only
  grow, so each belongs to one reader and model); interleave the builds,
  for example `R` rounds of all builds in shuffled order, and discard a
  first process per build (file cache, page-in);
- per process take the minimum over the batches, then the median over
  the processes; report the ratio of two builds with a confidence
  interval, and treat differences under about 5 % as no change (code
  layout alone can cause them);
- for threaded runs report `threads` and `cpu_per_wall`, and medians
  rather than minima;
- compare `asl_m1_bytes` exactly, `heap_live_mb` and `peak_commit_mb`
  with a small tolerance;
- compare `checksum` between builds: a build that is faster but returns
  different values is flagged (a deliberate change of results also
  changes it);
- compile the driver from one source against every build, with the
  same compiler, flags and runtime; building the candidate both ways
  (inside the suite and standalone) and comparing the two shows what the
  build setting alone changes.
