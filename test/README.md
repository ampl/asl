# ASL numerical regression tests

Design and rationale: [DESIGN.md](DESIGN.md)

Small `.nl` fixtures are read through every reader of both libraries
(`solvers`: `fg`, `fgh`, `pfgh`; `solvers2`: `fg`, `pfgh`) and checked by
`derivcheck`:

- gradients and Jacobians against central differences of the function values;
- Hessians (`hvcomp`, and `sphes`/`fullhes` where available) against
  differences of the Lagrangian gradient and against each other;
- function values, gradients, Jacobians and evaluation errors of each reader
  against the first reader's, record for record, and the Hessian of each
  reader with Hessians against that of one of them (the first of solvers2
  `pfgh`, solvers `pfgh`, solvers `fgh` that is not a known failure for
  the fixture and point), entry for entry;
- values and derivatives again after the perturbed evaluations (stale state).

Each fixture is evaluated at its start point and at a perturbed point, in two
call orders (values first, derivatives first). Both points are moved strictly
inside the variable bounds.

A fixture with a `nl/<fixture>.err` file is also evaluated exactly at its
start point (test point `0e`, `derivcheck` order `e`): values first, then,
after an evaluation at a nearby point, derivatives first.
The file lists the routines that must report an evaluation error there
(nonzero `*nerror`), one `routine index` line each (`objval`/`objgrd` with
the objective index, `conval`/`jacval` with 0); every other routine must
succeed, and its results are still checked.

`hvseq` reads each fixture with `pfgh_read` (both libraries), goes through 12
points near the start point with a single `hvcomp` call at each, and then
compares every product with central differences of the Lagrangian gradient.
The points are kept strictly inside the variable bounds, the direction is
scaled with the point, and the difference step is reduced where a bound is
close. A point with an evaluation error is skipped; the test fails (exit
status 4) when fewer than two points could be compared, and a non-finite
product or difference is a mismatch.
This finds Hessian-vector products computed with the Hessian of an earlier
point, which `derivcheck` cannot see: it calls `hvcomp` once per variable at
each of its two points.

`hvseq` also runs in other modes (third argument), for both libraries:
- `z` calls `hvcomp` with `ihd_limit = 0` (the Hessian is not kept,
  `hvp0comp`);
- `d` and `s` sum `hvcompd` or `hvcomps` over the objective and the weighted
  constraints (the sparse `hvcomps` result is scattered by its indices);
- `D` and `S` do the same, but without evaluating the functions first:
  `hvcompd` and `hvcomps` evaluate them;
- `m` calls `hvcompd` for the objective as the first call at each point,
  then evaluates the constraints and compares the `hvcomp` product;
- `o` evaluates the objective, calls `hvcomp` for it alone, and then adds
  `hvcompd` for each constraint without evaluating the constraints first;
- `h` evaluates the objective, calls `hvcomp` for it alone, then evaluates
  the constraints and compares the `hvcomp` product of the Lagrangian at the
  same point: the funnels must be recomputed when the shared defined
  variables of the constraints get their values (`funnel1`);
- `F` and `G` work as `D`, except at the first point: there the `hvcompd`
  calls are the first evaluation calls of the run (`F`: constraints first,
  then the objective; `G`: the objective first);
- `q` evaluates the objective, calls `hvcomp` for it alone, then `hvcomp`
  for the Lagrangian, which evaluates the constraints itself; `Q` is the
  mirror (constraints first); `r` and `R` are `q` and `Q` with
  `ihd_limit = 0`;
- `y` calls only `hvcomp` for the Lagrangian at each point, `Y` with
  `ihd_limit = 0`;
- `i` and `I` call `xknown` and then `hvinite` (`i`: with a null `nerror`,
  which must act as `hvinit`; `I`: with one) as the first call at each
  point, then `hvcomp`: `hvinite` must evaluate the functions first, as
  `hvinit` does (solvers2 did not, and the product used the Hessian of an
  earlier point or crashed);
- `w` evaluates the functions and calls `hvcomp` twice at the same x
  without another evaluation. It changes only the constraint weights,
  keeping the same objective weight through `ow`. It compares the
  second product with finite differences;
- `W` does the same with fixed constraint weights and changes only the
  objective weight from 1 to 0.5.

In modes `D`, `S`, `m`, `o`, `h`, `F` and `G` a first pass evaluates the
functions at every point (in `F` and `G`, after the first), only to skip the
points with evaluation errors. Modes `q`, `Q`, `r`, `R`, `y`, `Y`, `i`, `I` have no
such pass: every call at a point is a first call there, which is when shared
defined variables of functions not yet evaluated hold no values, and a
product must not visit them (`an1`, `an2`, `sg2`, `sg5`, `dvfirst1`..
`dvfirst3`, `funnel2`). They are not run for the `skip*` fixtures, which
have points with evaluation errors.

A fourth argument gives constraints weight 0 (bit i for constraint i): a few
tests use it to check that the defined variables of functions with weight 0
are not visited (`dvfirst1`, `dvfirst2`, `zw2`).  A fifth argument is the
objective in the Lagrangian (default 0): every fixture with several
objectives runs the default mode and modes `w` and `W` with each
objective k > 0 (tests `-obj<k>`, `-w-obj<k>` and `-W-obj<k>`).

`hvcompd` and `hvcomps` restore the caller's "known" state of x on return;
`hvseq` calls `xknown(x)` before the Hessian calls at a point and `xunknown()`
after them. All modes run for both libraries.

`sphcheck` (both libraries) evaluates the functions at the start point and calls
`sphes` without `sphsetup`, so that `sphes` sets up its structure itself,
then calls `sphes` again: both results must be equal. With the `sphserr*`
fixtures it checks that `sphsetup` returns after an evaluation error at the
current point, and that `objval` at that point then reports the error again. With the `hes2err*` fixtures a second derivative is undefined at
the start point (`pow"` at 0): `sphsetup` followed by `sphes`, `duthes` and
`fullhes`, and `sphsetup` followed by `hvcomp`, must each report the error,
also when the Hessian call is the first evaluation at that point (modes `S`,
`D`, `F`, `H`); with weight 0 for the constraint of `hes2err3` (`y0`) no error
may be reported (built with `WANT_INFNAN`: no error, and `H[Q,Q]` is `+inf`).
An evaluation error at the start point leaves nothing to compare and fails
the test (exit status 5), except for fixtures with a `.err` file, where
`sphcheck` gets the argument `E` and the error is required. A NaN or an
infinity in either `sphes` result is a difference unless both results hold
the same infinity.

`evalagain` (both libraries, every reader) checks that an evaluation error in
a shared defined variable (`sphserr1`) is reported again by a second call at
the same point: `objval` twice, `conval` twice, `objgrd` twice, `jacval` twice,
`xknowne` then `objval`, and (pfgh) `objval`, `sphsetup`, `objval`. Before, the
point counted as evaluated after the error, and the second call returned the
values that the failed evaluation left, without an error. The Hessian routines
must report it too: after `objval`, `hvinit` and `hvcomp`, `hvcompd`, `hvcomps`
(fgh, pfgh), `sphese` and `fullhese` (pfgh); after `hvinite`, `hvcomp` (pfgh).
They tested only whether x was the first one and computed with the values the
failed evaluation left.

`hesmatrix` (both libraries) reads a fixture again for every combination of
Hessian entry point (`sphes` with and without `sphsetup`, `sphese`, `hvcomp`
with and without `sphsetup`, `duthes`, `duthese`, `fullhes`, `fullhese`),
prior evaluation at the start point (none, `objval`, `conval`, both, `xknown`)
and weights (`nobj`, `ow`, `y`, including zero weights and a weight 2.5), 360 in all, and checks
that an evaluation error is reported exactly when a function with an undefined
derivative has a nonzero weight (built with `WANT_INFNAN`: never for `pow"`;
`sqrt'` still reports). It runs on
`hes2err1`, `hes2err3`, `hes2err4` and `owerr1`.

`fixed/` holds the tests of the optional `fg` and `pfgh` fixed-variable
mask (`setfixedmask`), label `fixed`: `ctest -L fixed`. Its text NL
models (`fixed/nl`) need no AMPL installation; all but `whole.nl` and
`eliminated.nl` are written by hand, each to reduce to a known function
when its fixed variables are zero.

`fixedmask-asl2` (`fixedmask.<case>.asl2-<reader>[.<variant>]`) checks
analytic results on those models with a tolerance of
`1e-11 * (1 + abs(expected))`. These models exercise nonlinear groups,
a shared expression with a Hessian funnel, signed powers, free exponents
and static activity across conditional branches. The `extrema` case
checks lazy compilation and program reuse, including reset and reactivation.
At a tie it frees each operand of `min` and `max` separately to verify
that the compiled program retains every dependency. The `activity` case
checks both operands of a product, its result and a two-operation group
in a model without powers. The `badop` variant replaces a derivative opcode
in memory after reading `activity.nl` and checks that the walker reports
the opcode and terminates the test process. The `aliases` case checks that
two alternative definitions of a temporary retain both dependencies after
mask changes.
The `endpoints` case evaluates six functions with singular first derivatives
in ordinary expressions and nonlinear groups. It checks both endpoints
of inverse sine and cosine and releases one variable at the same point.
The `fractional` case uses a free exponent between zero and one for both
power functions. The `unitpower` case has a fixed zero base of `signpow`
with exponent 1, constant and free, where the partials are finite: the
mask must change no gradient entry, not even the fixed one with flags 0. The `rootcommon` case shares a singular square root
through a Hessian funnel. The `reduced` case combines `q^1.852`,
`x*sqrt(q)` and `x*q*abs(q)^0.852`. It checks the mixed second derivative
for a direction along a single free variable and changes the fixed value
from zero to four.

At fixed `q = 0` (and `r = 0` where present), the groups, common, signed,
variable, fractional, rootcommon and reduced models reduce to `f = x*x + x*y` and
`c = x*x + y*y`. With unit weights their free Hessian is
`[[4,1],[1,2]]`. The checker compares all matrix representations and
products, switches masks at the same point and checks workspace isolation.
Repeating a mask must preserve the known point, Hessian cache state and
pending derivative errors. This includes a separate copy of the same
mask, equivalent nonzero bytes and both ways to clear the mask.
Two existing fixtures cover a Hessian as the first call at the starting
point (`hes2err1`) and the distinction between a singular square root
derivative at zero and a value error below zero (`evalerr_03_objsqrt_lincons`).

The `project` variants check both output policies, all three sparse
triangles with zero-based and one-based indices, packed and padded
dense matrices, and sparse product values. The `negative` and
`origin` cases exercise mixed operands of powers and `atan2`. The
`branchroot` case keeps both alternatives active for a square root of
a conditional or minimum. In `nested`, a free `x` at zero must retain
the singularity of `(x^1.2)^1.2` even though the inner slope is zero.

`fixedcompare-asl2` (`fixedcmp.<fixture>.asl2-<reader>[.binary][.<modes>]`)
needs no expected values: on every fixture of the suite that the readers
accept, text and binary, with both readers (logical constraints allowed),
it compares each derivative routine with a mask against the same routine
without one, at the start point and a perturbed point, for the empty
and full masks and 16 deterministic pseudorandom masks, each with and
without `ASL_fixed_zero`. Free entries must agree bit for bit; fixed
entries must be positive zero when `ASL_fixed_zero` is set; the entries
a routine must not write (beyond the `n` by `n` block of `fullhes` and
`duthes`, where `n = max(c_vars, o_vars)`; the other rows in `congrd`
mode 2) must keep their value. A Hessian-vector product with a direction
that is nonzero on fixed variables is compared with the unmasked product
whose direction has zeros there. A call that fails without the mask is
not compared, and one that succeeds without it must succeed with it; a
fixture with nothing to compare is skipped (exit status 4). The damaged
files of `read/bad` and the fixtures that the readers reject by design
(`dvmiss1`, `dvmiss2`, `linvar_range`, `owner_*`, `func_missing`) are
left out.
The modes add variable scaling, `ihd_limit 0`, helper threads
(`asl2-mt`, label `mt`), objective replacement, row-wise Jacobians,
`ASL_cc_simplify`, and first derivatives alone (see
`fixed/CMakeLists.txt`).
`fixedcmp.whole.asl2-<reader>.reduce` compares `whole.nl` with `q`
masked at zero against `eliminated.nl`, written by AMPL after
`fix q := 0;`. To regenerate this pair, run `ampl compare.mod` in
`fixed/models`. Both readers check function values, objective gradients
and Jacobians. The `pfgh` reader also checks the Hessian.

The `selftest.*` tests check the comparisons of `sphcheck` and `hesmatrix`:
with `N` they put a NaN into a result, which must be reported as a
difference (a test of the form `difference > tolerance` is false for a NaN).

`idcheck stub reader seed` (both libraries, every reader; tests
`ident.<fixture>.<lib>-<reader>.<seed>`, seeds 0 and 1) needs no expected
values: it compares two ways of computing the same thing. `conval`,
`jacval`, `objgrd` write every element; `conival` equals `conval`; `congrd`
in modes 0, 1, 2 gives `jacval`'s row; with `n_conjac` restricted, only those
rows are written, with the same values. With `fgh` and `pfgh`: the Hessian
(from `fullhes`, or from `hvcomp` with unit vectors for `fgh`) is symmetric
and linear in the weights (`nobj = k` equals `OW = e_k`, sums, doubled and
zero weights); with `pfgh` also `duthes` is its upper triangle, `sphes` for
`uptri` 0, 1, 2 has ascending rows in the triangle asked for, covers every
nonzero and gives its values, and `hvcomp`'s columns equal `fullhes`.
With a fourth argument (`scale.<fixture>.<lib>-<reader>.<mode>`) it reads
the file twice and scales the second copy with `conscale` and `varscale`
(scales of both signs) and, with `fgh` and `pfgh`, `lagscale`; bounds, `X0`,
`pi0`, values and derivatives at the scaled point must follow the formulas of
"Hooking Your Solver to AMPL" (see the comment in [idcheck.c](idcheck.c)).
Modes: `scale` (conscale, varscale, then lagscale), `lagfirst` (lagscale
first), `conival` (as `scale`, and `conival` too; kept apart so that a
`conival` defect does not hide the others), `lag2` (`lagscale` twice:
the last factor counts).

Mode `qp` (`qp.<fixture>.<lib>-<reader>`; solvers `qp_read`, solvers2
`fg_read` and `pfgh_read`) checks quadratic detection: `degree_ASL` is 3
exactly when `nqpcheck` returns -1; where a function is quadratic or
linear, the matrix of `nqpcheck` and of `mqpcheckv` equals the Hessian of
`pfgh_read`, and with the updated linear coefficients and constant it
gives `pfgh_read`'s value and gradient; `nqpcheck` must set its three
pointer arguments whatever they held.

`degcheck` checks on every fixture that a function which `degree_ASL` calls
quadratic is accepted by `mqpcheckv`: drivers that pass quadratic terms to
the solver stop otherwise. The solvers2 library reads with
`pfgh_read`; the solvers library with `qp_read`, as its QP drivers do (its
`degree_ASL` needs the operator codes that `fg_read` replaces).

## Further groups

Beside the fixtures of `nl/` (which follow corrected defects) there are
groups that follow what a solver can meet. Each has its own
`CMakeLists.txt` and a CTest label.

| Directory | Label | Content |
|---|---|---|
| `examples/` | `examples` | the programs of `src/examples` built for both libraries, and the comparisons of `src/examples/makefile.u` (target `test1`) with the outputs kept there: `lin1`, `lin2`, `lin3`, `linrc` (`f_read`, row-wise and column-wise linear parts, Fortran subscripts, names), `dualconv` (an `.nl` file written; a `.sol` file read and written), `qtest` (`qp_read`, `nqpcheck`), `nlcopy` (`fg_wread`, `fg_write`), `et` on `et.in` |
| `ops/` | `ops` | one model per NL operator (`op_*`), per condition of an `if` (`if_*`) and per counting operator used as a number (`num_*`); the operator appears in an objective, in constraints, with a constant operand, in products, under a square and in a shared defined variable. `op_<name>_<context>` holds one context only |
| `feat/` | `feat` | model features: every kind of constraint and bound (`feat_rows`), integer variables in each class of the variable ordering (`feat_int`), several objectives with both senses and constants (`feat_objs`), network nodes and arcs (`feat_net`), complementarity (`feat_compl`), a linear program (`feat_lp`, also through `f_read`), quadratic functions (`feat_qp`), many linear variables after two nonlinear ones (`feat_manylin`); industrial nonlinear models (`ind_*`): flash, AC power flow, gas networks small and large, heat exchanger network, pooling, collocation, portfolio, structures, water network, reactor kinetics with three objectives, a 30-stage recurrence of defined variables (`ind_chain`), one linear form scaled and shifted in many functions (`ind_linarg`) and many two-variable linear forms used twice (`ind_lahash`), balance residuals that vanish once a defined variable is substituted (`ind_cancel`), quadratic tracking over defined positions with squared sums that cancel (`ind_qpdv`), and the structures behind found defects: piecewise-linear terms of linear defined variables (`ind_plcost`, `ind_pldv`), a defined variable split into a linear and a nonlinear part (`ind_split`, `ind_dvbare`), a function whose nonlinear part AMPL writes as a bare variable (`ind_barevar`: `x*exp(y*t)` at `t = 0`), duplicate and reordered subexpressions (`ind_dup`, `ind_order`) |
| `svc/` | `svc` | the services around evaluation, through `svccheck` (a small driver) and `numcheck`: option processing (`getstops`, every keyword function of `getstub.h`, `$svccheck_options`, bad values, unknown keywords, `-=`, `-?`); names with and without `.row`/`.col` (`var_name`, `con_name`, `lcon_name`, `obj_name`); incoming suffixes of every kind, declared or kept (`ASL_keep_all_suffixes`), text and binary files; `write_sol` with output suffixes of every kind, `objno`, `solve_result_num`, `wantsol`, binary `.sol`, and `read_sol`; `suf_sos` with each flag and the `.sol` written after it; `mip_pri`; `g_fmt`, `g_fmtp`, `g_fmtop`, `strtod`, `Sprintf`, `Snprintf` |
| `read/` | `read` | variants of AMPL-written files (`gen/gen_variants.py`): `nl/` holds files a reader must treat like the base file (comments on every line, CR LF, blanks at line ends, 17-digit numbers), compared with the base file's `derivcheck` records and AMPL values; `bad/` holds damaged files (truncated, a wrong count, an index out of range, an unknown operator or segment) that every reader must reject with status 1 (or 5) after a message and, with `ASL_return_read_err`, the code `ASL_readerr_corrupt`; `dump/` holds what the readers deliver (`nldump`), the same for every reader, storage layout and pre-set field |
| `perf/` | `perf` | only with `-DASL_TEST_PERF=ON`: the speed and memory driver `aslperf` (times of reading and of each evaluation routine, process and library memory) with smoke tests that check it works on three fixtures, and AMPL generators of large models for timing campaigns; timing itself is not a test (see [perf/README.md](perf/README.md)) |
| `fixed/` | `fixed` | the fixed-variable mask of solvers2 (`setfixedmask`): models that reduce to known functions with their fixed variables at zero (`nl/`), an AMPL reduction (`models/compare.mod`), and masked against unmasked evaluation on every fixture of the suite (`fixedcmp.*`) |

In `svc/`, `nl/` holds the files with their `.row` and `.col` files and
the listings AMPL wrote with them: `*.names` and `*.nonames` (the names
with and without `.row`/`.col`), `*.suf` and `*.sufall` (the incoming
suffix values `svccheck` declares, and all of them). The values of
AMPL's own suffixes `.sos` and `.sosref`, which AMPL shows on no entity,
are taken from the `.nl` file. `svc/expected/` holds outputs of the
library checked by hand: option echo and messages, the `.sol` files
(read by AMPL with `solution`, which recovered the values, duals,
suffixes, message and `solve_result_num`), the SOS sets (those given by
`.sosno`/`.ref` as in the model, those of AMPL as in the file), and the
text of infinities, NaN and -0. `numcheck` needs no expected file: it
compares with the C library (shortest round trip for `g_fmt` and for
`printf.c`'s `%.0g`) on hard values and 20000 pseudo-random doubles.

`ops/` and `feat/` hold `models/*.mod`, `nl/*.nl` (text), `nlb/*.nl`
(binary) and `nl/*.exp`: the objective values and constraint bodies at the
start point as AMPL computes them, in the order of the `.nl` file.
`gen/gen_fixtures.py` writes the operator models from its tables and runs
AMPL for all of them (`python3 gen/gen_fixtures.py nl <ampl>`); the files
are committed, so the tests need neither Python nor AMPL.

Each fixture of `ops/` and `feat/` gets the checks of the fixtures in
`nl/` (`derivcheck`, `hvseq`, `degcheck`, `sphcheck`) and:

- `valcheck`: `objval`, `conval` and `conival` at the start point equal
  the `.exp` values, for each reader, with `want_derivs` 1 and 0
  (`value.<fixture>.<lib>-<reader>.d`, `.n`); for `feat/` (except
  `feat_compl`), also after a
  `pfgh_read` without `X0` whose first evaluation call is `sphes`
  (`value.<fixture>.<lib>-pfgh.h`): that call evaluates at x = 0 and
  clears the reader's copy of the last point, which in `solvers2` had
  room for the nonlinear variables only (`feat_manylin`, many linear
  variables after two nonlinear ones);
- the binary file gives the same values (`value.*.binary`) and the same
  `derivcheck` records as the text file (`deriv.*.binary`).

In `read/`, `nldump stub reader [key=value]` prints what a reader
delivers, independent of the storage the caller chose: the header sizes,
bounds of variables and constraints, `X0`, `pi0`, `havex0`, `havepi0`,
`cvar`, objective senses and `objconst`, the linear Jacobian and
objective coefficients sorted, and every `goff` that is not where a
column-wise (or, with `ASL_rowwise_jac`, row-wise) Jacobian puts it.
`gen/gen_dumps.py` writes the expected `dump/*.dump` from the text file
alone (Python standard library) and, given AMPL, compares the bounds,
starting values and senses with AMPL's listing (`_svar`, `_scon`,
`_sobj`). Each fixture of `feat/`, `svc/` and the `cmb_*` of `ops/` is
read by every reader (`f_read` for the linear ones), the binary copy,
and `fg_read` with `ASL_sep_U_arrays`, `ASL_rowwise_jac`, caller
`A_vals` (with `Fortran` 0 and 1) and `ASL_want_A_vals`; `pfgh_read` with
`ASL_sep_U_arrays`, `ASL_rowwise_jac` and caller `A_vals`.
`feat_rows__duals` (a `d` segment added) is read with `want_xpi0` 0 to 7,
with and without caller `X0`, `pi0`, `LUv`, `LUrhs`. `read/flags.txt`
declares the outcome of every bit of `enum ASL_reader_flag_bits` (both
libraries): the plain dump, a dump of its own, a `jacval` check (`jac=1`),
or the tests that cover it; `flags.declared` fails when the enum has a
flag the file lacks. The expected dumps of `feat_objrep` and
`feat_objrep_eq` under objective replacement (`*.objrep.dump`, with the
values of `val=1`) are written by hand, as `flags.txt` explains.
`nofile.*` read a missing file with and without `return_nofile`.

`cmpnum expected got [atol [rtol]]` compares two text files token by
token, numbers within the tolerance; `run_compare.cmake` runs a program in
a scratch directory and compares one of its results. The exit status must
be 0 unless `STATUS` lists others; a program run first (`PRE`) must end
with status 0 (or one of `PRE_STATUS`); `MESSAGE` is a regular expression
the error output must match (a rejected file needs a message); a report of
AddressSanitizer, UndefinedBehaviorSanitizer or MemorySanitizer fails the
test whatever the status (MemorySanitizer reports a read of uninitialized
memory with `WARNING:`, a crash or an oversized allocation with `ERROR:`
and status 1, the status of a rejected file). Every test also gets `FAIL_REGULAR_EXPRESSION` for those
reports (set with the labels at the end of each directory, CMake 3.12 or
later): CTest checks it besides the exit status, which a sanitizer that
does not abort (UndefinedBehaviorSanitizer by default) leaves at 0, and
in place of the exit status for the tests that pass by a regular
expression in their output (`PASS_REGULAR_EXPRESSION`). With a tolerance
given, two numbers in `cmpnum` agree within it only when both are finite;
an infinity agrees with the same infinity in any spelling the C library
reads (`inf`, `Infinity`), a NaN with nothing. Without a tolerance the
text must be the same.

Tests of these groups that fail show cases the library does not handle;
they are left failing and carry the CTest label `known-failure` (see
"Known failures" below).

Complementarity (`feat_compl`): AMPL writes the constant of a
complementarity constraint into its body, for a linear row as the row's
nonlinear part. The readers move the constant of a linear row to its
bounds unless `ASL_no_linear_cc_rhs_adjust` is given;
`feat_compl.default.exp` and `feat_compl.noadjust.exp` hold the bodies
for the two cases.

## Running

```sh
cmake -S . -B build -DBUILD_ASL_TESTS=ON
cmake --build build
ctest --test-dir build
ctest --test-dir build -LE known-failure   # without the known failures
```

The full suite, as CI runs it, also tests the multithreaded libraries:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_ASL_TESTS=ON \
      -DBUILD_MT_LIBS=ON
```

These options change which tests are defined (`ctest -N` prints the count;
the counts below are approximate and grow as tests are added):

| Option | Default | Effect on the tests |
| --- | --- | --- |
| `BUILD_ASL_TESTS` | `OFF` | `ON` defines the suite (about 37,000 tests with the other defaults). |
| `BUILD_MT_LIBS` | `OFF` | `ON` builds `asl-mt` and `asl2-mt` and adds about 2,300 tests for them (about 39,000 in all), see below. |
| `ASL_TEST_MT` | `ON` | `OFF` leaves out the tests of the multithreaded libraries even when they are built. |
| `ASL_TEST_PERF` | `OFF` | `ON` builds the speed and memory driver `aslperf` for each library and adds its 27 smoke tests (label `perf`: 18 runs, 9 refusals), see [perf/README.md](perf/README.md). |
| `BUILD_ASL_LIB`, `BUILD_ASL2_LIB` | `ON` | `OFF` leaves out one library and its tests (about 20,000 tests for ASL1 alone, 17,000 for ASL2 alone). |

The tests of damaged files with a negative count of common expressions
(`__comneg`) run one at a time, because some readers allocate gigabytes
before they fail, and with a timeout of `ASL_TEST_BIGMEM_TIMEOUT` seconds:
3 by default, 30 when the compiler or linker flags contain `-fsanitize`
or `/fsanitize`. The tests that pass take about 0.1 s; the limit ends the
listed failures that a Debug C runtime keeps waiting on a report.

`BUILD_ASL_EXAMPLES` does not change the suite: the tests build the example
programs they run themselves (see [examples/CMakeLists.txt](examples/CMakeLists.txt)),
so they need neither f2c nor the PORT library. `CMAKE_BUILD_TYPE` and
`USE_LTO` do not change which tests exist; the known-failure lists were made
with a Release build (see "Known failures").

Single case: `build/bin/derivcheck-asl test/nl/mx1 pfgh 1 v` (see the usage
comment in [derivcheck.c](derivcheck.c)). `ctest -R <regex>` runs the tests
whose names match, `ctest -L <label>` those of one group (labels: see the
tables above and below).

With `BUILD_MT_LIBS=ON`, `derivcheck` (at point `1v`, compared with the
dumps of the other libraries) and `hvseq` (default mode) also run for every
fixture with the multithreaded libraries `asl-mt` and `asl2-mt`: tests
`deriv.<fixture>.<lib>-mt-<reader>.1v` and `hvseq.<fixture>.<lib>-mt-pfgh`,
label `mt`. `-DASL_TEST_MT=OFF` leaves them out.

`hvthreads.<fixture>.asl2-mt-pfgh`, `-ihd12` and `-ihd1` (label `mt`) set
`hesvecth` to 4 and `ihd_limit` to 100, 12 and 1, and compare
Hessian-vector products of the helper threads with serial ones, each case
on a fresh instance, with `sph_opts` 512 so that the small fixtures use
threads too: one product, also without `sph_opts` 512, with variable and
constraint scaling, and with objective weights (also after threaded
`hvinit` with them); a second `hvcomp` with a new direction or new weights
(a new array or the same array changed); `hvinit` and `hvcomp` twice with
new weights (`sph_opts` 256); `hvcomp_ew` on an explicit workspace that has
moved to another point than the default one; a second call with more
threads, or with fewer, than the first, and back to more (`ASL_free` must
then free everything once); a new x without `hvinit`; a serial product
after a threaded one; threaded `hvinit` at a first and at a new x and on an
explicit workspace; the variable values after threaded `hvinit`; and a
product after `suf_sos` has removed the variables and constraints of SOS2
sets (`plsos1`; only ASan sees products that keep the old sizes). With
`ihd_limit` 1 and 12, ranges above the limit have no stored Hessian, and
their products are serial. One case calls `hvcomp` from inside a parallel
region with nested parallelism turned off, so that OpenMP gives it a
single thread for all slices of the work (up to four). Result vectors
start as NaN, so an element a product leaves unwritten is a mismatch. A
case fails if the threads were expected but it did not use them: in the
product it compares when the stored Hessians are still current (a
second direction, fewer or more threads), otherwise in its first
product or `hvinit` (after new weights or a new x the library may or may
not store them again first). Exempt are the case of the default
threshold, the one in a parallel region and the one of variable values
after `hvinit`, whose threads may find no work left. The run fails if no
product without `hvinit` used threads. No fixture is large enough for
the library to thread a product without `sph_opts` 512, so the
threshold itself is only checked on the serial side. Fixtures with fewer than two ranges run only the first case;
fixtures without constraints, or with an evaluation error at the start
point, are skipped (status 4); a mismatch found before an evaluation error
is a failure. `hvthreads.feat_compl.asl2-mt-pfgh-cc-ihd0` reads
`feat_compl` with `ASL_cc_simplify`, whose slack variables come after
`c_vars` and `o_vars`, at `ihd_limit` 0 (products without stored range
Hessians). `hvthreads.plsos1.asl2-mt-pfgh-neg` sets
`hesvecth` to -1: products and `hvinit` with `sph_opts` 256 must stay
serial.

### Tolerances

Each comparison has the tolerance of what it compares, relative to the
sizes involved:

| Comparison | Tolerance |
|---|---|
| a derivative against a central difference (`derivcheck`, step 1e-5 (1 + \|x\|); `hvseq`, step 1e-6) | 1e-4 |
| two results equal up to rounding: another reader, `sphes`/`fullhes` against `hvcomp`, symmetry, the same call again (`derivcheck`) | 1e-9, absolute floor 1e-12 |
| two ways of computing the same thing in one reader (`idcheck`) | 1e-9 |
| a value against AMPL's (`valcheck`, `.exp` files) | 1e-9 |
| one `sphes` call against the next (`sphcheck`); Hessian entry points (`hesmatrix`) | 1e-12; 1e-10 |
| expected outputs (`cmpnum`) | the text, unless a test gives `ATOL`/`RTOL` |

An infinity agrees only with the same infinity, and a NaN with nothing
(except where an expected file holds the text `NaN`). The `derivcheck`
dumps hold 17 significant digits, so a reference read back is the value
that was computed.

## Before a release

CI builds the libraries and runs this suite on every push. Before a
release, check more, in proportion to what changed since the last
release tag:

1. **Full suite, more configurations.** Release and Debug, with
   `-DBUILD_MT_LIBS=ON`, on Linux (GCC and Clang), Windows (MSVC and
   MinGW) and macOS (with and without `-DUSE_OPENMP_MACOS=ON`). Only
   tests labelled `known-failure` may fail. A known failure that now
   passes means that its defect is fixed: remove its entry.
2. **Sanitizers.** AddressSanitizer and UndefinedBehaviorSanitizer
   (Clang or GCC; MSVC `/fsanitize=address`), and MemorySanitizer
   where available. Treat every report as a defect unless it is
   documented as known.
3. **Variants a change touches**, even if no default build uses them:
   `WANT_INFNAN`, threads without OpenMP (`MULTIPLE_THREADS`),
   `ASL_OLD_DERIV_CHECK`.
4. **Against the last release.** Build the release tag and the
   candidate with the same compiler and run both suites. Every test that
   the tag passes must pass with the candidate. Read the tests added
   since the tag for the defects they fix.
5. **Solvers.** Build a few solvers that use ASL with the candidate and
   with the tag, run them on nonlinear models (also through any NL
   writer you rely on), and compare statuses, objectives and solve
   counts.
6. **Speed and memory**, when readers or evaluators changed: time many
   repeated evaluations (values, gradients, Jacobians, Hessians or
   Hessian-vector products, threaded and serial) on large models with
   both builds on a quiet machine, alternating the builds, and compare
   ratios rather than absolute times. For memory, compare ASL's own
   count of reader memory (`tot_M1z_bytes` after reading, exact and
   repeatable) and the peak memory of the process. The driver `aslperf`
   (`-DASL_TEST_PERF=ON`) does both; [perf/README.md](perf/README.md)
   describes it and how to compare two builds.
7. **Comments.** Review the comments of all library changes since the
   last release tag (`git diff <tag> -- src`): missing comments on
   intent, invariants and non-obvious decisions, and stale or
   misleading ones that the changes left behind. Fix them before
   tagging.
8. **Changelog.** List the user-visible changes and the defects fixed,
   with the issues they close.

## Known failures

A test that fails because of a library defect stays in the suite, with
the CTest label `known-failure`; `ctest -LE known-failure` runs the
others. Two files give the label:

- [known_failures.txt](known_failures.txt): the name of every test whose
  failure is deterministic, grouped under a comment that names the
  defect. A test of a multithreaded library (`<lib>-mt-<reader>`) shares
  the entry of its library's test.
- [known_failures_flaky.txt](known_failures_flaky.txt): regular
  expressions for tests whose outcome depends on memory contents or on
  the platform (a value read partly from uninitialised memory, a read
  outside an array); each has its reason. These tests may pass.

A test that needs a fixture (CTest `FIXTURES_REQUIRED`, such as the
reference dump of the first reader) whose setup test is listed in
`known_failures.txt` gets the label too: it cannot run ("Not Run"), and
`ctest -LE known-failure` would otherwise run the failing setup test for
it. It is not listed itself; the label goes when the setup test leaves
the list. Until then it runs only with `-L known-failure`, so the check
below fails when such a test ran and did not pass.

[gen/known_failures.py](gen/known_failures.py) writes
`known_failures.txt` from the log of a full run (`ctest > run.log`): it
keeps the defect comments of the current list, drops the tests that
passed, leaves out the flaky ones, and puts new failures under "not yet
classified", to be given their defect by hand. CMake warns when an entry
matches no test (a renamed test, or a configuration not built).

After `ctest -L known-failure --output-log kf.log`,
`cmake -DLOG=kf.log [-DSTRICT=ON] -P test/check_known_failures.cmake`
prints a summary line and the tests of `known_failures.txt` that passed:
their defect is fixed, or the test no longer sees it, and the list must be
written again. With `STRICT` such a pass fails the script; without it
each is printed as a warning (`::warning::`, an annotation in continuous
integration). Never counted against the list: a flaky test that passed;
a test of a multithreaded library that passed while only its library's
test is listed (the list could not name it); a listed test that did not
run, or was "Not Run" because a test it needs failed (counted apart).
Always an error, with or without `STRICT`: a test that is not listed (nor
flaky) and ran but did not pass.

`gen/known_failures.py` takes the logs of several configurations: a test
that failed in every log where it ran is listed; one that failed in some
and passed in others is written as a pattern for
`known_failures_flaky.txt` (`--flaky-out`), to be given its reason. The
list's header names the configurations of its logs (`--configs`).

The current list comes from macOS 26.7.3 on arm64, Apple clang 21.0.0,
Release, with `BUILD_MT_LIBS=ON`, `BUILD_CPP=OFF` and `BUILD_F2C=OFF`.
The flaky patterns at the end of `known_failures_flaky.txt` add the tests
that fail on Linux or MS Windows (from the CI logs of those platforms)
but pass on macOS, or pass there now and then.
Every CI job runs `ctest -LE known-failure` and the labelled tests, then
uploads the labelled log as a `known-failures-*` artifact. The check
runs with `STRICT` from the workflow variable `kf_strict`, which is `ON`:
in every job a listed test that passes fails the job, as does an unlisted
failure. A change that fixes a defect therefore removes its tests from
`known_failures.txt` in the same commit; a test that passes on some
platforms or runs only gets a flaky pattern with its reason. Setting
`kf_strict` to `OFF` turns listed passes back into warnings.

Two jobs look for reads of memory that was never written, which a
Release build may pass by luck when that memory happens to be zero.
`windows-2025-debug-mt-ON` runs the suite in a Debug build, whose heap
fills new memory with `0xCD`; it is checked like the others.
`ubuntu-24.04-msan` builds with clang's MemorySanitizer (without
`BUILD_MT_LIBS` and `BUILD_CPP`, whose OpenMP and C++ libraries are not
instrumented); a MemorySanitizer report fails the test. This job does
not fail the workflow (`continue-on-error`) until its findings are fixed
or listed.

To update the lists from CI, download the `known-failures-*` artifacts
into separate directories and merge the logs with
`gen/known_failures.py`, using `--configs` to record the configurations.
Review the updated entries and any flaky patterns. The labelled logs only
shrink the known-failure list (CTest may also run fixture setup tests in
those jobs); use a full run to discover new failures.

The Hessian reference of `derivcheck` (`aslHesRef`) is the first reader
with Hessians whose test is not listed. When the list changes, the
reference can change, and tests that compared with a failing reference
("Not Run", or `H-other-reader` mismatches; `derivcheck` then names the
reference) need a second run before the list is complete.

## Fixtures

`nl/*.nl` are text NL files; `models/*.mod` are the AMPL models they were
written from with `option presolve 0, pl_linearize 0, auxfiles '';` and
`write g<name>;`. The two `lg*.nl` files have no model source;
`dvmerge2.nl` is `dvmerge1.nl` with `x^3 + d` in place of `x^3 - d`, the
power written first (AMPL writes `d` first). `plsos1.nl` was written with
`pl_linearize` on (the default), so that it holds the SOS2 sets of its
piecewise-linear term.

| Fixtures | Subject |
|---|---|
| `pr34_pow15`, `pow_08_*`, `sq1`, `d1`..`d5`, `defvar_nl_02_*` | powers with constant exponents, defined variables |
| `asinh_*`, `th1`, `lg2`, `lg720` | inverse hyperbolic, `tanh`, logistic at large arguments |
| `i5`, `i11`, `i14`, `ifthen_nl_01_*`, `n1`, `n3`, `q1`, `q4`, `q5` | `if-then-else`, constant or plain-variable branches |
| `mx1`..`mx10`, `n4`, `n6`, `n7`, `q2` | `min`/`max`, plain-variable operands, nesting |
| `mxsel1`..`mxsel4` | `min`/`max` selecting an operand that is itself a `min`, `max` or `if` (clamps, also in a defined variable) |
| `mxvar1`, `mxvar2` | `min`/`max` over plain variables next to other terms in the same variables (sparse Hessian) |
| `mxcon1` | `min` selecting its constant operand (sparse Hessian) |
| `ifcst1` | `if` with a constant branch next to other uses of that constant |
| `ifvar1` | `if` with a plain-variable branch and a constant branch, times another variable (Hessian) |
| `ifnest1`, `ifnest2` | `if` in the `else` branch of an `if` whose `then` branch has derivatives; in `ifnest2` both conditions switch between the `hvseq` points |
| `plsos1` | SOS2 sets of a piecewise-linear term next to ranges and constraint groups: `suf_sos` removes their variables and constraints after Hessian-vector products with helper threads (`hvthreads` case q) |
| `mxnd1`, `mxnd2` | `min`/`max` without an operand that has derivatives, after other terms, also in defined variables used linearly |
| `mxnd3` | a term without derivatives (`floor(y)`, or such a `min`/`max`) added at the top level of a quadratic function: `degree_ASL` (solvers2) followed the jump that `hvcomp` takes over it and read its result slot unwritten (it called `y*y + floor(y)` quadratic, which `mqpcheckv` rejects); `o` and `c2` are decided before that jump |
| `ifcond1` | `min`/`max` and piecewise-linear terms in `if` conditions, read without derivatives: the `solvers` `fgh_read` and `pfg_read` left derivative fields of them unset and used one as an index (seen by MemorySanitizer) |
| `dvcon1`, `dvif1`..`dvif3` | shared defined variables: next to a constraint without them, in `if` branches, with another defined variable as body; in `dvif3` the conditions switch between the `hvseq` points |
| `dvlin1`..`dvlin3` | a shared defined variable whose product has a factor with a linear argument (`sin(x+y)`, `(x+y)^2`) |
| `dvfirst1`..`dvfirst3` | a defined variable holding a `max`, shared by constraints only, of one constraint, or shared by objectives other than 0: a product for another function, as the first call of the run, must not visit it |
| `ifcell1` | an `if` whose branches differ in derivatives (`floor(y)` or `y`), times another term: the result needs its own cells |
| `dvchunk1` | many defined variables starting with a `min`/`max` without derivatives: a block of derivative records overflows inside one of them |
| `an1`, `an2` | a defined variable holding a `max`, shared by constraints only (objectives only), in the range of an objective (constraint) term |
| `sg2`, `sg5` | a split defined variable with a `max`, of objective 1 only (constraint 1 only) |
| `funnelc1`, `funnelo1` | a defined variable of one constraint (of the objective) with a Hessian funnel: the funnel must be recomputed after that function is evaluated |
| `funnel2` | a defined variable shared by the objectives only, with a Hessian funnel (mirror of `funnel1`) |
| `zw2` | `dvfirst1` with a linear constraint: weights on the linear constraint only |
| `skip1`, `skipall1` | evaluation errors at some (all) `hvseq` points: points are skipped; with none left, `hvseq` must fail |
| `ifsphes1` | a single `if` whose branches both have derivatives: `sphes` after the evaluations, with an explicit or an implicit setup |
| `ifor1` | an `if` whose condition is an `or`, alone in the objective: the `sphes` structure of solvers2 `pfgh_read` lacks the `x*y` entry of the then branch (known failure) |
| `sphserr1` | a shared defined variable that cannot be evaluated at the start point: `sphsetup` after the evaluation error; a second evaluation at that point must report the error again (`evalagain`) |
| `cbase1` | a constant base 0 (`0^(y + 2*z)`, a group function): its derivatives w.r.t. the exponent are 0; solvers2 reported `pow'` (fg) or `pow"` (pfgh) for the derivatives w.r.t. the constant. |
| `cbase2` | the same in elements (`y * 0^(1 + z^2)`): solvers2 pfgh reported `pow"` for its Hessian |
| `owerr1` | `sqrt(Q)` with `Q` fixed at 0 in the constraint only, the objective given by its weight (`nobj = -1`, `ow`) and the constraint with weight 0: no error may be reported (solvers2 checked the objective under the constraint's index) |
| `negbase1` | a negative constant base with an integer exponent, `(-2)^w + w^2` at `w = 2`: the values (8 for the objective and 8 for the constraint) must agree between readers. At the exact start point (`0e`), `negbase1.err` requires errors from `objgrd` and `jacval` in both evaluation orders. The derivative tests run in builds without `WANT_INFNAN` |
| `dvmiss1` | `dvmiss1.mod` with the V segment of one defined variable removed (the header counts it): every reader must reject the file; they left a null expression, and `mqpcheckv` (qp_read users) crashed on it |
| `dvmiss2` | `dvmiss1.nl` with a second copy of the V segment of variable 2, so the number of V segments equals the header's count while variable 4 is missing: every reader must reject the file (a V segment may appear once); the fg and pfgh readers accepted it and crashed in the evaluation or while reading |
| `hes2err4` | `Q^1.852` with `Q` fixed at 0 in the objective only |
| `hes2err3` | `Q^1.852` with `Q` fixed at 0 in the constraint only: an error with the constraint's weight, none with weight 0 |
| `hes2err1`, `hes2err2` | `Q^1.852` (`(Q + y)^1.852`) with `Q` fixed at 0 by its bounds: the second derivative is undefined there; `duthes` and `fullhes` returned a Hessian without that term (solvers: 0, solvers2: Inf or NaN) and `sphes` after `sphsetup` did so in solvers2 |
| `obj2max2` | as `obj2max1`, with both objectives on the same variables (one range): the range is visited, its defined variable of objective 1 is not |
| `funnel1` | a defined variable shared by the constraints only, with a Hessian funnel |
| `obj2max1` | a second objective with a defined variable holding a `max`: products for objective 0 must not visit it |
| `elnd1`..`elnd5` | terms without derivatives (`min`/`max` of `floor`, `count`) next to other terms, also with defined variables (Hessian) |
| `lahash1`, `lahash2` | the linear-argument hash table of `pfgh_read` grows while the model is read: no linear argument may be lost (a duplicate in a range gave a wrong kept Hessian in `solvers2`, `lahash1`, and wrong gradients and products in `solvers`, `lahash2`); any change in the number of linear arguments moves the rehash |
| `dvsplit2`, `dvsplit3` | defined variables used linearly are split into terms, one term being another defined variable, which a later split variable uses nonlinearly (`solvers` `pfgh_read`); in `dvsplit3` they are also in a constraint |
| `linfun1` | a linear defined variable used nonlinearly by several functions: a linear Hessian funnel (`solvers`) |
| `dvmerge1`, `dvmerge2` | a term without defined variables, then a term in the same variable with a defined variable of that function only: the merged element must keep the defined variable (Hessian) |
| `dvgroup1`, `dvgroup2` | a defined variable split into 2 (10) segments, in the objective and in a constraint next to a group term `e^2`: the scratch of `pfgh_read` must not overrun into the group's variable markers (`dvgroup1` overran in the solvers2 library only) |
| `absdv1` | `abs` in a defined variable subtracted after a quotient and a constant: the adjoint cell of the argument of `abs` must be freed once (gradient, solvers2) |
| `dvsplit1` | a defined variable split into several terms, used nonlinearly and in a constraint (order of the backward pass) |
| `p1`, `p4`, `p5`, `s1`, `t7`, `t9` | piecewise-linear terms inside nonlinear expressions |
| `v1`, `v4`, `y1`, `y3`, `y4`, `q3` | defined variables holding `min`/`max`/`if`, single-use and shared |
| `evalerr_03_*`, `pr35_obj_sqrt` | evaluation errors in an objective next to constraints; `.err`: the objective gradient fails at the start point, the constraints do not |
| `linvar_range` | a linear term of a defined variable refers to a variable index that is neither a variable nor a defined variable (`linvar_range.mod` with the index edited): every reader must reject the file. AMPL has written such files when a variable enters only through the linear part of a defined variable that is used nonlinearly; the readers then read and wrote out of bounds |
| `linvar_nlv` | `linvar_nlv.mod` with the header's count of nonlinear variables in objectives lowered by one: a variable in the linear part of a defined variable used nonlinearly is counted as linear. Values, derivatives and the sparse Hessian must still include it (AMPL has written such headers) |
| `owner_*` | defined-variable segments whose owner field contradicts the header: must be rejected by `fg_read`, `fgh_read` (solvers) and `fg_read`, `pfgh_read` (solvers2); the solvers `pfgh` reader ignores the field and accepts them |

## Limits

- An evaluation error skips the comparisons of the routine that reported it,
  and any error skips the Hessian checks. Errors are asserted only at `0e`
  points; at the other points they are compared between readers.
- Points on a kink of `abs`, `min`, `max` or a condition would give
  finite-difference mismatches; fixtures are chosen to avoid them.
- `count` and `numberof` are covered as numbers (`ops/`: `num_count`,
  `num_numberof`, and alone in a constraint `num_count_min`,
  `num_numberof_min`) and in the condition of an `if` (`if_count`,
  `if_numberof`), besides `count` in `elnd4`.
- `pfg_read` of the solvers library is not covered.
- An NL header that counts as linear a variable which enters a defined
  variable's linear part (`linvar_nlv`): Jacobian entries that the file
  omits for it stay missing.
- Sequences of points are covered for `hvcomp`, `hvcompd` and `hvcomps` in
  both libraries. Objectives other than 0 enter the Lagrangian only in the
  fixtures with several objectives (`-obj<k>` tests).
- Known open defects of the solvers2 library, not covered by fixtures:
  - `sphes` and `fullhes` with an `if` (even a single one, e.g.
    `s.t. c: (if x > y then u*z*x*t else sin(x)) <= 100;` gives an
    incomplete sparsity structure in the `then` branch; `ifor1` covers one
    such case) or with nested `min`/`max` give wrong values or crash;
  - `hvcomp` is wrong in some models with nested `min` in the objective
    next to a `min` in a constraint (right with `ihd_limit = 0`), and with
    an `if` in defined variables;
  - an `if`, `logistic` or a power with a `floor` exponent in a defined
    variable that becomes a Hessian funnel is handled (`op_if_fun`,
    `op_if_funvar`, `op_if_funcst`, `op_if_funthen`, `op_if_funcstthen`,
    `op_if_funcstelse`, `op_logistic_fun`, `op_pow_funfloor`,
    `op_signpow_funfloor`; only their scaling checks are known
    failures, as in all fixtures with `if`). `min` and `max` there
    make `hvcomp` and `sphes` loop or stop (`bad *o = 165 in hfg_fwd`),
    because the funnel code does not follow their selected operand;
    covered by `op_max2_fun3`, `op_max2_funsq`, `op_max2_funvar` and
    `op_min2_fun3` (known failures). A follow-up pull request with
    library fixes makes the funnel code follow the operand; it also
    fixes a crash in `funnelhes` that the same fixtures show once the
    loop is gone, in `hvcomp` of a Lagrangian without the objective that
    holds the funnel, before that objective is evaluated (`hvseq` modes
    `Q` and `R`);
  - `floor` with defined variables: `pfgh_read` may stop with
    `bad e->op = 13 in ewalkg`, and some such models crash the
    Hessian-vector products;
  - `pfgh_read`: a defined variable split into several terms (used
    linearly in a function) can get wrong derivatives, e.g. when another
    defined variable that uses it enters a constraint nonlinearly.

## Operand shapes, aligned forms and service checks

### More `ops/` fixtures

- `op_logistic` (operator 79) and `op_signpow` (operator 80) have no
  AMPL syntax. Their models declare `function logistic;` or
  `function signpow;`; the generator turns the function calls AMPL
  writes into the operators (`gen/nl_ops.py`, text and binary files)
  and takes the expected values from an equivalent model
  (`1/(1 + exp(-x))`, `sign(x)*abs(x)^y`). `op_signpow_neg` uses a
  negative base with a non-integer power. `op_signpow_negbase` has a
  negative constant base alone in the objective; `op_signpow_neggroup`
  puts it in a partially separable group of a sum. `op_signpow_negvar`
  starts at a strictly negative variable with exponent 2.5.
- Contexts of the binary operators, besides `_vv`, `_vc`, `_cv`, `_ee`,
  `_con`, `_prod`, `_dv`, `_fun`, `_funvc`, `_funcv`: `_ve` (plain
  variable and an expression as operands, the operator being the whole
  function), `_sq` (the operator next to a quadratic term) and `_funsh`
  (a shared defined variable with an operation inside an operand).
- `op_logistic_fun`, `op_if_fun`, `op_if_funvar`, `op_if_funcst`,
  `op_pow_funfloor`, `op_signpow_funfloor`: the operator in a defined
  variable that is shared by several nonlinear terms, so that the
  Hessian code may turn it into a funnel (`if` with two expression
  branches, with a variable branch, with a constant branch; a power
  whose exponent is `floor(z)`).
- `op_max2_fun3`, `op_max2_funsq`, `op_max2_funvar`, `op_min2_fun3`:
  `min` or `max` in a defined variable used in three terms with other
  variables (with fewer, `pfgh_read` builds no funnel): expression
  operands, an operand shared with the rest of the defined variable,
  a plain-variable operand. Their tests have a time limit of 10 s,
  because the funnel code of this library loops on them.
- `<fixture>_s1`, `<fixture>_s2`: shifted copies. The solvers2 readers
  store some operations in two forms, chosen by the position of the
  operation in the reader's expression array. A copy has one (`_s1`:
  `sin(pad)`) or two (`_s2`: `sin(pad) + cos(pad)`) operations of a
  padding variable in an objective ahead of the tested one, which moves
  everything after it: between the base fixture and its two copies both
  forms are met by `fg_read` and by `pfgh_read`. The list of shifted
  fixtures is `SHIFTED` in `gen/gen_fixtures.py`: `less`, `signpow`,
  `min`/`max`, `forall`/`exists`, powers (`op_pow`: constant base or
  exponent), `and`, `or`, implies-else, piecewise-linear terms
  (`op_plterm`) and `if` with constant branches (`op_if_cst`). `count`,
  `numberof` and `alldiff` have one form only and no copies.
- `gen/align_forms.py <build>` proves it: it builds copies of the solvers2
  readers that print each choice of form and checks, occurrence by
  occurrence, that for each reader some copy of every family stores an
  operation in the other form than its base fixture (`_s1` moves
  `fg_read`, `_s2` `pfgh_read`). It also lists the choices no copy moves:
  on 64-bit platforms the position of `OPIF1align`, `OPIF0align`, the
  `OP_GOTOalign` of implies-else and of an `if` without derivatives, and
  in `pfgh_read` some `min`/`max` list forms is fixed by the code before
  them, so a shift in the model cannot reach the other form. The result
  depends on the pointer size; run it after changing the models or the
  readers.
- `num_numberof_min`, `num_count_min`: the counting operator alone in a
  single constraint, nothing else in the model.
- The conditions `atleast`, `atmost`, `exactly`, their negations and
  `alldiff` are wrapped as `exists {j in 1..1} (...)` in the `if_*`
  models: AMPL evaluates them otherwise and writes no operator.
- `gen_fixtures.py check` (also run by `gen_fixtures.py nl`) verifies
  that the text and the binary file of every `op_*`, `if_*` and `num_*`
  fixture contain the operator the fixture is named after.
  `gen/ampl_version.txt` records the AMPL version that wrote each
  fixture.

`feat/feat_qpnl1` and `feat/feat_qpnl2` hold a quadratic term followed
by a non-quadratic one and the reverse, in the objective and in a
constraint: the quadratic-form routines must answer "not quadratic"
whatever they met first.

### Checks

| Tests | Checker | What is compared |
| --- | --- | --- |
| `sphes2.<fixture>.<lib>-pfgh` | `ops/sph2check.c` | every ordinary fixture of `nl/`, `ops/` and `feat/` (not those with an error at the start point): the sparse Hessian at several spread points, in both orders, on one problem instance, against a fresh instance per point: state left by one point must not enter the next. Status 4 if nothing was compared. The summary line counts the pairs whose two structures differ; on 64-bit macOS none does for any fixture (the structure does not depend on the point), so the test compares values only |
| `rtrip.<fixture>.<lib>-<reader>.g`, `.b`, `.gk` | `ex-nlcopy`, `derivcheck` | every `ops/` and `feat/` fixture read and written again by `fg_write` (text, binary, text with the `k` segment first): the copy must give the records of the original |
| `rtrip.<fixture>.<lib>-fg.text` | `ex-nlcopy`, `nltextcmp` | every `feat/` and `svc/` fixture: the text copy must be the original up to the order of the segments, comments, the header's name lengths and zero suffix values (`nltextcmp.c`). `feat_compl` loses its complementarity conditions, `svc_suf` its logical constraint (known failures) |
| `rtrip.<fixture>.<lib>-fg.dump` | `ex-nlcopy`, `nldump` | the fixtures with a dump in `read/dump` (`cmb_*`, `feat_*`, `svc_*`): the copy's dump equals the original's |
| `example.gjh-*.<lib>` | `examples/gjh` | the gradient, Jacobian and Hessian files of the `gjh` example against `examples/expected/*.gjh` (dense and sparse form) |
| `example.evalchk-*.<lib>` | `examples/evalchk` | the solution message of `evalchk` on models with evaluation errors |
| `names2.plain`, `.crlf`, `.long` | `svc/namecheck.c` | `var_name`, `con_name`, `obj_name` from `.row`/`.col` files: with CR LF line ends the names carry no CR; a name of 600 characters is not cut or split and the names after it keep their places (`svc/names/`, written by `gen_variants.py`) |
| `optsw.*.<lib>` | `svc/optcheck.c` | `getstub` and `getopts`: switches together and apart, `-s`, `-AMPL`, `--` forms, `key=value` and `-key value` on the command line, `-v`, `-=`, `-?`, a missing stub, an unknown switch; `-u` lists the functions when the driver sets `ASL_OI_want_funcadd` and must be rejected otherwise |
| `solforms.*.<lib>` | `svc/solforms.c` | `write_sol` with both vectors, with x only, with y only, with neither, without an `Option_Info`, and `write_solf`: the file text and what `read_sol` returns from it |
| `drvseq.*.xknown`, `.xknown_ignore`, `.xknownerr`, `.twice` | `svc/drvseq.c` | values, derivatives and individual constraint rows between `xknowne` or `xknown` and `xunknown`, called with the known point, and a Hessian immediately after `xknown`. The ignore mode (`fg`, `pfgh` of the solvers library) verifies that the library's switch takes effect: calls with another array while x is known, which otherwise work at the known x, must then differ, and every other comparison must agree. solvers2 drops the switch at its first evaluation at a new x and skips the start point's common expressions with it, so the mode is not run there. The error mode checks reporting and recovery, including a defined variable evaluated by `xknowne`; `twice` checks that a second call at a point with an error reports it again |
| `drvseq.*.avals` | `svc/drvseq.c` | a read into the caller's `A_vals` with `Fortran = 1`: column starts and row numbers from 1, the linear rows' coefficients, and `jacval` of the nonlinear rows (`n_conjac = {0, nlc}`) through a `Cgrad` built from that structure, as column-oriented drivers do. `fg` and `fgh` readers only: `pfgh_read` builds its structures from its own `Cgrad` and does not accept a caller's `A_vals` for nonlinear constraints |
| `drvseq.*.wantderiv` | `svc/drvseq.c` | values with `want_deriv = 0`, as drivers ask for them in a solver's step that needs no derivatives, then derivatives at the same point with `want_deriv` restored: they must equal those of a copy of the problem that never got values only. Six call orders (0-5): `objval` and `conval`, then `objgrd` and `jacval` (twice); the order of drivers of column-oriented solvers (constraints, then objectives, each between `xknowne` and `xunknown`, values only, then with derivatives); `conival`, then `congrd` of every row; the objectives with derivatives first, then the constraints values only, then all derivatives; values only after `xknowne`, then the derivatives through an array holding another point, which must be ignored while x is known (the routines work at the known x, as the value routines ignore X); and the same through an array holding x on a copy whose variables 1 and 2 are swapped through `vmap` after reading (at least three variables), against the same calls without `want_deriv = 0` on another permuted copy. Orders 0-4 at the start point and at a second point, order 5 at the start point. At a point where the plain calls report an error, orders 0-4, order 6 (values only after `xknowne`, ending on `conval`, then `objgrd` of each objective and `congrd` of each row) and order 9 (the same, but the values end on `objval` and `congrd` comes before `objgrd`) run on new copies, and every `objgrd`, `jacval` and `congrd` must report an error, or none, as the first call at that point after a visit elsewhere does on another copy, with its values where it reports none: a derivative error belongs to the functions that use the failing expression. At a point without errors two more orders are checked the same way: `conval`, `conival` of each row values only, then `jacval` (7); `conival` of each row, `conval` values only, then `congrd` of each row (8): a value call with `want_deriv = 0` between two derivative calls must not leave partials of the first in use. Every ordinary fixture of `nl/`, those of `drvseq.*.xknown`, and of `svc/drv`: `drv_err_wd` (a derivative-only error, `sqrt` at 0, in a defined variable that the objective and a constraint share), `drv_err_wdc` (used only by the constraints), `drv_err_wdo` (only by the objectives), `drv_err_wdb` (beside a defined variable that the objective uses too), `drv_cpow_obj` and `drv_cpow_con` (a power with a constant base, whose partial derivative values with `want_deriv = 0` leave 0), for every reader |
| `drvseq.drv_err_cpow.*.conjac` | `svc/drvseq.c` | `conval` of the rows before the first row with an evaluation error at the start point (`n_conjac` restricted to them), with derivatives; `conval` of all rows with `want_deriv = 0`, which ends at the error after a power with a constant base in an earlier row wrote 0 into its partial derivative; then `jacval` and `congrd` of the earlier rows with derivatives (on another copy `congrd` alone) must equal the first calls at that point: the error must not leave the first `conval`'s record that those rows hold their partials. Every reader |
| `drvseq.drv_reuse1.asl2-fg.reuse`, `drvseq.drv_reuse2.asl2-fg.reuse` | `svc/drvseq.c` | which evaluations the derivative routines of solvers2 `fg_read` repeat after values with `want_deriv = 0` at the same point (counts from the workspace's `EvalStats`): `objval` then `objgrd`, `conival` then `congrd`, `conval` then `congrd` of each row, `conval` then `jacval`, each on a new copy, with derivatives equal to the plain ones. A function is evaluated again exactly when its evaluation skipped partial derivatives (`sin`, `cos`, `log`, `sqrt`, a constant-base power), not when its operations store them anyway (sums, products, `abs`, squares, `exp`, `tanh` beyond 175); `jacval` evaluates all rows again if one row skipped some. The ranges of shared defined variables left marked for computing again are checked too (`drv_reuse1`: the range of all functions skips, the others do not; `drv_reuse2`: the mirror) |
| `errctl.*` | `svc/errctl.c` | error returns, jump-buffer precedence, messages and exit statuses with null or negative `nerror`; evaluating a new point and returning to the error point after a jump |
| `erragain.*` | `svc/erragain.c` | an evaluation error at a point, then more calls there: every call must report it (a second call, a call after another routine met the error, a call after a visit to a point without errors), and at that other point the results must equal those of a new copy of the problem, also on a second call there, which must not evaluate again. `fgh`'s Hessian routines do not evaluate: there each call is `objval` and `conval` first, and an error reported by either counts. `xknowne` and the Hessian routines (`hvcomp`, `hvcompd`, and with `pfgh` `sphes` and `fullhes`) for every reader; `objval`, `conval`, `objgrd`, `jacval` too where `drvseq` and `errctl` do not run: `qp_read` and the multithreaded `solvers2` library, there with a second workspace that evaluates the other point between the calls (`.ws2`). With `pfgh` also the Hessian routines with `nerror` (`sphese`, `fullhese`, `duthese`, `hvinite`, `hvcompe`, `hvcompde`, `hvcompse`): after the error they report at the start point, `objval` and `conval` at the other point without `xknown` must give the new copy's values (x must not be left known). Fixtures `svc/drv`: `drv_errdv` (a shared defined variable) and `drv_err` (function bodies). Option `.xk` (`drv_err`, nerror routines): `xknowne` at the error point before the routine; x must then stay known, so `objval` and `conval` through another array give what a new copy gives at the error point. Option `.objrep` (`drv_err_objrep`, an error in a nonlinear constraint that objective replacement keeps): the same steps with the problem read with `ASL_obj_replace_ineq` and `ASL_obj_replace_eq`, whose Hessian routines are separate. `wdobjgrd`, `wdcongrd`, `wdjacval` (`drv_err_wd`, every reader): `objval` and `conval` with `want_deriv = 0` at a point where only a derivative fails (`sqrt` at 0 in a defined variable shared by the objective and a constraint), then `objgrd`, `congrd` of row 0 or `jacval` there must report the error, which the value calls left unevaluated; `.xk`: all of it between `xknowne` and `xunknown`, so that the value calls end on a linear row before the derivative call; `.xk0`: the same with `want_deriv = 0` already at `xknowne`, so that the shared variable has no derivatives at x: the derivative call must report the error as that of its own function |
| `objrep.*` | `svc/objrep.c` | objective replacement for inequalities and equalities. Checks maps, values and derivatives against the original problem, and reads back a solution written from the reduced problem `.hes` (pfgh): the Hessian of the Lagrangian against the original one with the removed constraint weighted. `.hesobj` (pfgh): the Hessian column by column with `hvcompe` after `objval` alone at each point, so that the routine must evaluate the constraints itself; at the start point of `drv_err_objrep` it must report the error of a constraint that stays |
| `ewcheck.*` | `svc/ewcheck.c` | interleaved ASL2 workspaces against serial evaluations, including Hessians, errors and `xknown`. With the multithreaded library and POSIX threads, two threads evaluate through separate workspaces |
| `func.*` | `svc/funccheck.c` | functions registered by static `funcadd`: numeric and string arguments, values and derivatives against equivalent models, and evaluation errors and missing functions (`ASL_allow_missing_funcs` with `fg` only, the reader `asl.h` documents it for) |

`gen/gen_calls.py` regenerates `svc/drv` and `feat/func` with AMPL.
The latter stores the text and binary fixtures, their equivalent models,
and expected starting values where the functions have an equivalent
expression.

More `read/` variants (`gen/gen_variants.py`): `feat_rows__junk`
(letters right after the numbers of constants and starting values, where
the readers stop scanning), `feat_rows__tokens` (starting values written
`0x10`, `1d2`, `1,9`, `3e`, `+1.1`, `.5e1x`; its own dump holds what the
readers make of them today: 16, 1, 1, 3, 1.1, 5, which is not a documented
requirement but would change unnoticed with another `strtod`) and `__inf`
(every bound written as a range
with `Infinity`, `-Infinity` or `1e400` for the missing side) must be
read like the base file, `__inf` with its own dump; `__emptyj` (a `J` segment with
no entries) and `__nvar0` (a header with no variables) must be
rejected.

Not covered here: a NaN token in an NL file; a header with no
constraints and no objectives; `gjh` output of models whose entries
differ between the libraries in the last digit.
