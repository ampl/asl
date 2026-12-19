# Design of the ASL test suite

This note explains how the tests in `test/` are built and why, for
reviewers and for anyone who adds a test. What each test does and how
to run it is in [README.md](README.md); each checker describes its
arguments in the comment at the top of its source file.

## 1. Purpose and scope

The suite checks the contract between the library and its callers:
what a solver driver can rely on when it reads an `.nl` file, evaluates
functions and derivatives, uses the services around evaluation, and
writes a solution. Both libraries, `solvers` and `solvers2`, run the
same tests.

| Library | Readers with evaluation | Other readers checked |
|---|---|---|
| `solvers` | `fg_read`, `fgh_read`, `pfgh_read` | `f_read` (linear models), `qp_read` (quadratic detection, dumps) |
| `solvers2` | `fg_read`, `pfgh_read` | `f_read`; here `qp_read` is `fg_read` and `pfg_read` is `pfgh_read` |

`pfg_read` of `solvers` installs no evaluation routines and is not run;
`solvers2` has no `fgh_read`. The tests need only the library, a C
compiler and CMake; Python and AMPL only regenerate the fixtures.

Out of scope: the drivers under `solvers/` and AMPL itself; the C++
wrapper in `src/cpp`; the Fortran-style entry points (`jacdim`,
`densej`, ...); loading function libraries at run time (`AMPLFUNC`,
`-i`): the tests register imported functions statically; performance.

## 2. Principles and oracles

A test needs an oracle, something that says what the right answer is.
The suite uses five kinds, in this order of preference.

1. **Values computed by AMPL.** For each fixture of `ops/` and `feat/`,
   AMPL prints the objective values and constraint bodies at the start
   point with 17 digits (`<fixture>.exp`); `valcheck` compares every
   reader with them. Only this oracle is independent of the library.
2. **Agreement between readers and libraries.** Another reader, the
   other library, the binary copy, a format variant and the copy
   written by `fg_write` must give the same results. `derivcheck`
   writes a record of them; the first configuration is the reference,
   and for Hessians the first reader with Hessians whose test is not a
   known failure (`aslHesRef` in `CMakeLists.txt`).
3. **Finite differences.** Gradients and Jacobians are compared with
   central differences of the values, Hessians and Hessian-vector
   products with differences of the Lagrangian gradient (`derivcheck`,
   `hvseq`). This needs no expected file but cannot check values, and
   it is blind on a kink, so fixtures keep their points off kinks.
4. **Identities and metamorphic checks.** Two ways of computing the
   same thing must agree:
   - entry points: `conival`/`conval`, `congrd`/`jacval`, `duthes`,
     `sphes` and `hvcomp` against `fullhes`, `n_conjac` (`idcheck`);
   - weights: the Hessian is linear in the weights (`idcheck`); `hvseq`
     modes `w` and `W` change one weight at a fixed point;
   - scaling: `conscale`, `varscale`, `lagscale` act as "Hooking Your
     Solver to AMPL" says (`idcheck`, tests `scale.*`);
   - call order: values or derivatives first, a Hessian with or without
     prior evaluation, `xknown` or not (`derivcheck`, `hvseq`, `drvseq`);
   - repeated calls: the same call again, a sequence of points, a fresh
     instance per point (`derivcheck`, `hvseq`, `sph2check`, `ewcheck`);
   - two-point sparsity: the `sphes` structure set up at one point holds
     the nonzeros at another (`sph2check`);
   - round trip: the `fg_write` copy gives the same results and, as text,
     the same segments (`rtrip.*`, `nltextcmp`).
5. **Expected files checked once by hand** against AMPL (`.sol` files
   read back, names, suffixes, bounds) or the NL format. Where a file
   pins behaviour no document requires (`feat_rows__tokens`), the
   README says so.

### Tolerances

Each comparison has the tolerance of what it compares (values from the
code; the README "Tolerances" table lists most of them):

| Comparison | Tolerance | Why |
|---|---|---|
| derivative against a central difference (`derivcheck`, step 1e-5 (1 + \|x\|); `hvseq`, step 1e-6, smaller near a bound) | 1e-4 relative | truncation and rounding error of the difference |
| results equal up to rounding: other reader, `sphes`/`fullhes` against `hvcomp`, symmetry, the same call again (`derivcheck`) | 1e-9 relative, absolute floor about 1e-12 | other order of operations, same mathematics |
| identities in one reader (`idcheck`), values against AMPL (`valcheck`), `sph2check`, `objrep`, `funccheck` | 1e-9 (1 + sizes) | the same, or AMPL's own evaluator |
| the same code on both sides (`drvseq`, `ewcheck`) | 1e-13 (1 + \|value\|) | only the call sequence differs |
| one `sphes` call against the next (`sphcheck`); Hessian entry points (`hesmatrix`) | 1e-12; 1e-10 | one reader, one point |
| expected text (`cmpnum`) | the same text unless a test gives `ATOL`/`RTOL` (`gjh`, `et`: 1e-12) | the library's own output |

An infinity agrees only with the same infinity and a NaN with nothing;
no tolerance makes an infinite value agree with a finite one. The one
exception is an expected file that holds the text of a NaN. Records hold
17 significant digits, so a reference read back is the computed value.

No checker passes on nothing: `hvseq`, `sphcheck` and `sph2check` fail
when too little was compared, `run_compare.cmake` when output is missing.

## 3. Layout

| Directory | Content |
|---|---|
| `nl/`, `models/` | the original fixtures, each made for a defect found and fixed |
| `ops/` | one model per NL operator (`op_*`), per `if` condition (`if_*`), per counting operator used as a number (`num_*`); compositions (`cmb_*`) |
| `feat/` | kinds of rows and bounds, integer variables, several objectives, networks, complementarity, linear and quadratic programs, objective replacement; `feat/func/`: imported functions |
| `svc/` | options, names, suffixes, `.sol` files, SOS, priorities, number formatting; `xknown`, error control, objective replacement, workspaces, imported functions |
| `read/` | accepted variants of AMPL-written files (`nl/`), damaged files (`bad/`), expected reader dumps (`dump/`), reader flags (`flags.txt`) |
| `fixed/` | the fixed-variable mask of solvers2: models reducing to known functions, an AMPL reduction, masked against unmasked evaluation on a few fixtures, masks set on every operator model |
| `examples/` | the programs of `src/examples` with expected outputs |
| `gen/` | generators (Python standard library only) and the AMPL version |

Each area has its own `CMakeLists.txt` and CTest label. Checkers are C
programs, built once per library. Test names have the form
`<family>.<fixture>.<lib>-<reader>.<variant>`, for example
`deriv.op_sin.asl2-pfgh.1v`. A full run with the multithreaded
libraries has about 36,000 tests; most are `hvseq`, `deriv`, `scale`,
`value`, `ident`, `rtrip` and `dump`.

**Contexts.** A defect often shows only where an operator sits. Each
operator model uses it in an objective, in constraints, with a constant
operand, in a product, under a square and in a shared defined variable.
Single-context models isolate the cases: operand shapes `_vv`, `_vc`,
`_cv`, `_ee`, `_ve`; `_con`, `_prod`, `_sq`, `_dv`; and `_fun*`, a
defined variable used by several terms (a Hessian "funnel"). `cmb_*`
hold defined variables of every class AMPL distinguishes.

**Shifted copies.** The `solvers2` readers store some operations in one
of two forms, chosen by the operation's position in the reader's array.
`<fixture>_s1` and `_s2` put one or two operations of a padding
variable in front of every function body, so that between a base
fixture and its copies both forms are met by `fg_read` and `pfgh_read`.
`gen/align_forms.py` proves this with instrumented copies of the
readers and lists the forms no shift can reach.

**Generators.** `gen_fixtures.py` writes the operator models and, with
AMPL, the text and binary files and `.exp` (`check` confirms each file
holds its operator); `nl_ops.py` turns function calls into `logistic`
and `signpow`, which have no AMPL syntax; `gen_variants.py` writes read
variants and damaged files, `gen_dumps.py` dumps from the text file
alone, `gen_calls.py` the fixtures of `feat/func` and `svc/drv`. The
AMPL version that wrote them is in `gen/ampl_version.txt` (and beside
`feat/func` and `svc/drv`). `.gitattributes` turns off line-end
conversion: fixtures are compared byte for byte or token by token.

## 4. Map from the library contract to the tests

| Area | What is checked | Families |
|---|---|---|
| Reading | sizes, bounds, starting values, duals, senses, linear parts, `goff`, for every reader, storage layout (`A_vals`, `Fortran`, `ASL_sep_U_arrays`, `ASL_rowwise_jac`, `ASL_use_Z`) and `want_xpi0`; each bit of `enum ASL_reader_flag_bits`; text and binary; format variants; damaged files; `return_nofile`; `.row`/`.col` | `dump`, `flags`, `flagjac`, `reject`, `readerr`, `read`, `nofile`, `names2`; `deriv`, `value` on `read/nl` |
| Evaluation | `objval`, `conval`, `conival` against AMPL, with and without derivatives; `f_read` values from the linear parts | `value` |
| Derivatives | `objgrd`, `jacval`, `congrd` against differences and other readers; every element written; `n_conjac`; errors at a point (`.err` files) | `deriv`, `ident` |
| Hessians | `hvcomp`, `hvcompd`, `hvcomps`, `sphes`, `duthes`, `fullhes`: differences, each other, other readers; point sequences; weights; structure at another point; undefined second derivatives; quadratic detection; scaling | `hvseq`, `deriv`, `ident`, `sphes1`, `sphes2`, `hesmatrix`, `hes2err`, `owerr`, `qp`, `degree`, `scale` |
| Solver services | `getstub`, `getopts`, keyword functions, `$solver_options`; names; suffixes in and out; `write_sol` forms, `read_sol`; `suf_sos`; `mip_pri`; `g_fmt`, `strtod`, `Sprintf` | `option`, `optsw`, `names`, `suffix`, `sol`, `solforms`, `sos`, `priority`, `numbers`, `example` |
| Call sequences | `xknowne`, `xknown`, `xunknown`; caller `A_vals` with `Fortran = 1`; `nerror`, `err_jmp`, `err_jmp1`; an error reported again at the same point, also by the Hessian routines; objective replacement and its maps; `solvers2` workspaces, also in two threads | `drvseq`, `errctl`, `erragain`, `objrep`, `ewcheck` |
| Imported functions | numeric and string arguments, values and derivatives against an equivalent expression, errors, missing functions | `func` |
| Writing | `fg_write` copies, text and binary: results, segments, dumps; `gjh` output | `rtrip`, `example` |

## 5. Known failures and CI

A test that fails because of a library defect stays in the suite and
fails visibly, with the CTest label `known-failure`;
`ctest -LE known-failure` runs the others.

- `known_failures.txt` is an exact list: test names grouped under a
  comment naming the defect; `-mt` tests share their library's entry.
  CMake warns about entries that match no test.
- `known_failures_flaky.txt`: regular expressions with reasons, for
  outcomes that depend on memory contents or the platform (binary
  integer constants in `solvers` `fgh_read`, `numberof` in `solvers2`
  `pfgh_read`, implies-else in `solvers` `pfgh_read`, `less` in
  `solvers2` `fg_read`). These tests may pass.
- `check_known_failures.cmake` reports each listed test that passed in
  the labelled run (an unexpected pass: the list must be written again);
  with `STRICT` this fails the step. Flaky tests, tests that did not run
  and tests "Not Run" because their reference failed are not counted.
- `gen/known_failures.py` writes the list from full-run logs: it keeps
  the defect comments, drops passes, puts new failures under "not yet
  classified", and turns tests that failed in some logs and passed in
  others into flaky patterns (`--flaky-out`).

Every CI job runs `ctest -LE known-failure`, then the labelled tests in
a step that does not fail the build, uploads that log as a
`known-failures-*` artifact, and runs the check with `STRICT` taken from
the workflow variable `kf_strict`. It is `ON`, since the lists are clean
on every CI platform: a listed test that passes fails its job. To
regenerate the list from CI, merge the downloaded artifacts with
`gen/known_failures.py --configs ...` and review the result; labelled
logs only shrink the list, new failures need a full run. The present
list comes from macOS arm64, Apple clang, Release, multithreaded
libraries built. A changed list can move the Hessian reference of
`derivcheck`, so run the suite twice after changing it.

## 6. How the suite was validated

- **Checker mutants.** Checkers with one comparison disabled had to fail
  where the original passed: `hvseq` mode `w` catches a mutant that
  ignores the constraint weights, `nltextcmp` a changed suffix count;
  saved mutants of the `svc/` checkers return 3; an edited bound in a
  dump fails its test.
- **Library mutants.** The library's switch that makes `xknown` do
  nothing (kept as `drvseq.*.xknown_ignore`), a build that clears the
  jump buffer, and one where two workspaces share state are detected.
- **Damaged files.** About a thousand mutated fixtures were read by four
  reader configurations under AddressSanitizer; a crash on a negative
  count of common expressions became a `read/bad` fixture.
- **Sanitizers.** Debug builds with AddressSanitizer and
  UndefinedBehaviorSanitizer, clang and GCC, found uninitialised reads
  under an `if` with `or` or `implies` and, with GCC only, unaligned
  loads in the `solvers2` operation stream. An imported-function defect
  of `solvers2` `fg_read` showed only with link-time optimisation. Leak
  checking was off. Any sanitizer report fails its test.
- **Earlier revisions.** On earlier library revisions, including the
  `v1.0.2` tag, the extra failures are mostly defects fixed since; one
  regression was found (`less` in a defined variable, `solvers2`
  `pfgh_read`).
- **Regeneration.** Rerun with the recorded AMPL version, the
  generators reproduced the committed fixtures byte for byte.
- **Threads.** With `asl-mt` and `asl2-mt` built, `derivcheck` and
  `hvseq` run every fixture with them (label `mt`), and `ewcheck` uses
  two POSIX threads. ThreadSanitizer was not run.
- **Reviews.** Several independent rounds; a finding counted only when
  reproduced by a failing test, a sanitizer report or the exact lines.
  Local runs used macOS on arm64; Linux and Windows run only in CI.

## 7. Not covered, and next steps

Left out on purpose: a coverage percentage as a target; solver runs and
stored solver output; points on kinks of `abs`, `min`, `max` and
conditions; `solvers` `pfg_read`, the Fortran-style entry points,
walking the expression tree, byte-swapped binary files, reading from a
pipe; a NaN token in an NL file, a header without constraints and
objectives, and files from other NL writers (Pyomo, JuMP).

Next steps:

1. A Linux job with AddressSanitizer and UndefinedBehaviorSanitizer.
2. `mqpcheckv` in its count-only form with evaluation after it;
   `lconval`.
3. Regenerating `known_failures.txt` once library fixes are merged.
4. Small items: `nltextcmp` calls two empty files equal (no test reaches
   this); the CI check step should be skipped when no log was written.

## 8. How to add a test

**An operator or context.** Add it to the tables of
`gen/gen_fixtures.py`, run `python3 gen/gen_fixtures.py models`, then
`python3 gen/gen_fixtures.py nl <ampl> <name>`: it writes the text and
binary files and the `.exp`, records the AMPL version and runs `check`.
CMake picks up every `ops/nl/*.nl`. An operation that `solvers2` may
store in two forms also goes into `SHIFTED`; then run
`gen/align_forms.py <build>`. Operators without AMPL syntax go through
`nl_ops.py`.

**A feature fixture.** Write `feat/models/<name>.mod` and run
`gen_fixtures.py nl <ampl> <name>`. For a reader dump add it to `DUMPS`
in `gen/gen_dumps.py`; for format variants, to `BASES` in
`gen/gen_variants.py`.

**A service check.** Write a checker in `svc/` that compares two ways
of doing the same thing, or prints what the library delivers for
`cmpnum`; it exits 0, or 3 on a difference, and fails when nothing was
compared. Register it for both libraries in `svc/CMakeLists.txt`. Check
each expected file by hand once and say how in the README. Models for
AMPL go into `svc/drv/models` (`gen/gen_calls.py`).

**Afterwards.** Run the full suite. A test that fails because of a
library defect stays: regenerate the list with `gen/known_failures.py`
and give new entries their defect comment.
