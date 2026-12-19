# GH-55 · Fixed variables in ASL2 derivative evaluation

Review · Codex, revised by Claude · 2026-12-18 UTC

[ampl/asl issue 55](https://github.com/ampl/asl/issues/55) · [PR 66](https://github.com/ampl/asl/pull/66) · [Base PR 75](https://github.com/ampl/asl/pull/75) · [Contract, section 2.9](../../../specifications.md#29-fixed-variables-in-asl2-derivative-evaluation)

## Goal and scope

Let ASL2 callers differentiate with selected coordinates held constant
without changing bounds, reloading a model or changing symbolic sparsity.
At q = 0 with q fixed, the derivatives in x of `sqrt(q)*x` and
`(q^0.7 + x)^2` should be usable. The singular second derivative of
`q^1.852` should leave the free Hessian block usable. Preserve ordinary
ASL behavior for free variables and errors in function values.

Support first derivatives in fg and pfgh and second derivatives in
pfgh. Hessian-vector products take the fixed components of the
direction as zero. ASL1, dynamic branch activity, general overflow and
external function errors are outside the scope.

## Acceptance criteria

- Every required item of the review of PR 66 is fixed, and every other
  item is fixed or answered in the reply.
- `ctest -LE known-failure` passes and the strict known-failure check
  is clean in a Release build with the MT libraries; the `fixed` area
  fails only on its listed tests also with `WANT_INFNAN` and under
  AddressSanitizer and UBSan. The maintainers' Windows builds pass.
- Merge is the maintainers' decision; the task is done when PR 66 is
  merged or closed.

## Decisions

- Copy the mask into the evaluation workspace. Compile dependencies on
  the first nonempty mask and replay them on a change of fixed set.
  Retain the compiled program and last activity array across clears.
  Keep a list of the fixed indices for the output zeroing. A program
  shared by all workspaces of one ASL is left for later.
- Propagate dependencies structurally. Include both conditional branches
  and all candidates of extrema. A numerical zero alone never establishes
  independence. Handle mixed operands of powers and atan2 separately.
  pfgh finds activity in derivative instructions only, so it can treat
  an operand as inactive where fg does not (documented in section 2.9).
- Invalidate point-dependent caches and deferred errors on a change
  of fixed set, including at an unchanged point. Equivalent assignments
  and output policy changes preserve cached numerical results.
- With flags 0 the caller ignores fixed entries. With `ASL_fixed_zero`
  write positive zeros to those positions in the caller's output.
  Keep internal derivative caches, groups, funnels and sparsity intact.
  Products zero the fixed components of a copy of the direction in
  both modes (review of PR 66: a violated precondition was silent).
- Dense Hessians zero only the n by n block they fill, n =
  max(c_vars, o_vars), which is below `n_var` after `ASL_cc_simplify`.
- fg's masked signpow path at a zero base is limited to 0 < R < 1,
  where the first partials are infinite; for R >= 1 fg keeps the
  ordinary finite first partials. pfgh still replaces the singular
  second partial for 1 < R < 2 (section 2.9).

## Progress and next step

Rebased onto `task-053/external-issues` (PR 72) at `5e5089d`; the one
conflict, five signpow hunks of `eval1.c`, was resolved as the review
proposed. The review's required items, its threads, specification,
direction and test items, its optional items and its comment requests
are addressed in follow-up commits on the rebased branch; see
Validation. An independent check of those commits found no test for
the signpow range; `unitpower` is added. A second round of review changes followed.
The tests were then cut back to the design of the PR commit: analytic
cases, the comparison with no mask on six fixtures and the AMPL
reduction, with a few variants and a sweep of masks over the operator
models, in place of a comparison on every fixture of the suite.
All of it was then rebased onto `task-053/eval-followups` (PR 75) at
`543f536`. PR 75 lets fg reuse values computed with `want_deriv = 0`
when they skipped no partials (`Partials` in `eval1.c`): the masked
shortcuts of `eval1.c` test `Partials` where they tested `wd`, so that
the masked `signpow` path records the partials it skips (case
`valuesfirst`). PR 73 keeps small products serial: the thread variants
set `sph_opts` 512, and section 2.9 describes the shared workspace.
Open:

- `whole.nl` and `eliminated.nl` need `gen/ampl_version.txt` entries and
  `models/compare.mod` the documented options; both need AMPL to
  regenerate the pair.
- Update the pull request and reply to the review.

## Delivery and recovery

- Branch `asl2-fixed-variables` of `alglib-project/asl` is the head of
  PR 66: the PR commit, rebased onto PR 75, and the follow-up commits.
- Library: `src/solvers2` (`fixedmask.c`, `fixedmask1.c`,
  `fixedmask.h` and the callers). Tests: `test/fixed`,
  `test/fixedmask.c`, `test/fixedcompare.c`, `test/fixedsweep.c`.

## Validation and review

- Release build, Linux x86-64, `BUILD_ASL_TESTS=ON`,
  `BUILD_MT_LIBS=ON`, `USE_LTO=OFF`: the rebased commit before the
  review changes passed all 43454 tests of `ctest -LE known-failure`.
- Rebased onto PR 75 with all follow-up commits, same configuration:
  `ctest -LE known-failure` ran 44260 tests; 43966 passed and 294
  `hvthreads` were skipped, none failed. The strict known-failure check
  was clean: 1835 listed tests run, 1725 failed as listed, 110 flaky
  passed, no listed test passed and no unlisted test failed.
- The `fixed` area alone (71 tests, 6 of them `mt`, which use 4 threads)
  passed in that build and with `-DWANT_INFNAN`. In a Debug build
  without MT (65 tests) with AddressSanitizer, LeakSanitizer and
  UndefinedBehaviorSanitizer without the alignment check, it failed
  only on `fixedmask.reduced.asl2-pfgh.project1`, where UBSan reports,
  in base code, `vscale - Fortran` on a null pointer in `sphes.c`.
- Removing a fix makes a test fail, for each of: the `n_OPHOL` case
  (`fixedsweep.func_strexpr`), the n of the dense Hessians
  (`fixedcmp.feat_compl.asl2-pfgh.cc`), the direction projection and
  the `hv` reset (the `pfgh` comparisons), the second zeroing of
  `objgrd_adj` (`fixedcmp.drv_objrep_v.*.replace`), the signpow range
  (`fixedmask.unitpower.asl2-fg`) and `Partials` in the masked signpow
  path (`fixedmask.valuesfirst.asl2-fg`).
  No test can see the guarded copy of `Lastx` onto itself:
  AddressSanitizer checks `memcpy` for overlap only between different
  addresses.
- The [regression tests](../../../test/README.md) (label `fixed`) are
  the analytic cases (`fixedmask.*`), an AMPL reduction with q
  eliminated, and masked against unmasked evaluation on six fixtures
  with both readers (`fixedcmp.*`), with variable scaling, `ihd_limit
  0`, helper threads for `hvcomp` and `hvinit`, objective replacement,
  row-wise Jacobians and `ASL_cc_simplify`. `fixedsweep.*` sets masks,
  without evaluating, on every operator model of `test/ops/nl`, so that
  an instruction the walkers do not know stops it. None is a known
  failure.
- Under objective replacement, `hvcompd` and `hvcomps` take and return
  the internal numbering of variables, without the map of the other
  Hessian routines (`obj_adj.c`), and write past `n_var` with no mask;
  also on PR 75. The comparison leaves them out there.
- Native Windows builds were not run on this revision.
