# GH-55 · Fixed variables in ASL2 derivative evaluation

Review · Codex, revised by Claude · 2026-12-16 UTC

[ampl/asl issue 55](https://github.com/ampl/asl/issues/55) · [PR 66](https://github.com/ampl/asl/pull/66) · [Base PR 72](https://github.com/ampl/asl/pull/72) · [Contract, section 2.9](../../../specifications.md#29-fixed-variables-in-asl2-derivative-evaluation)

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
Validation. An independent check of those commits found the binary
fixtures missing from the comparison and no test for the signpow
range; both are added, and the comparison now accepts logical
constraints. Open:

- `whole.nl` and `eliminated.nl` need `gen/ampl_version.txt` entries and
  `models/compare.mod` the documented options; both need AMPL to
  regenerate the pair.
- Update the pull request and reply to the review.

## Delivery and recovery

- Branch `asl2-fixed-variables` of `alglib-project/asl` is the head of
  PR 66: the PR commit, rebased onto PR 72, and the follow-up commits.
- Library: `src/solvers2` (`fixedmask.c`, `fixedmask1.c`,
  `fixedmask.h` and the callers). Tests: `test/fixed`,
  `test/fixedmask.c`, `test/fixedcompare.c`, `test/svc/funcs.h`.

## Validation and review

- Release build, Linux x86-64, `BUILD_ASL_TESTS=ON`,
  `BUILD_MT_LIBS=ON`, `USE_LTO=OFF`: the rebased commit before the
  review changes passed all 43454 tests of `ctest -LE known-failure`.
- With the review changes, same configuration: `ctest -LE known-failure`
  ran 46080 tests; 45756 passed and 324 were skipped (294 `hvthreads`,
  30 `fixedcmp` on fixtures where every call fails), none failed. The
  strict known-failure check was clean: 1836 listed tests run, 1726
  failed as listed, 110 flaky passed, no listed test passed and no
  unlisted test failed.
- The `fixed` area alone (2682 tests, 414 of them `mt`) failed only on
  its 14 listed tests in that build and with `-DWANT_INFNAN`. In a Debug
  build without MT (2268 tests) with AddressSanitizer, LeakSanitizer and
  UndefinedBehaviorSanitizer without the alignment check, it failed on
  the same 14 and on `fixedmask.reduced.asl2-pfgh.project1`, where UBSan
  reports, in base code, `vscale - Fortran` on a null pointer in
  `sphes.c`.
- Removing a fix makes a test fail, for each of: the `n_OPHOL` case,
  the n of the dense Hessians, the direction projection, the `hv`
  reset, the second zeroing of `objgrd_adj` and the signpow range.
  No test can see the guarded copy of `Lastx` onto itself:
  AddressSanitizer checks `memcpy` for overlap only between different
  addresses.
- The [regression tests](../../../test/README.md) compare masked and
  unmasked evaluation on every fixture of the suite that the readers
  accept, text and binary, with both readers (`fixedcmp.*`, label
  `fixed`), with variable scaling, `ihd_limit 0`, explicit workspaces,
  helper threads for `hvcomp` and `hvinit`, objective replacement,
  row-wise Jacobians and `ASL_cc_simplify`, besides the analytic cases
  (`fixedmask.*`) and an AMPL reduction with q eliminated. Their known
  failures in the base (issues 45 and 47) are listed in
  `test/known_failures.txt`; the combinations that issue 46 breaks are
  left out.
- With `ASL_return_read_err`, `fg_read` and `pfgh_read` leak their
  temporary tables when they return an error (LeakSanitizer); the
  comparison therefore leaves out the fixtures that the readers reject.
- Native Windows builds were not run on this revision.
