# GH-55 · Fixed variables in ASL2 derivative evaluation

Review · Codex · 2026-12-15 UTC

[ampl/asl issue 55](https://github.com/ampl/asl/issues/55) · [Base PR 65](https://github.com/ampl/asl/pull/65) · [Contract, section 2.9](../../../specifications.md#29-fixed-variables-in-asl2-derivative-evaluation)

## Goal and scope

Let ASL2 callers differentiate with selected coordinates held constant
without changing bounds, reloading a model or changing symbolic sparsity.
At q = 0 with q fixed, the derivatives in x of `sqrt(q)*x` and
`(q^0.7 + x)^2` should be usable. The singular second derivative of
`q^1.852` should leave the free Hessian block usable. Preserve ordinary
ASL behavior for free variables and errors in function values.

Support first derivatives in fg and pfgh and second derivatives in
pfgh. The caller supplies zero directions on fixed coordinates for
Hessian-vector products. ASL1, dynamic branch activity, general
overflow and external function errors are outside the scope.

## Decisions

- Copy the mask into the evaluation workspace. Compile dependencies on
  the first nonempty mask and replay them on a change of fixed set.
  Retain the compiled program and last activity array across clears.
- Propagate dependencies structurally. Include both conditional branches
  and all candidates of extrema. A numerical zero alone never establishes
  independence. Handle mixed operands of powers and atan2 separately.
- Invalidate point-dependent caches and deferred errors on a change
  of fixed set, including at an unchanged point. Equivalent assignments
  and output policy changes preserve cached numerical results.
- With flags 0 the caller ignores fixed entries. With `ASL_fixed_zero`
  write positive zeros to those positions in the caller's output.
  Keep internal derivative caches, groups, funnels and sparsity intact.

## Validation and review

Based on `task-053/hessian-fixes` at `97d9cd8`. Review the public API,
reader-specific activity walkers and tests together. The existing
internal worker, sparse-product buffer and objective-replacement
limitations are documented in section 2.9.

- On Linux x86-64 with `BUILD_ASL_TESTS=ON` and `USE_LTO=OFF`,
  `ctest -R '^fixedmask[.]'` passed all 42 cases in Release,
  `WANT_INFNAN` and AddressSanitizer builds. Leak detection was disabled
  under tracing. All 42 also passed with the Release MT library and
  internal product workers disabled.
- The [regression tests](../../../test/README.md) include an independent
  AMPL reduction with q eliminated, deterministic masks, same-point mask
  changes, shared expressions, groups, funnels and an active singularity.
  They run from checked-in NL files without an AMPL installation.
- A local comparison on 100 additional models per reader matched
  unmasked results on the base revision bit for bit. Complementary
  masks preserved the free entries exactly in both output modes.
- The full regression suite and native Windows builds were not run
  on this revision. The pfgh walk still encounters an unsupported
  string-literal instruction on some imported-function models
  ([issue 47, part 2](https://github.com/ampl/asl/issues/47)).
