# Model features (models/, nl/ text, nlb/ binary, nl/*.exp values from
# AMPL): every kind of constraint and bound, integer variables in each
# class of the variable ordering, several objectives with constants and
# both senses, network nodes and arcs, complementarity conditions, a
# linear program, quadratic functions.  Each gets the checks of the
# ordinary fixtures, the comparison of function values with AMPL's and the
# fg_write round trips, with the text of the copy (aslRoundTripTests).

set(ASL_TEST_NL_DIR ${CMAKE_CURRENT_SOURCE_DIR}/nl)
set(ASL_TEST_NLB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/nlb)

file(GLOB FEAT_FIXTURES RELATIVE ${ASL_TEST_NL_DIR} ${ASL_TEST_NL_DIR}/*.nl)
set(ASL_RTRIP_TEXT ON)
foreach(file ${FEAT_FIXTURES})
  string(REGEX REPLACE "\\.nl$" "" fixture ${file})
  aslStandardTests(${fixture})
  aslRoundTripTests(${fixture})
  if(NOT fixture STREQUAL "feat_compl")
    aslValueTests(${fixture})
    # Read without X0, sphes as the first evaluation call, then the
    # values (valcheck mode h; feat_manylin: linear variables after the
    # nonlinear ones, beyond the part of Lastx that a new x fills).
    foreach(lib asl asl2)
      if(TARGET valcheck-${lib})
        add_test(NAME value.${fixture}.${lib}-pfgh.h
          COMMAND valcheck-${lib} ${ASL_TEST_NL_DIR}/${fixture} pfgh h
          ${ASL_TEST_NL_DIR}/${fixture}.exp)
      endif()
    endforeach()
  endif()
endforeach()

# Complementarity.  AMPL writes the constant of a complementarity
# constraint into its body: for a nonlinear row inside the expression, for
# a linear row as the row's nonlinear part ("C4" is "n-1" for
# "x + y + z + u >= 1").  AMPL's own ".body" (feat_compl.exp) leaves the
# constant out in both cases.  The readers by default move the constant of
# a linear row to the row's bounds (feat_compl.default.exp: row 4 as AMPL
# shows it, row 0 with its constant); with ASL_no_linear_cc_rhs_adjust
# (mode c) every body is the one in the file (feat_compl.noadjust.exp).
# The two files were derived by hand from feat_compl.exp and the .nl file.
set(compl ${ASL_TEST_NL_DIR}/feat_compl)
# Read with ASL_cc_simplify, mpec_adjust adds slack variables after
# c_vars and o_vars; with ihd_limit 0 the products go through hvp0comp,
# which must write those elements of hv too (hvthreads argument c).
if(TARGET hvthreads-asl2-mt)
  add_test(NAME hvthreads.feat_compl.asl2-mt-pfgh-cc-ihd0
    COMMAND hvthreads-asl2-mt ${compl} 4 0 c)
  set_tests_properties(hvthreads.feat_compl.asl2-mt-pfgh-cc-ihd0 PROPERTIES
    LABELS mt PROCESSORS 4)
endif()
foreach(config ${ASL_TEST_CONFIGS})
  string(REPLACE ":" ";" parts ${config})
  list(GET parts 0 lib)
  list(GET parts 1 reader)
  add_test(NAME value.feat_compl.${lib}-${reader}.d COMMAND valcheck-${lib}
    ${compl} ${reader} d ${compl}.default.exp)
  add_test(NAME value.feat_compl.${lib}-${reader}.c COMMAND valcheck-${lib}
    ${compl} ${reader} c ${compl}.noadjust.exp)
  add_test(NAME value.feat_compl.${lib}-${reader}.binary
    COMMAND valcheck-${lib} ${ASL_TEST_NLB_DIR}/feat_compl ${reader} d
    ${compl}.default.exp)
endforeach()

# The linear program also through f_read, text and binary.
foreach(lib asl asl2)
  if(TARGET valcheck-${lib})
    add_test(NAME value.feat_lp.${lib}-f.d COMMAND valcheck-${lib}
      ${ASL_TEST_NL_DIR}/feat_lp f)
    add_test(NAME value.feat_lp.${lib}-f.binary COMMAND valcheck-${lib}
      ${ASL_TEST_NLB_DIR}/feat_lp f d ${ASL_TEST_NL_DIR}/feat_lp.exp)
  endif()
endforeach()

get_property(feat_tests DIRECTORY PROPERTY TESTS)
set_property(TEST ${feat_tests} APPEND PROPERTY LABELS feat)

aslKnownFailureLabels()
