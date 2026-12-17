# One fixture per NL operator (models/, written by gen/gen_fixtures.py
# from its tables; nl/ text, nlb/ binary, nl/*.exp values from AMPL).
# Each gets the checks of the ordinary fixtures and the comparison of
# function values with AMPL's, the fg_write round trips
# (aslRoundTripTests) and sph2check (aslSph2Tests).

set(ASL_TEST_NL_DIR ${CMAKE_CURRENT_SOURCE_DIR}/nl)
set(ASL_TEST_NLB_DIR ${CMAKE_CURRENT_SOURCE_DIR}/nlb)

file(GLOB OPS_FIXTURES RELATIVE ${ASL_TEST_NL_DIR} ${ASL_TEST_NL_DIR}/*.nl)
foreach(file ${OPS_FIXTURES})
  string(REGEX REPLACE "\\.nl$" "" fixture ${file})
  aslStandardTests(${fixture})
  aslValueTests(${fixture})
  aslRoundTripTests(${fixture})
  aslSph2Tests(${fixture})
endforeach()

get_property(ops_tests DIRECTORY PROPERTY TESTS)
set_property(TEST ${ops_tests} APPEND PROPERTY LABELS ops)

# min and max in a Hessian funnel (op_min2_fun*, op_max2_fun*) made the
# Hessian routines of solvers2 loop: a time limit, so that a regression
# cannot hang the suite.
foreach(t ${ops_tests})
  if(t MATCHES "\\.op_m(in|ax)2_fun")
    set_tests_properties(${t} PROPERTIES TIMEOUT 10)
  endif()
endforeach()

aslKnownFailureLabels()
