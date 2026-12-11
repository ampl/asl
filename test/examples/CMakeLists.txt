# The example programs of src/examples as tests, for both libraries: the
# comparisons of src/examples/makefile.u (target test1) with the expected
# outputs kept there.  They reach f_read, qp_read with nqpcheck, fg_write,
# write_sol, read_sol, getstub and the keyword routines, which the
# numerical checkers do not call.
#
# The programs are built here (not through BUILD_ASL_EXAMPLES) so that the
# tests need neither f2c nor the PORT library.

set(EX_SRC ${CMAKE_CURRENT_SOURCE_DIR}/../../src/examples)
set(EX_OUT ${CMAKE_CURRENT_BINARY_DIR}/run)
set(RUN_COMPARE ${CMAKE_CURRENT_SOURCE_DIR}/../run_compare.cmake)

function(aslTestExample lib name)
  set(target ex-${name}-${lib})
  add_executable(${target} ${EX_SRC}/${name}.c
    ${CMAKE_CURRENT_SOURCE_DIR}/../../src/solvers/funcadd0.c)
  target_link_libraries(${target} PRIVATE ${lib})
  if(UNIX)
    target_link_libraries(${target} PRIVATE m dl)
  endif()
  if(LINUX AND name STREQUAL "et")
    target_link_libraries(${target} PRIVATE rt)
  endif()
  addToASLFolder(tests ${target})
endfunction()

# aslExampleTest(<lib> <test> <program> <got> <expected> ARGS .. DATA ..
#   [PRE <program> <args>..] [ATOL x] [RTOL x] [LABELS ..])
function(aslExampleTest lib test prog got expected)
  cmake_parse_arguments(T "" "ATOL;RTOL" "ARGS;DATA;PRE;RENAME;MKDIR;LABELS" ${ARGN})
  foreach(tol ATOL RTOL)
    if(NOT T_${tol})
      set(T_${tol} 0)
    endif()
  endforeach()
  set(data)
  foreach(f ${T_DATA})
    list(APPEND data ${EX_SRC}/${f})
  endforeach()
  set(pre)
  if(T_PRE)
    list(GET T_PRE 0 preprog)
    list(REMOVE_AT T_PRE 0)
    string(REPLACE ";" "|" preargs "${T_PRE}")
    set(pre "-DPRE=$<TARGET_FILE:ex-${preprog}-${lib}>|${preargs}")
  endif()
  set(name example.${test}.${lib})
  add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
    -DPROG=$<TARGET_FILE:ex-${prog}-${lib}> "-DARGS=${T_ARGS}"
    -DDIR=${EX_OUT}/${test}.${lib} "-DDATA=${data}" ${pre}
    "-DRENAME=${T_RENAME}" "-DMKDIR=${T_MKDIR}"
    -DGOT=${got} -DEXPECTED=${EX_SRC}/${expected}
    -DCMP=$<TARGET_FILE:cmpnum> -DATOL=${T_ATOL} -DRTOL=${T_RTOL}
    -P ${RUN_COMPARE})
  set_tests_properties(${name} PROPERTIES LABELS "examples;${T_LABELS}")
endfunction()

set(EX_TEST ${CMAKE_CURRENT_SOURCE_DIR}/..)
set(EX_EXP ${CMAKE_CURRENT_SOURCE_DIR}/expected)

# aslGjhTest(<lib> <test> <expected file> <nl file> [gjh options..])
function(aslGjhTest lib test expected nl)
  get_filename_component(stub ${nl} NAME_WE)
  set(name example.gjh-${test}.${lib})
  add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
    -DPROG=$<TARGET_FILE:ex-gjh-${lib}> "-DARGS=${stub};${ARGN}"
    -DDIR=${EX_OUT}/gjh-${test}.${lib} -DDATA=${nl} -DGOT=${stub}.gjh
    -DEXPECTED=${EX_EXP}/${expected} -DCMP=$<TARGET_FILE:cmpnum>
    -DATOL=1e-12 -DRTOL=1e-12 -P ${RUN_COMPARE})
  set_tests_properties(${name} PROPERTIES LABELS examples)
endfunction()

set(DIET diet.nl diet.row diet.col)
foreach(lib asl asl2)
  if(NOT TARGET ${lib})
    continue()
  endif()
  foreach(prog lin1 lin2 lin3 linrc dualconv qtest nlcopy et gjh evalchk)
    aslTestExample(${lib} ${prog})
  endforeach()

  # Linear problems through f_read: row-wise, column-wise (A_vals), with
  # Fortran subscripts, and with names from diet.row and diet.col.
  aslExampleTest(${lib} lin1-diet lin1 stdout lin1diet.out ARGS diet DATA ${DIET})
  aslExampleTest(${lib} lin2-diet lin2 stdout lin2diet.out ARGS diet DATA ${DIET})
  aslExampleTest(${lib} lin3-diet lin3 stdout lin3diet.out ARGS diet DATA ${DIET})
  aslExampleTest(${lib} linrc-diet linrc stdout linrcdie.out ARGS diet DATA ${DIET})

  # The dual of a linear program written as an .nl file (f_read, getstub),
  # and a solution of the dual turned into one of the primal (read_sol,
  # write_sol).
  aslExampleTest(${lib} dualconv-nl dualconv foo.nl dietd.nl
    ARGS diet foo DATA ${DIET})
  aslExampleTest(${lib} dualconv-sol dualconv foo.sol dietu.sol
    ARGS -u dietd foo DATA ${DIET} dietd.nl dietd.sol
    PRE dualconv diet foo RENAME foo.duw=dietd.duw)

  # The quadratic form of an objective (qp_read, nqpcheck).
  aslExampleTest(${lib} qtest-ch3 qtest stdout ch3qtest.out ARGS ch3 DATA ch3.nl)

  # An .nl file read and written again (fg_wread, fg_write).
  aslExampleTest(${lib} nlcopy-hs100 nlcopy t/hs100.nl hs100.nl
    ARGS -g hs100 t/hs100 DATA hs100.nl MKDIR t)

  # The evaluation tester on its script: every reader the library has,
  # values, gradients, Hessians, Hessian-vector products.  One gradient
  # component that is 0 up to rounding needs a tolerance.
  aslExampleTest(${lib} et et stdout et.out1 ARGS -ft et.in ATOL 1e-12
    DATA et.in ch3.nl hs100.nl ${DIET})

  # gjh writes the gradient, Jacobian and Lagrangian Hessian at the start
  # point as AMPL parameters (getstops, fg/pfgh evaluation, sphes), dense
  # and with the sparse sets; evalchk marks what cannot be evaluated
  # there with the suffix .numerr (xknowne, conival, objval, suf_iput,
  # write_sol): an objective (skipall1), a shared defined variable
  # (sphserr1).  Expected outputs in expected/: the same for both
  # libraries; the gradient of hs100 was checked by hand.
  aslGjhTest(${lib} hs100 hs100.gjh ${EX_SRC}/hs100.nl)
  aslGjhTest(${lib} hs100-sparse hs100.sparse.gjh ${EX_SRC}/hs100.nl sparse)
  aslGjhTest(${lib} op_pow op_pow.gjh ${EX_TEST}/ops/nl/op_pow.nl)
  foreach(fixture skipall1 sphserr1)
    add_test(NAME example.evalchk-${fixture}.${lib} COMMAND ${CMAKE_COMMAND}
      -DPROG=$<TARGET_FILE:ex-evalchk-${lib}> "-DARGS=${fixture};-AMPL"
      -DDIR=${EX_OUT}/evalchk-${fixture}.${lib}
      -DDATA=${EX_TEST}/nl/${fixture}.nl -DGOT=${fixture}.sol
      -DEXPECTED=${EX_EXP}/${fixture}.evalchk.sol
      -DCMP=$<TARGET_FILE:cmpnum> -P ${RUN_COMPARE})
    set_tests_properties(example.evalchk-${fixture}.${lib} PROPERTIES
      LABELS examples)
  endforeach()
endforeach()

aslKnownFailureLabels()
