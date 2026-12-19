# Contributed by Sergei Bochkanov, 2026.
# The fixed-variable mask of solvers2 (setfixedmask, specifications.md
# section 2.9), label "fixed".
#
# fixedmask.<case>.asl2-<reader>[.<variant>] (../fixedmask.c): analytic
# cases on the models of nl/, which reduce to known functions with the
# fixed variables at zero, and on two fixtures of ../nl.
#
# fixedcmp.<fixture>.asl2-<reader>[.<variant>] (../fixedcompare.c): the
# mask against the same library without one on a few fixtures, also
# with ihd_limit 0, helper threads (asl2-mt, label mt), row-wise
# Jacobians, objective replacement and ASL_cc_simplify.
# fixedcmp.whole.asl2-<reader>.reduce compares nl/whole.nl, q masked,
# with nl/eliminated.nl, which AMPL wrote after "fix q := 0"
# (models/compare.mod).
#
# fixedsweep.<set>.asl2-<reader> (../fixedsweep.c): masks set, without
# evaluation, on every operator model of ../ops/nl, and on a string
# argument next to an expression (func_strexpr; issue #47, part 2).
if(NOT BUILD_ASL2_LIB)
  return()
endif()
set(FIXED_NL ${CMAKE_CURRENT_SOURCE_DIR}/nl)
aslTestChecker(fixedmask-asl2 asl2 ../fixedmask.c)
aslTestChecker(fixedcompare-asl2 asl2 ../fixedcompare.c)
aslTestChecker(fixedsweep-asl2 asl2 ../fixedsweep.c)
if(ASL_TEST_MT AND TARGET asl2-mt)
  aslTestChecker(fixedcompare-asl2-mt asl2-mt ../fixedcompare.c)
  if(APPLE AND TARGET OpenMP::OpenMP_C)
    target_link_libraries(fixedcompare-asl2-mt PRIVATE OpenMP::OpenMP_C)
  endif()
endif()

# Analytic cases.
function(aslFixedMaskTest case stub reader)
  set(name fixedmask.${case}.asl2-${reader})
  if(ARGN)
    set(name fixedmask.${case}.asl2-${reader}.${ARGN})
    set(case ${ARGN})
  endif()
  set(fg)
  if(reader STREQUAL "fg")
    set(fg fg)
  endif()
  add_test(NAME ${name} COMMAND fixedmask-asl2 ${stub} ${case} ${fg})
endfunction()
foreach(case groups common signed variable conditional extrema activity
    aliases endpoints fractional rootcommon reduced branchroot negative
    origin nested unitpower valuesfirst)
  aslFixedMaskTest(${case} ${FIXED_NL}/${case} pfgh)
endforeach()
foreach(case groups common signed variable endpoints fractional rootcommon
    reduced branchroot negative origin unitpower valuesfirst)
  aslFixedMaskTest(${case} ${FIXED_NL}/${case} fg)
endforeach()
foreach(mode project project1)
  aslFixedMaskTest(reduced ${FIXED_NL}/reduced pfgh ${mode})
endforeach()
aslFixedMaskTest(hes2err1 ${ASL_TEST_NL_DIR}/hes2err1 pfgh first)
foreach(reader fg pfgh)
  aslFixedMaskTest(evalerr_03_objsqrt_lincons
    ${ASL_TEST_NL_DIR}/evalerr_03_objsqrt_lincons ${reader} sqrt)
endforeach()
aslFixedMaskTest(activity ${FIXED_NL}/activity pfgh badop)
set_tests_properties(fixedmask.activity.asl2-pfgh.badop PROPERTIES
  PASS_REGULAR_EXPRESSION "Unexpected opno -1 in mask_fwd"
  FAIL_REGULAR_EXPRESSION "setfixedmask returned")

# Masks against no mask.
function(aslFixedCmpTest fixture stub reader)
  set(name fixedcmp.${fixture}.asl2-${reader})
  set(prog fixedcompare-asl2)
  if(ARGN)
    set(name ${name}.${ARGN})
    if(ARGN MATCHES "^threads")
      if(NOT TARGET fixedcompare-asl2-mt)
        return()
      endif()
      set(name fixedcmp.${fixture}.asl2-mt-${reader}.${ARGN})
      set(prog fixedcompare-asl2-mt)
    endif()
  endif()
  add_test(NAME ${name} COMMAND ${prog} ${stub} ${reader} ${ARGN})
  if(ARGN MATCHES "^threads")
    set_tests_properties(${name} PROPERTIES LABELS mt PROCESSORS 4)
  endif()
endfunction()
foreach(fixture funnel1 funnelc1 funnelo1 dvgroup1 dvsplit1 dvif1)
  foreach(reader fg pfgh)
    aslFixedCmpTest(${fixture} ${ASL_TEST_NL_DIR}/${fixture} ${reader})
  endforeach()
  aslFixedCmpTest(${fixture} ${ASL_TEST_NL_DIR}/${fixture} pfgh ihd0)
endforeach()
foreach(fixture funnel1 dvgroup1 dvif1)
  foreach(variant threads threads_hvinit)
    aslFixedCmpTest(${fixture} ${ASL_TEST_NL_DIR}/${fixture} pfgh ${variant})
  endforeach()
endforeach()
foreach(reader fg pfgh)
  aslFixedCmpTest(funnel1 ${ASL_TEST_NL_DIR}/funnel1 ${reader} rowwise)
  aslFixedCmpTest(drv_objrep_v
    ${CMAKE_CURRENT_SOURCE_DIR}/../svc/drv/nl/drv_objrep_v ${reader} replace)
  add_test(NAME fixedcmp.whole.asl2-${reader}.reduce
    COMMAND fixedcompare-asl2 ${FIXED_NL}/whole ${reader} ${FIXED_NL}/eliminated)
endforeach()
aslFixedCmpTest(feat_compl
  ${CMAKE_CURRENT_SOURCE_DIR}/../feat/nl/feat_compl pfgh cc)

# Masks set without evaluation.
set(ops_dir ${CMAKE_CURRENT_SOURCE_DIR}/../ops/nl)
file(GLOB files RELATIVE ${ops_dir} ${ops_dir}/*.nl)
set(ops)
foreach(file ${files})
  string(REGEX REPLACE "\\.nl$" "" fixture ${file})
  list(APPEND ops ${fixture})
endforeach()
foreach(reader fg pfgh)
  add_test(NAME fixedsweep.ops.asl2-${reader}
    COMMAND fixedsweep-asl2 ${reader} ${ops_dir} ${ops})
endforeach()
add_test(NAME fixedsweep.func_strexpr.asl2-pfgh
  COMMAND fixedsweep-asl2 pfgh ${CMAKE_CURRENT_SOURCE_DIR}/../feat/func/nl
    func_strexpr)

get_property(fixed_tests DIRECTORY PROPERTY TESTS)
set_property(TEST ${fixed_tests} APPEND PROPERTY LABELS fixed)

aslKnownFailureLabels()
