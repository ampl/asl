# The fixed-variable mask of solvers2 (setfixedmask, specifications.md
# section 2.9), label "fixed".
#
# fixedmask.<case>.asl2-<reader>[.<variant>] (../fixedmask.c): analytic
# cases on the models of nl/, which reduce to known functions with the
# fixed variables at zero, and on two fixtures of ../nl.
#
# fixedcmp.<fixture>.asl2-<reader>[.binary][.<modes>] (../fixedcompare.c):
# every fixture of the suite that the readers accept, text and binary
# (nlb/, variant binary), both readers, with and without masks; the free
# entries of every derivative routine must agree bit for bit (see the
# usage comment of fixedcompare.c for the modes).  On the fixtures of
# ../nl and nl/ also a workspace from ewalloc (e), and with pfgh
# varscale (s), ihd_limit 0 (z) and both (sz), and helper threads in the
# default and in another workspace (t, et; eti also for hvinit: asl2-mt,
# label mt); first derivatives alone (d) on ../feat/func/nl and nlb,
# whose Hessians stop on a string argument (issue #47, part 2) while the
# mask must still compile.  Objective replacement (r), ASL_rowwise_jac
# (w) and ASL_cc_simplify (c) on the fixtures they concern; c only with
# w and pfgh: otherwise the added Jacobian entries have wrong goff, and
# fg evaluates the simplified constraints wrongly (issue #46).
# fixedcmp.whole.asl2-<reader>.reduce compares nl/whole.nl, q masked,
# with nl/eliminated.nl, which AMPL wrote after "fix q := 0"
# (models/compare.mod).

if(NOT BUILD_ASL2_LIB)
  return()
endif()

set(FIXED_NL ${CMAKE_CURRENT_SOURCE_DIR}/nl)
aslTestChecker(fixedmask-asl2 asl2 ../fixedmask.c)
aslTestChecker(fixedcompare-asl2 asl2 ../fixedcompare.c)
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
  add_test(NAME ${name} COMMAND fixedmask-asl2 ${stub} ${case} ${reader})
endfunction()

foreach(case groups common signed variable conditional extrema activity
    aliases endpoints fractional rootcommon reduced branchroot negative
    origin nested unitpower)
  aslFixedMaskTest(${case} ${FIXED_NL}/${case} pfgh)
endforeach()
foreach(case groups common signed variable endpoints fractional rootcommon
    reduced branchroot negative origin unitpower)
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

# Masks against no mask on every fixture.
function(aslFixedCmpTest fixture stub reader)
  set(name fixedcmp.${fixture}.asl2-${reader})
  set(prog fixedcompare-asl2)
  if(stub MATCHES "/nlb/[^/]*$")
    set(name ${name}.binary)
  endif()
  if(ARGN)
    set(name ${name}.${ARGN})
    if(ARGN MATCHES "t")
      if(NOT TARGET fixedcompare-asl2-mt)
        return()
      endif()
      set(name fixedcmp.${fixture}.asl2-mt-${reader}.${ARGN})
      set(prog fixedcompare-asl2-mt)
    endif()
  endif()
  add_test(NAME ${name} COMMAND ${prog} ${stub} ${reader} ${ARGN})
  set_tests_properties(${name} PROPERTIES SKIP_RETURN_CODE 4)
  if(ARGN MATCHES "t")
    set_tests_properties(${name} PROPERTIES LABELS mt PROCESSORS 4)
  endif()
endfunction()

set(FIXED_DIRS ${ASL_TEST_NL_DIR} ${FIXED_NL})
set(FIXED_ALL_DIRS ${FIXED_DIRS}
  ${CMAKE_CURRENT_SOURCE_DIR}/../ops/nl
  ${CMAKE_CURRENT_SOURCE_DIR}/../feat/nl
  ${CMAKE_CURRENT_SOURCE_DIR}/../feat/func/nl
  ${CMAKE_CURRENT_SOURCE_DIR}/../svc/nl
  ${CMAKE_CURRENT_SOURCE_DIR}/../svc/drv/nl
  ${CMAKE_CURRENT_SOURCE_DIR}/../read/nl
  ${CMAKE_CURRENT_SOURCE_DIR}/../ops/nlb
  ${CMAKE_CURRENT_SOURCE_DIR}/../feat/nlb
  ${CMAKE_CURRENT_SOURCE_DIR}/../feat/func/nlb
  ${CMAKE_CURRENT_SOURCE_DIR}/../svc/nlb)
# Fixtures that the readers reject by design: no mask can be set.
set(FIXED_REJECTED dvmiss1 dvmiss2 linvar_range owner_objective
  owner_second_constraint owner_single_constraint func_missing)
foreach(dir ${FIXED_ALL_DIRS})
  file(GLOB files RELATIVE ${dir} ${dir}/*.nl)
  foreach(file ${files})
    string(REGEX REPLACE "\\.nl$" "" fixture ${file})
    if(fixture IN_LIST FIXED_REJECTED)
      continue()
    endif()
    foreach(reader fg pfgh)
      aslFixedCmpTest(${fixture} ${dir}/${fixture} ${reader})
    endforeach()
    if(dir IN_LIST FIXED_DIRS)
      aslFixedCmpTest(${fixture} ${dir}/${fixture} fg e)
      foreach(modes s z sz e t et eti)
        aslFixedCmpTest(${fixture} ${dir}/${fixture} pfgh ${modes})
      endforeach()
    endif()
    if(dir MATCHES "/func/nlb?$")
      aslFixedCmpTest(${fixture} ${dir}/${fixture} pfgh d)
    endif()
  endforeach()
endforeach()
foreach(reader fg pfgh)
  aslFixedCmpTest(funnel1 ${ASL_TEST_NL_DIR}/funnel1 ${reader} w)
  aslFixedCmpTest(drv_objrep_v
    ${CMAKE_CURRENT_SOURCE_DIR}/../svc/drv/nl/drv_objrep_v ${reader} r)
  aslFixedCmpTest(feat_objrep
    ${CMAKE_CURRENT_SOURCE_DIR}/../feat/nl/feat_objrep ${reader} r)
  set(name fixedcmp.whole.asl2-${reader}.reduce)
  add_test(NAME ${name} COMMAND fixedcompare-asl2 ${FIXED_NL}/whole
    ${reader} reduce ${FIXED_NL}/eliminated)
endforeach()
foreach(modes cw csw)
  aslFixedCmpTest(feat_compl
    ${CMAKE_CURRENT_SOURCE_DIR}/../feat/nl/feat_compl pfgh ${modes})
endforeach()

get_property(fixed_tests DIRECTORY PROPERTY TESTS)
set_property(TEST ${fixed_tests} APPEND PROPERTY LABELS fixed)

aslKnownFailureLabels()
