# Numerical regression tests: every reader of both libraries must give
# derivatives consistent with finite differences and values that agree
# with the other readers, on small .nl fixtures (see README.md).

set(ASL_TEST_NL_DIR ${CMAKE_CURRENT_SOURCE_DIR}/nl)
set(ASL_TEST_OUT_DIR ${CMAKE_CURRENT_BINARY_DIR}/out)
file(MAKE_DIRECTORY ${ASL_TEST_OUT_DIR})

# Checker executables and the readers each library provides.
set(ASL_TEST_CONFIGS)
# nodialog.c: on Windows, a crash or abort ends the program without a
# dialog box waiting for a click (see the file).
set(ASL_TEST_NODIALOG ${CMAKE_CURRENT_SOURCE_DIR}/nodialog.c)
function(aslTestChecker name lib source)
  add_executable(${name} ${source} ${ASL_TEST_NODIALOG})
  target_link_libraries(${name} PRIVATE ${lib})
  target_compile_definitions(${name} PRIVATE ${ARGN})
  if(UNIX)
    target_link_libraries(${name} PRIVATE m dl)
  endif()
  addToASLFolder(tests ${name})
endfunction()

if(BUILD_ASL_LIB)
  aslTestChecker(derivcheck-asl asl derivcheck.c)
  aslTestChecker(hvseq-asl asl hvseq.c)
  aslTestChecker(degcheck-asl asl degcheck.c DEGCHECK_FG)
  aslTestChecker(sphcheck-asl asl sphcheck.c)
  aslTestChecker(hesmatrix-asl asl hesmatrix.c)
  aslTestChecker(sph2check-asl asl ops/sph2check.c)
  aslTestChecker(evalagain-asl asl evalagain.c)
  # pfg_read is left out: the solvers library does not install evaluation
  # routines for ASL_read_pfg ("objval called before fg_read").
  list(APPEND ASL_TEST_CONFIGS asl:fg asl:fgh asl:pfgh)
endif()
if(BUILD_ASL2_LIB)
  aslTestChecker(derivcheck-asl2 asl2 derivcheck.c DERIVCHECK_ASL2)
  aslTestChecker(hvseq-asl2 asl2 hvseq.c)
  aslTestChecker(degcheck-asl2 asl2 degcheck.c)
  aslTestChecker(sphcheck-asl2 asl2 sphcheck.c)
  aslTestChecker(hesmatrix-asl2 asl2 hesmatrix.c)
  aslTestChecker(sph2check-asl2 asl2 ops/sph2check.c)
  aslTestChecker(evalagain-asl2 asl2 evalagain.c EVALAGAIN_ASL2)
  aslTestChecker(fixedmask-asl2 asl2 fixedmask.c)
  aslTestChecker(fixedcompare-asl2 asl2 fixedcompare.c)
  list(APPEND ASL_TEST_CONFIGS asl2:fg asl2:pfgh)
endif()

# The multithreaded libraries (BUILD_MT_LIBS): derivcheck at one point and
# hvseq in its default mode for every fixture, compared with the dumps of
# the other libraries (test names with "<lib>-mt-<reader>", label mt).
# The rest of the suite would repeat the same code.
option(ASL_TEST_MT
  "Run a subset of the tests with asl-mt and asl2-mt when they are built" ON)
set(ASL_TEST_MT_CONFIGS)
if(ASL_TEST_MT AND TARGET asl-mt AND BUILD_ASL_LIB)
  aslTestChecker(derivcheck-asl-mt asl-mt derivcheck.c)
  aslTestChecker(hvseq-asl-mt asl-mt hvseq.c)
  list(APPEND ASL_TEST_MT_CONFIGS asl-mt:fg asl-mt:fgh asl-mt:pfgh)
endif()
if(ASL_TEST_MT AND TARGET asl2-mt AND BUILD_ASL2_LIB)
  aslTestChecker(derivcheck-asl2-mt asl2-mt derivcheck.c DERIVCHECK_ASL2)
  aslTestChecker(hvseq-asl2-mt asl2-mt hvseq.c)
  aslTestChecker(hvthreads-asl2-mt asl2-mt hvthreads.c)
  list(APPEND ASL_TEST_MT_CONFIGS asl2-mt:fg asl2-mt:pfgh)
endif()
# On macOS without USE_OPENMP_MACOS the -mt libraries get only OpenMP's
# include directory and are compiled without OpenMP; a program linked
# with them needs the OpenMP runtime library itself, but not OpenMP's
# compile flags: compiled with them, hvthreads would expect helper
# threads that the library does not have.  With USE_OPENMP_MACOS the
# libraries pass OpenMP on to the programs, as on other systems.
if(ASL_TEST_MT_CONFIGS AND APPLE AND NOT USE_OPENMP_MACOS
    AND (OpenMP_C_LIBRARIES OR OpenMP_libomp_LIBRARY))
  if(OpenMP_C_LIBRARIES)
    set(ASL_TEST_OMP_RUNTIME ${OpenMP_C_LIBRARIES})
  else()
    set(ASL_TEST_OMP_RUNTIME ${OpenMP_libomp_LIBRARY})
  endif()
  foreach(t derivcheck-asl-mt hvseq-asl-mt derivcheck-asl2-mt hvseq-asl2-mt
      hvthreads-asl2-mt)
    if(TARGET ${t})
      target_link_libraries(${t} PRIVATE ${ASL_TEST_OMP_RUNTIME})
    endif()
  endforeach()
endif()

# Text comparison with a tolerance for numbers, used by the tests that
# compare a program's output with an expected file.
add_executable(cmpnum cmpnum.c nodialog.c)
if(UNIX)
  target_link_libraries(cmpnum PRIVATE m)
endif()
addToASLFolder(tests cmpnum)

# Text comparison of a .nl file with its copy written by fg_write, up to
# the order of the segments (the rtrip tests).
add_executable(nltextcmp nltextcmp.c nodialog.c)
addToASLFolder(tests nltextcmp)

# Tests of known library defects get the label known-failure, so that
# "ctest -LE known-failure" runs the others (see README.md, "Known
# failures"):
# - known_failures.txt names each test whose failure is deterministic,
#   one name per line ("#" starts a comment), written by
#   gen/known_failures.py from a ctest log; check_known_failures.cmake
#   reports a listed test that passed;
# - known_failures_flaky.txt holds regular expressions for tests whose
#   outcome depends on memory contents or the platform; they are labelled
#   but may pass.
# A variable per listed name makes the lookup O(1) per test.
file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/known_failures.txt _asl_kf_lines
  REGEX "^[^#]")
set(ASL_KNOWN_FAILURES)
foreach(l IN LISTS _asl_kf_lines)
  # Strip a trailing comment and blanks; a pattern that can match an
  # empty string is an error before CMake 4.
  string(REGEX REPLACE "#.*$" "" l "${l}")
  string(STRIP "${l}" l)
  if(l)
    set(_asl_kf_${l} 1)
    list(APPEND ASL_KNOWN_FAILURES ${l})
  endif()
endforeach()
file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/known_failures_flaky.txt
  ASL_KNOWN_FLAKY REGEX "^[^#]")

# Called at the end of each directory that adds tests, since
# set_property(TEST) reaches only the tests of the current directory.
# Labels the known failures, and makes a sanitizer report fail every test:
# FAIL_REGULAR_EXPRESSION is checked besides the exit status, which a
# sanitizer that does not abort (UBSan by default) leaves at 0, and in
# place of it for the tests that pass by a regular expression.
# The DIRECTORY property TESTS needs CMake 3.12.
if(CMAKE_VERSION VERSION_LESS 3.12)
  message(WARNING "CMake ${CMAKE_VERSION}: the known failures get no "
    "label (CMake 3.12 is needed), so they fail the plain test run")
endif()
function(aslKnownFailureLabels)
  if(CMAKE_VERSION VERSION_LESS 3.12)
    return()
  endif()
  get_property(tests DIRECTORY PROPERTY TESTS)
  set(failing_fixtures)
  foreach(t IN LISTS tests)
    # a test of a multithreaded library shares the entry of its library
    string(REGEX REPLACE "\\.(asl2?)-mt-" ".\\1-" key "${t}")
    set(known ${_asl_kf_${t}} ${_asl_kf_${key}})
    if(NOT known)
      foreach(re IN LISTS ASL_KNOWN_FLAKY)
        if(key MATCHES "${re}")
          set(known 1)
          break()
        endif()
      endforeach()
    endif()
    if(known)
      set_property(TEST ${t} APPEND PROPERTY LABELS known-failure)
    endif()
    if(_asl_kf_${t} OR _asl_kf_${key})
      get_property(fs TEST ${t} PROPERTY FIXTURES_SETUP)
      list(APPEND failing_fixtures ${fs})
    endif()
    # CTest inverts the result of a fail regex when WILL_FAIL is set.
    # flags.declared uses WILL_FAIL and only runs cmake -E echo.
    get_property(will_fail TEST ${t} PROPERTY WILL_FAIL)
    if(NOT will_fail)
      set_property(TEST ${t} APPEND PROPERTY FAIL_REGULAR_EXPRESSION
        "ERROR: AddressSanitizer" "runtime error:" "ERROR: LeakSanitizer"
        "WARNING: MemorySanitizer" "ERROR: MemorySanitizer")
    endif()
  endforeach()
  # A test that needs a fixture whose setup test is listed cannot run
  # (CTest reports it "Not Run"), and "ctest -LE known-failure" would
  # run the listed setup test for it: it gets the label too.
  if(failing_fixtures)
    foreach(t IN LISTS tests)
      get_property(req TEST ${t} PROPERTY FIXTURES_REQUIRED)
      foreach(f IN LISTS req)
        if(f IN_LIST failing_fixtures)
          set_property(TEST ${t} APPEND PROPERTY LABELS known-failure)
          break()
        endif()
      endforeach()
    endforeach()
  endif()
endfunction()

# After all directories: a listed name or a pattern that matches no test
# is stale (or belongs to a configuration not built here).
function(aslKnownFailureStale)
  if(CMAKE_VERSION VERSION_LESS 3.12)	# DIRECTORY property TESTS
    return()
  endif()
  set(dirs ${CMAKE_CURRENT_SOURCE_DIR})
  set(all)
  while(dirs)
    list(GET dirs 0 d)
    list(REMOVE_AT dirs 0)
    get_property(tests DIRECTORY ${d} PROPERTY TESTS)
    get_property(sub DIRECTORY ${d} PROPERTY SUBDIRECTORIES)
    list(APPEND all ${tests})
    list(APPEND dirs ${sub})
  endwhile()
  foreach(t IN LISTS all)
    set(_test_${t} 1)
  endforeach()
  set(stale)
  foreach(n IN LISTS ASL_KNOWN_FAILURES)
    if(NOT _test_${n})
      list(APPEND stale "${n}")
    endif()
  endforeach()
  foreach(re IN LISTS ASL_KNOWN_FLAKY)
    set(hit)
    foreach(t IN LISTS all)
      if(t MATCHES "${re}")
        set(hit 1)
        break()
      endif()
    endforeach()
    if(NOT hit)
      list(APPEND stale "${re}")
    endif()
  endforeach()
  list(LENGTH stale nstale)
  if(nstale)
    set(show)
    set(k 0)
    foreach(n IN LISTS stale)
      if(k LESS 20)
        string(APPEND show "\n  ${n}")
      endif()
      math(EXPR k "${k} + 1")
    endforeach()
    message(WARNING "${nstale} entries of known_failures.txt or "
      "known_failures_flaky.txt match no test (the first 20):${show}")
  endif()
endfunction()

add_subdirectory(examples)

# The reader whose derivcheck dump at a point is the Hessian reference of
# the other readers with Hessians ("<lib>-<reader>" in outvar, empty if
# none): the first of solvers2 pfgh, solvers pfgh, solvers fgh whose test
# there is not a known failure.  A failing reference would make the tests
# that need it fail too ("Not Run"); its own outcome does not depend on
# the choice, since it gets no Hessian reference itself.
function(aslHesRef fixture point outvar)
  set(href)
  foreach(config asl2:pfgh asl:pfgh asl:fgh)
    string(REPLACE ":" "-" c ${config})
    if(NOT href AND config IN_LIST ASL_TEST_CONFIGS
        AND NOT DEFINED _asl_kf_deriv.${fixture}.${c}.${point})
      set(href ${c})
    endif()
  endforeach()
  set(${outvar} ${href} PARENT_SCOPE)
endfunction()

# One test per fixture, reader and point.  The first configuration writes
# the reference values the others are compared with; the one aslHesRef
# chooses writes the Hessian the other readers with Hessians are compared
# with.  A fixture with a "<fixture>.err" file is also evaluated exactly
# at its start point ("0e"), where the routines listed there must report
# an error.
function(aslDerivTests fixture)
  set(points 0v 1v 1g)
  if(EXISTS ${ASL_TEST_NL_DIR}/${fixture}.err)
    list(APPEND points 0e)
  endif()
  foreach(point ${points})
    string(SUBSTRING ${point} 0 1 seed)
    string(SUBSTRING ${point} 1 1 order)
    set(refname)
    aslHesRef(${fixture} ${point} hesref)
    set(hrefname href.${fixture}.${point})
    set(hreffile ${ASL_TEST_OUT_DIR}/${fixture}.${hesref}.${point})
    foreach(config ${ASL_TEST_CONFIGS})
      string(REPLACE ":" ";" parts ${config})
      list(GET parts 0 lib)
      list(GET parts 1 reader)
      set(name deriv.${fixture}.${lib}-${reader}.${point})
      set(dumpfile ${ASL_TEST_OUT_DIR}/${fixture}.${lib}-${reader}.${point})
      if(NOT refname)
        add_test(NAME ${name} COMMAND derivcheck-${lib}
          ${ASL_TEST_NL_DIR}/${fixture} ${reader} ${seed} ${order} ${dumpfile})
        set(refname ref.${fixture}.${point})
        set(reffile ${dumpfile})
        set_tests_properties(${name} PROPERTIES FIXTURES_SETUP ${refname})
      elseif(NOT reader MATCHES "^p?fgh$" OR NOT hesref OR
          "${lib}-${reader}" STREQUAL hesref)
        add_test(NAME ${name} COMMAND derivcheck-${lib}
          ${ASL_TEST_NL_DIR}/${fixture} ${reader} ${seed} ${order}
          ${dumpfile} ${reffile})
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED ${refname})
      else()
        add_test(NAME ${name} COMMAND derivcheck-${lib}
          ${ASL_TEST_NL_DIR}/${fixture} ${reader} ${seed} ${order}
          ${dumpfile} ${reffile} ${hreffile})
        set_tests_properties(${name} PROPERTIES
          FIXTURES_REQUIRED "${refname};${hrefname}")
      endif()
      if("${lib}-${reader}" STREQUAL "${hesref}")
        set_tests_properties(${name} PROPERTIES FIXTURES_SETUP ${hrefname})
      endif()
    endforeach()
    if(point STREQUAL "1v")
      aslDerivMtTests(${fixture} ${point} ${reffile} ${refname})
    endif()
  endforeach()
endfunction()

# derivcheck with the multithreaded libraries at one point, against the
# reference dumps of aslDerivTests.
function(aslDerivMtTests fixture point reffile refname)
  string(SUBSTRING ${point} 0 1 seed)
  string(SUBSTRING ${point} 1 1 order)
  foreach(config ${ASL_TEST_MT_CONFIGS})
    string(REPLACE ":" ";" parts ${config})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    set(name deriv.${fixture}.${lib}-${reader}.${point})
    set(args ${ASL_TEST_NL_DIR}/${fixture} ${reader} ${seed} ${order}
      ${ASL_TEST_OUT_DIR}/${fixture}.${lib}-${reader}.${point} ${reffile})
    set(fixtures ${refname})
    aslHesRef(${fixture} ${point} hesref)
    if(reader MATCHES "^p?fgh$" AND hesref)
      list(APPEND args ${ASL_TEST_OUT_DIR}/${fixture}.${hesref}.${point})
      list(APPEND fixtures href.${fixture}.${point})
    endif()
    add_test(NAME ${name} COMMAND derivcheck-${lib} ${args})
    set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED "${fixtures}"
      LABELS mt)
  endforeach()
endfunction()

# One Hessian-vector product at each point of a sequence (pfgh_read): a
# product computed with the Hessian of an earlier point is a mismatch.
# Modes: see hvseq.c; all of them for both libraries.  Modes q Q r R y Y i I
# (first calls, no pass that finds the points with evaluation errors) are
# not run for fixtures named skip*, which have such points.  A fixture with
# several objectives also gets, for each objective k > 0 as the one in the
# Lagrangian, the default mode and modes w and W.
function(aslHvSeqTests fixture)
  file(STRINGS ${ASL_TEST_NL_DIR}/${fixture}.nl head LIMIT_COUNT 2)
  set(nobj 0)
  # file(STRINGS) joins the first two header lines with a semicolon.
  if(head MATCHES ";[ \t]*[0-9]+[ \t]+[0-9]+[ \t]+([0-9]+)")
    set(nobj ${CMAKE_MATCH_1})
  endif()
  foreach(lib asl asl2)
    if(TARGET hvseq-${lib})
      add_test(NAME hvseq.${fixture}.${lib}-pfgh COMMAND hvseq-${lib}
        ${ASL_TEST_NL_DIR}/${fixture})
      set(modes z d s D S m o h F G w W)
      if(NOT fixture MATCHES "^skip")
        list(APPEND modes q Q r R y Y i I)
      endif()
      foreach(mode ${modes})
        add_test(NAME hvseq.${fixture}.${lib}-pfgh-${mode} COMMAND hvseq-${lib}
          ${ASL_TEST_NL_DIR}/${fixture} 12 ${mode})
      endforeach()
      if(nobj GREATER 1)
        math(EXPR last "${nobj} - 1")
        foreach(k RANGE 1 ${last})
          add_test(NAME hvseq.${fixture}.${lib}-pfgh-obj${k}
            COMMAND hvseq-${lib} ${ASL_TEST_NL_DIR}/${fixture} 12 c 0 ${k})
          foreach(mode w W)
            add_test(NAME hvseq.${fixture}.${lib}-pfgh-${mode}-obj${k}
              COMMAND hvseq-${lib} ${ASL_TEST_NL_DIR}/${fixture} 12 ${mode} 0 ${k})
          endforeach()
        endforeach()
      endif()
    endif()
    if(TARGET hvseq-${lib}-mt)	# default mode only (ASL_TEST_MT)
      add_test(NAME hvseq.${fixture}.${lib}-mt-pfgh COMMAND hvseq-${lib}-mt
        ${ASL_TEST_NL_DIR}/${fixture})
      set_tests_properties(hvseq.${fixture}.${lib}-mt-pfgh PROPERTIES
        LABELS mt)
    endif()
  endforeach()
  # solvers2 products with helper threads against serial ones (hvthreads.c):
  # changed arguments, an explicit workspace, more or fewer threads in a
  # later call, hvinit with threads; ihd_limit 100 (every range has a
  # stored Hessian), 12 (the default) and 1 (most ranges have none).
  # Two more: hvthreads.plsos1.asl2-mt-pfgh-neg below and
  # hvthreads.feat_compl.asl2-mt-pfgh-cc-ihd0 in feat/CMakeLists.txt.
  if(TARGET hvthreads-asl2-mt)
    foreach(ihd 100 12 1)
      if(ihd EQUAL 100)
        set(sfx "")
      else()
        set(sfx "-ihd${ihd}")
      endif()
      add_test(NAME hvthreads.${fixture}.asl2-mt-pfgh${sfx}
        COMMAND hvthreads-asl2-mt ${ASL_TEST_NL_DIR}/${fixture} 4 ${ihd})
      set_tests_properties(hvthreads.${fixture}.asl2-mt-pfgh${sfx} PROPERTIES
        LABELS mt SKIP_RETURN_CODE 4 PROCESSORS 4)
    endforeach()
  endif()
endfunction()

# hvseq with some constraint weights 0 (zeromask: bit i for constraint i),
# both libraries: the defined variables of functions with weight 0 need not have
# values and must not be visited.
function(aslHvSeqZeroTest fixture mode zeromask)
  foreach(lib asl asl2)
    if(TARGET hvseq-${lib})
      add_test(NAME hvseq.${fixture}.${lib}-pfgh-${mode}-zero${zeromask}
        COMMAND hvseq-${lib} ${ASL_TEST_NL_DIR}/${fixture} 12 ${mode}
        ${zeromask})
    endif()
  endforeach()
endfunction()

# sphes setting up inside the call, for the given libraries.  A fixture
# with a "<fixture>.err" file has an evaluation error at its start point:
# sphcheck must see it ("E"); otherwise an error there fails the test.
function(aslSphesTests fixture)
  set(expect_err)
  if(EXISTS ${ASL_TEST_NL_DIR}/${fixture}.err)
    set(expect_err E)
  endif()
  foreach(lib ${ARGN})
    if(TARGET sphcheck-${lib})
      add_test(NAME sphes1.${fixture}.${lib}-pfgh COMMAND sphcheck-${lib}
        ${ASL_TEST_NL_DIR}/${fixture} ${expect_err})
    endif()
  endforeach()
endfunction()

# sphes at another point than its setup (ops/sph2check.c), both
# libraries: the structure must not depend on the values at the point of
# the setup.  Not for fixtures with an error at the start point (".err"):
# every pair includes the start point, so nothing could be compared.
function(aslSph2Tests fixture)
  if(EXISTS ${ASL_TEST_NL_DIR}/${fixture}.err)
    return()
  endif()
  foreach(lib asl asl2)
    if(TARGET sph2check-${lib})
      add_test(NAME sphes2.${fixture}.${lib}-pfgh COMMAND sph2check-${lib}
        ${ASL_TEST_NL_DIR}/${fixture})
    endif()
  endforeach()
endfunction()

# A reader must reject (or accept) a fixture when asked only to read it.
function(aslReadTest fixture lib reader expectation)
  set(name read.${fixture}.${lib}-${reader})
  add_test(NAME ${name} COMMAND derivcheck-${lib}
    ${ASL_TEST_NL_DIR}/${fixture} ${reader} 0 r)
  set_tests_properties(${name} PROPERTIES
    PASS_REGULAR_EXPRESSION "${expectation}")
endfunction()

# hesvecth -1: products and hvinit with sph_opts 256 stay serial.
if(TARGET hvthreads-asl2-mt)
  add_test(NAME hvthreads.plsos1.asl2-mt-pfgh-neg
    COMMAND hvthreads-asl2-mt ${ASL_TEST_NL_DIR}/plsos1 -1)
  set_tests_properties(hvthreads.plsos1.asl2-mt-pfgh-neg PROPERTIES
    LABELS mt)
endif()

file(GLOB ASL_TEST_FIXTURES RELATIVE ${ASL_TEST_NL_DIR} ${ASL_TEST_NL_DIR}/*.nl)
foreach(file ${ASL_TEST_FIXTURES})
  string(REGEX REPLACE "\\.nl$" "" fixture ${file})
  if(fixture STREQUAL "linvar_range")
    # A linear term of a defined variable refers to a variable that does
    # not exist: rejected by every reader.
    set(rejected "linear term refers to variable")
    if(BUILD_ASL_LIB)
      aslReadTest(${fixture} asl fg "${rejected}")
      aslReadTest(${fixture} asl fgh "${rejected}")
      aslReadTest(${fixture} asl pfgh "${rejected}")
    endif()
    if(BUILD_ASL2_LIB)
      aslReadTest(${fixture} asl2 fg "${rejected}")
      aslReadTest(${fixture} asl2 pfgh "${rejected}")
    endif()
  elseif(fixture MATCHES "^dvmiss")
    # A defined variable counted in the header is not in the file (dvmiss2:
    # another one is defined twice, so the number of V segments agrees):
    # every reader must reject it (at the end of the file, at the second
    # definition, or, fgh, at its use).
    set(rejected "not in the file|used before its definition|defined twice")
    if(BUILD_ASL_LIB)
      aslReadTest(${fixture} asl fg "${rejected}")
      aslReadTest(${fixture} asl fgh "${rejected}")
      aslReadTest(${fixture} asl pfgh "${rejected}")
    endif()
    if(BUILD_ASL2_LIB)
      aslReadTest(${fixture} asl2 fg "${rejected}")
      aslReadTest(${fixture} asl2 pfgh "${rejected}")
    endif()
  elseif(fixture MATCHES "^owner_")
    # Defined variables whose owner field contradicts the header: rejected,
    # except by the solvers pfg/pfgh reader, which does not use the field.
    set(rejected "contrary to the header")
    if(BUILD_ASL_LIB)
      aslReadTest(${fixture} asl fg "${rejected}")
      aslReadTest(${fixture} asl fgh "${rejected}")
      aslReadTest(${fixture} asl pfgh "read n=")
    endif()
    if(BUILD_ASL2_LIB)
      aslReadTest(${fixture} asl2 fg "${rejected}")
      aslReadTest(${fixture} asl2 pfgh "${rejected}")
    endif()
  elseif(fixture MATCHES "^sphserr")
    # An evaluation error at the start point, then sphsetup: it must return.
    foreach(lib asl asl2)
      if(TARGET sphcheck-${lib})
        add_test(NAME sphes1.${fixture}.${lib}-pfgh COMMAND sphcheck-${lib}
          ${ASL_TEST_NL_DIR}/${fixture} e)
        set_tests_properties(sphes1.${fixture}.${lib}-pfgh PROPERTIES
          PASS_REGULAR_EXPRESSION "then sphsetup: nnz=[0-9]+, then objval: error [1-9]")
      endif()
    endforeach()
    # The error is in a defined variable shared by the objective and the
    # constraint: a second evaluation at the same point must report it
    # again (o: objval twice, c: conval twice, g: objgrd twice, j: jacval
    # twice, s: objval, sphsetup, objval, k: xknowne, then objval; after
    # objval, h: hvinit and hvcomp, d: hvcompd, z: hvcomps, e: sphese,
    # f: fullhese; i: hvinite, then hvcomp), not use the values it left.
    foreach(config ${ASL_TEST_CONFIGS})
      string(REPLACE ":" ";" parts ${config})
      list(GET parts 0 lib)
      list(GET parts 1 reader)
      set(modes o c g j k)
      if(NOT reader STREQUAL "fg")
        list(APPEND modes h d z)
      endif()
      if(reader STREQUAL "pfgh")
        list(APPEND modes s i e f)
      endif()
      foreach(mode ${modes})
        add_test(NAME evalagain.${fixture}.${lib}-${reader}-${mode}
          COMMAND evalagain-${lib} ${ASL_TEST_NL_DIR}/${fixture} ${reader} ${mode})
      endforeach()
    endforeach()
  elseif(fixture MATCHES "^hes2err")
    # A second derivative undefined at the start point (pow" at 0): every
    # Hessian entry point must report it, not return a Hessian without it,
    # also when it evaluates first (upper-case modes). Built with
    # WANT_INFNAN, there is no error: H[Q,Q] must be +Infinity (hvcomp:
    # no error only, Inf times 0 may give NaN). In hes2err3 only the
    # constraint has it: with weight 0 for the constraints (y0) the
    # Hessian is that of the objective, H[Q,Q] = 2, without an error.
    set(hes2err_expect "can't evaluate pow\"")
    set(hes2err_hv "can't evaluate pow\"")
    if(CMAKE_C_FLAGS MATCHES "WANT_INFNAN")
      set(hes2err_expect "H0_PLUS_INF")
      set(hes2err_hv "no evaluation error reported")
    endif()
    foreach(lib asl asl2)
      if(TARGET sphcheck-${lib})
        foreach(mode s d f h S D F H)
          set(name hes2err.${fixture}.${lib}-${mode})
          add_test(NAME ${name}
            COMMAND sphcheck-${lib} ${ASL_TEST_NL_DIR}/${fixture} ${mode})
          if(mode MATCHES "[hH]")
            set_tests_properties(${name} PROPERTIES
              PASS_REGULAR_EXPRESSION "${hes2err_hv}")
          else()
            set_tests_properties(${name} PROPERTIES
              PASS_REGULAR_EXPRESSION "${hes2err_expect}")
          endif()
          if(fixture STREQUAL "hes2err3")
            add_test(NAME ${name}-y0 COMMAND sphcheck-${lib}
              ${ASL_TEST_NL_DIR}/${fixture} ${mode} y0)
            set_tests_properties(${name}-y0 PROPERTIES
              PASS_REGULAR_EXPRESSION "H\\[0\\] = 2: H0_OTHER")
          endif()
        endforeach()
      endif()
    endforeach()
  elseif(fixture MATCHES "^owerr")
    # An undefined derivative only in a constraint with weight 0, the
    # objective by its weight (nobj = -1, ow): no error may be reported
    # (solvers2 checked the objective under the constraint's index).
    foreach(lib asl asl2)
      if(TARGET sphcheck-${lib})
        foreach(mode s d f h)
          add_test(NAME owerr.${fixture}.${lib}-${mode} COMMAND sphcheck-${lib}
            ${ASL_TEST_NL_DIR}/${fixture} ${mode} ow)
          set_tests_properties(owerr.${fixture}.${lib}-${mode} PROPERTIES
            PASS_REGULAR_EXPRESSION "no evaluation error reported")
        endforeach()
      endif()
    endforeach()
  elseif(fixture MATCHES "^negbase")
    # A negative constant base: values are defined, derivatives w.r.t. the
    # exponent are not (an error at every point, so no hvseq or sphcheck);
    # the readers' values are compared with each other.  Not with
    # WANT_INFNAN: solvers2 pfgh still reports pow' there, the other
    # readers give NaN.
    if(NOT CMAKE_C_FLAGS MATCHES "WANT_INFNAN")
      aslDerivTests(${fixture})
    endif()
  elseif(fixture MATCHES "^skipall")
    # Every hvseq point has an evaluation error: hvseq must fail (exit 4).
    foreach(lib asl asl2)
      if(TARGET hvseq-${lib})
        add_test(NAME hvseq.${fixture}.${lib}-pfgh COMMAND hvseq-${lib}
          ${ASL_TEST_NL_DIR}/${fixture})
        set_tests_properties(hvseq.${fixture}.${lib}-pfgh PROPERTIES
          PASS_REGULAR_EXPRESSION "too few points compared: 0")
      endif()
    endforeach()
  else()
    aslDerivTests(${fixture})
    aslHvSeqTests(${fixture})
    if(TARGET degcheck-asl)	# degree_ASL agrees with mqpcheckv (qp_read)
      add_test(NAME degree.${fixture}.asl-qp COMMAND degcheck-asl
        ${ASL_TEST_NL_DIR}/${fixture})
    endif()
    if(TARGET degcheck-asl2)
      add_test(NAME degree.${fixture}.asl2-pfgh COMMAND degcheck-asl2
        ${ASL_TEST_NL_DIR}/${fixture})
    endif()
    aslSphesTests(${fixture} asl asl2)
    aslSph2Tests(${fixture})
  endif()
endforeach()
aslHvSeqZeroTest(dvfirst1 y 7)
aslHvSeqZeroTest(dvfirst1 Y 7)
aslHvSeqZeroTest(dvfirst2 y 2)
aslHvSeqZeroTest(zw2 Y 7)

# Every Hessian entry point after every prior evaluation and with every
# weight setting: an error exactly when a function with an undefined
# derivative (the second argument: objective o, constraints c) has a
# nonzero weight.  One process per fixture and library (a few hundred
# combinations, each on a freshly read stub).
# "n": with WANT_INFNAN the derivative is Inf/NaN, not an error (pow").
foreach(case hes2err1:ocn hes2err3:cn hes2err4:on owerr1:c)
  string(REPLACE ":" ";" parts ${case})
  list(GET parts 0 fixture)
  list(GET parts 1 who)
  foreach(lib asl asl2)
    if(TARGET hesmatrix-${lib})
      add_test(NAME hesmatrix.${fixture}.${lib} COMMAND hesmatrix-${lib}
        ${ASL_TEST_NL_DIR}/${fixture} ${who})
    endif()
  endforeach()
endforeach()

if(TARGET fixedmask-asl2)
  add_test(NAME fixedmask.asl2-ampl
    COMMAND fixedcompare-asl2 ${CMAKE_CURRENT_SOURCE_DIR}/fixed/whole
      ${CMAKE_CURRENT_SOURCE_DIR}/fixed/eliminated)
  foreach(fixture funnel1 funnelc1 funnelo1 dvgroup1 dvsplit1 dvif1)
    add_test(NAME fixedmask.asl2-random-${fixture}
      COMMAND fixedcompare-asl2 ${ASL_TEST_NL_DIR}/${fixture})
  endforeach()
  add_test(NAME fixedmask.asl2-rowwise
    COMMAND fixedcompare-asl2 ${ASL_TEST_NL_DIR}/funnel1 rowwise)
  add_test(NAME fixedmask.asl2-replace
    COMMAND fixedcompare-asl2 ${CMAKE_CURRENT_SOURCE_DIR}/svc/drv/nl/drv_objrep_v replace)
  add_test(NAME fixedmask.asl2-nested
    COMMAND fixedmask-asl2 ${CMAKE_CURRENT_SOURCE_DIR}/fixed/nested nested)
  foreach(fixture groups common signed variable conditional extrema activity aliases
                  endpoints fractional rootcommon reduced branchroot negative origin)
    add_test(NAME fixedmask.asl2-${fixture}
      COMMAND fixedmask-asl2 ${CMAKE_CURRENT_SOURCE_DIR}/fixed/${fixture} ${fixture})
  endforeach()
  foreach(fixture groups common signed variable endpoints fractional rootcommon reduced branchroot negative origin)
    add_test(NAME fixedmask.asl2-fg-${fixture}
      COMMAND fixedmask-asl2 ${CMAKE_CURRENT_SOURCE_DIR}/fixed/${fixture} ${fixture} fg)
  endforeach()
  add_test(NAME fixedmask.asl2-fg-sqrt
    COMMAND fixedmask-asl2 ${ASL_TEST_NL_DIR}/evalerr_03_objsqrt_lincons sqrt fg)
  foreach(mode project project1)
    add_test(NAME fixedmask.asl2-${mode}
      COMMAND fixedmask-asl2 ${CMAKE_CURRENT_SOURCE_DIR}/fixed/reduced ${mode})
  endforeach()
  add_test(NAME fixedmask.asl2-first
    COMMAND fixedmask-asl2 ${ASL_TEST_NL_DIR}/hes2err1 first)
  add_test(NAME fixedmask.asl2-sqrt
    COMMAND fixedmask-asl2 ${ASL_TEST_NL_DIR}/evalerr_03_objsqrt_lincons sqrt)
  add_test(NAME fixedmask.asl2-badop
    COMMAND fixedmask-asl2 ${CMAKE_CURRENT_SOURCE_DIR}/fixed/activity badop)
  set_tests_properties(fixedmask.asl2-badop PROPERTIES
    PASS_REGULAR_EXPRESSION "Unexpected opno -1 in mask_fwd"
    FAIL_REGULAR_EXPRESSION "setfixedmask returned")
endif()

# The checks every ordinary fixture gets: derivatives through each reader,
# Hessian-vector products over a sequence of points, degree_ASL against
# mqpcheckv, and sphes setting up inside the call.
# Identities between the evaluation routines (idcheck.c): every reader,
# the start point and a perturbed one.
if(BUILD_ASL_LIB)
  aslTestChecker(idcheck-asl asl idcheck.c)
endif()
if(BUILD_ASL2_LIB)
  aslTestChecker(idcheck-asl2 asl2 idcheck.c DERIVCHECK_ASL2)
endif()
function(aslIdTests fixture)
  foreach(config ${ASL_TEST_CONFIGS})
    string(REPLACE ":" ";" parts ${config})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    foreach(seed 0 1)
      add_test(NAME ident.${fixture}.${lib}-${reader}.${seed}
        COMMAND idcheck-${lib} ${ASL_TEST_NL_DIR}/${fixture} ${reader} ${seed})
    endforeach()
    # Scaling (conscale, varscale, lagscale) at the perturbed point;
    # lagscale needs a reader with Hessians.
    set(modes scale conival)
    if(reader STREQUAL "fgh" OR reader STREQUAL "pfgh")
      list(APPEND modes lagfirst lag2)
    endif()
    foreach(mode ${modes})
      add_test(NAME scale.${fixture}.${lib}-${reader}.${mode}
        COMMAND idcheck-${lib} ${ASL_TEST_NL_DIR}/${fixture} ${reader} 1
          ${mode})
    endforeach()
  endforeach()
endfunction()

# Quadratic functions (idcheck mode qp) with the readers QP drivers use:
# qp_read in solvers, fg_read and pfgh_read in solvers2.
function(aslQpTests fixture)
  foreach(libreader asl:qp asl2:fg asl2:pfgh)
    string(REPLACE ":" ";" parts ${libreader})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    if(TARGET idcheck-${lib})
      add_test(NAME qp.${fixture}.${lib}-${reader}
        COMMAND idcheck-${lib} ${ASL_TEST_NL_DIR}/${fixture} ${reader} 1 qp)
    endif()
  endforeach()
endfunction()

function(aslStandardTests fixture)
  aslDerivTests(${fixture})
  aslHvSeqTests(${fixture})
  aslIdTests(${fixture})
  aslQpTests(${fixture})
  foreach(libreader asl:qp asl2:pfgh)
    string(REPLACE ":" ";" parts ${libreader})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    if(TARGET degcheck-${lib})
      add_test(NAME degree.${fixture}.${lib}-${reader} COMMAND degcheck-${lib}
        ${ASL_TEST_NL_DIR}/${fixture})
    endif()
  endforeach()
  aslSphesTests(${fixture} asl asl2)
endfunction()

# Function values against the values AMPL wrote beside the fixture
# ("<fixture>.exp"), for each reader, with and without derivatives wanted;
# then the binary copy of the fixture (ASL_TEST_NLB_DIR): the same values,
# and derivatives equal to those of the text file.
if(BUILD_ASL_LIB)
  aslTestChecker(valcheck-asl asl valcheck.c)
endif()
if(BUILD_ASL2_LIB)
  aslTestChecker(valcheck-asl2 asl2 valcheck.c DERIVCHECK_ASL2)
endif()
# Optional further arguments: the valcheck modes to run (default d n);
# the binary copy is read in the first of them.
function(aslValueTests fixture)
  set(modes ${ARGN})
  if(NOT modes)
    set(modes d n)
  endif()
  list(GET modes 0 mode0)
  set(exp ${ASL_TEST_NL_DIR}/${fixture}.exp)
  list(GET ASL_TEST_CONFIGS 0 first)
  string(REPLACE ":" "-" first ${first})
  foreach(config ${ASL_TEST_CONFIGS})
    string(REPLACE ":" ";" parts ${config})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    foreach(mode ${modes})
      add_test(NAME value.${fixture}.${lib}-${reader}.${mode}
        COMMAND valcheck-${lib} ${ASL_TEST_NL_DIR}/${fixture} ${reader}
        ${mode} ${exp})
    endforeach()
    if(EXISTS ${ASL_TEST_NLB_DIR}/${fixture}.nl)
      add_test(NAME value.${fixture}.${lib}-${reader}.binary
        COMMAND valcheck-${lib} ${ASL_TEST_NLB_DIR}/${fixture} ${reader}
        ${mode0} ${exp})
      # Readers with Hessians: also the Hessian of the text file's
      # Hessian reference.
      set(href)
      set(hfix)
      aslHesRef(${fixture} 0v hesref)
      if(reader MATCHES "^p?fgh$" AND hesref)
        set(href ${ASL_TEST_OUT_DIR}/${fixture}.${hesref}.0v)
        set(hfix href.${fixture}.0v)
      endif()
      add_test(NAME deriv.${fixture}.${lib}-${reader}.binary
        COMMAND derivcheck-${lib} ${ASL_TEST_NLB_DIR}/${fixture} ${reader}
        0 v ${ASL_TEST_OUT_DIR}/${fixture}.${lib}-${reader}.binary
        ${ASL_TEST_OUT_DIR}/${fixture}.${first}.0v ${href})
      set_tests_properties(deriv.${fixture}.${lib}-${reader}.binary
        PROPERTIES FIXTURES_REQUIRED "ref.${fixture}.0v;${hfix}")
    endif()
  endforeach()
endfunction()

# fg_write round trip: the example program nlcopy (fg_wread, fg_write)
# copies the fixture (of ASL_TEST_NL_DIR).
# - aslRoundTripTests: the copy must give the function values, gradients
#   and Jacobian of the original (derivcheck against the records of the
#   original's first reader).  Copies: text ("g"), read by every reader;
#   binary ("b") and text written with ASL_keep_derivs ("gk"), read by
#   fg_read.  Then aslRoundTripCopyTests.
# - aslRoundTripCopyTests: with ASL_RTRIP_TEXT set, the text copy must be
#   the original up to the order of its segments and what a writer may
#   leave out (nltextcmp.c), test "text"; a fixture with a dump in
#   read/dump is also dumped from its text copy (what the readers deliver:
#   sizes, bounds, start, linear parts), test "dump".
set(ASL_TEST_RUN_COMPARE ${CMAKE_CURRENT_SOURCE_DIR}/run_compare.cmake)
set(ASL_TEST_DUMP_DIR ${CMAKE_CURRENT_SOURCE_DIR}/read/dump)

function(aslRoundTripTest fixture lib reader form)
  string(REGEX REPLACE "(.)" "|-\\1" options ${form})
  set(name rtrip.${fixture}.${lib}-${reader}.${form})
  list(GET ASL_TEST_CONFIGS 0 first)
  string(REPLACE ":" "-" first ${first})
  add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
    "-DPRE=$<TARGET_FILE:ex-nlcopy-${lib}>${options}|${ASL_TEST_NL_DIR}/${fixture}|copy"
    -DPROG=$<TARGET_FILE:derivcheck-${lib}>
    "-DARGS=copy;${reader};0;v;records;${ASL_TEST_OUT_DIR}/${fixture}.${first}.0v"
    -DDIR=${CMAKE_CURRENT_BINARY_DIR}/rtrip/${name} -DGOT=stdout
    -P ${ASL_TEST_RUN_COMPARE})
  set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED
    ref.${fixture}.0v)
endfunction()

function(aslRoundTripCopyTests fixture)
  foreach(lib asl asl2)
    if(NOT TARGET ex-nlcopy-${lib})
      continue()
    endif()
    set(copy "$<TARGET_FILE:ex-nlcopy-${lib}>|-g|${ASL_TEST_NL_DIR}/${fixture}|copy")
    if(ASL_RTRIP_TEXT)
      set(name rtrip.${fixture}.${lib}-fg.text)
      add_test(NAME ${name} COMMAND ${CMAKE_COMMAND} "-DPRE=${copy}"
        -DPROG=$<TARGET_FILE:nltextcmp>
        "-DARGS=${ASL_TEST_NL_DIR}/${fixture}.nl;copy.nl"
        -DDIR=${CMAKE_CURRENT_BINARY_DIR}/rtrip/${name} -DGOT=stdout
        -DSTATUS=0 -P ${ASL_TEST_RUN_COMPARE})
    endif()
    if(EXISTS ${ASL_TEST_DUMP_DIR}/${fixture}.dump)
      set(name rtrip.${fixture}.${lib}-fg.dump)
      add_test(NAME ${name} COMMAND ${CMAKE_COMMAND} "-DPRE=${copy}"
        -DPROG=$<TARGET_FILE:nldump-${lib}> "-DARGS=copy;fg"
        -DDIR=${CMAKE_CURRENT_BINARY_DIR}/rtrip/${name} -DGOT=stdout
        -DSTATUS=0 -DEXPECTED=${ASL_TEST_DUMP_DIR}/${fixture}.dump
        -DCMP=$<TARGET_FILE:cmpnum> -P ${ASL_TEST_RUN_COMPARE})
    endif()
  endforeach()
endfunction()

function(aslRoundTripTests fixture)
  foreach(config ${ASL_TEST_CONFIGS})
    string(REPLACE ":" ";" parts ${config})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    if(NOT TARGET ex-nlcopy-${lib})
      continue()
    endif()
    aslRoundTripTest(${fixture} ${lib} ${reader} g)
    if(reader STREQUAL "fg")
      aslRoundTripTest(${fixture} ${lib} fg b)
      aslRoundTripTest(${fixture} ${lib} fg gk)
    endif()
  endforeach()
  aslRoundTripCopyTests(${fixture})
endfunction()

# What a reader delivers (sizes, bounds, starting values, linear parts) in
# a canonical form, for every reader, storage layout and pre-set field
# (tests in read/, expected output read/dump/*.dump).
if(BUILD_ASL_LIB)
  aslTestChecker(nldump-asl asl nldump.c)
endif()
if(BUILD_ASL2_LIB)
  aslTestChecker(nldump-asl2 asl2 nldump.c DERIVCHECK_ASL2)
endif()

# Self-tests of the comparisons: a NaN put into a result must be reported
# as a difference (a NaN fails every ordered comparison, so a test of the
# form "difference > tolerance" lets it pass).
foreach(lib asl asl2)
  if(TARGET sphcheck-${lib})
    add_test(NAME selftest.sphcheck-nan.${lib} COMMAND sphcheck-${lib}
      ${ASL_TEST_NL_DIR}/dvlin1 N)
    set_tests_properties(selftest.sphcheck-nan.${lib} PROPERTIES
      PASS_REGULAR_EXPRESSION "the first and second sphes differ")
  endif()
  if(TARGET hesmatrix-${lib})
    add_test(NAME selftest.hesmatrix-nan.${lib} COMMAND hesmatrix-${lib}
      ${ASL_TEST_NL_DIR}/owerr1 cN)
    set_tests_properties(selftest.hesmatrix-nan.${lib} PROPERTIES
      PASS_REGULAR_EXPRESSION "VALUES setup\\+sphes, prior none, weights 1")
  endif()
endforeach()

add_subdirectory(ops)
add_subdirectory(feat)
add_subdirectory(svc)
add_subdirectory(read)

# Speed and memory driver aslperf and its smoke tests (label perf, see
# perf/README.md).  Off by default: with it off, nothing is added.
option(ASL_TEST_PERF
  "Build the speed and memory driver aslperf and its smoke tests" OFF)
if(ASL_TEST_PERF)
  add_subdirectory(perf)
endif()

aslKnownFailureLabels()
aslKnownFailureStale()
