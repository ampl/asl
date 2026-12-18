# Speed and memory driver aslperf (see README.md), in two settings:
#
# - inside the test suite (test/CMakeLists.txt adds this directory when
#   ASL_TEST_PERF is ON): aslperf-asl, aslperf-asl2 and aslperf-asl2-mt
#   are built with aslTestChecker against the libraries of this build;
# - as a project of its own against another ASL build tree, for example
#   a release without this directory:
#     cmake -S test/perf -B <dir> -DASL_SRC=<asl source tree>
#           -DASL_BUILD=<its build tree> [-DASL_CONFIG=Release]
#   The headers come from ASL_SRC/src/solvers[2] and ASL_BUILD/include
#   (arith.h), the libraries from ASL_BUILD/lib[/<ASL_CONFIG>].  The
#   drivers get the compile settings the ASL tree gives its own targets
#   (C17, interprocedural optimization with USE_LTO, ON by default), so
#   that a driver built here and one built inside the suite differ only
#   in the library they link.
#
# Both register the smoke tests (label perf): every op on small fixtures
# with one batch of one call; smoke.cmake checks that every output line
# parses, that every requested op printed its line and that nerror is 0.
# They show that the driver works, not how fast the library is.

if(NOT COMMAND aslTestChecker)
  cmake_minimum_required(VERSION 3.15)
  project(aslperf C)
  set(ASLPERF_STANDALONE 1)
endif()

set(ASLPERF_SOURCES aslperf.c perfmeter.c)

# Process memory counters: GetProcessMemoryInfo is in psapi on Windows.
function(aslPerfSystemLibs name)
  if(WIN32)
    target_link_libraries(${name} PRIVATE psapi)
  elseif(UNIX)
    target_link_libraries(${name} PRIVATE m ${CMAKE_DL_LIBS})
  endif()
endfunction()

if(ASLPERF_STANDALONE)
  if(NOT ASL_SRC OR NOT ASL_BUILD)
    message(FATAL_ERROR "aslperf: set ASL_SRC (ASL source tree) and "
      "ASL_BUILD (its build tree)")
  endif()
  set(ASL_CONFIG Release CACHE STRING
    "Configuration subdirectory of ASL_BUILD/lib (multi-config builds)")
  # nodialog.c of the test suite when this directory is in one
  set(ASLPERF_NODIALOG)
  if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/../nodialog.c)
    set(ASLPERF_NODIALOG ${CMAKE_CURRENT_SOURCE_DIR}/../nodialog.c)
  endif()
  find_package(OpenMP COMPONENTS C)
  # as the top-level CMakeLists.txt of ASL
  if(NOT DEFINED CMAKE_C_STANDARD)
    set(CMAKE_C_STANDARD 17)
  endif()
  option(USE_LTO "Use link time optimization" ON)
  if(USE_LTO)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT ASLPERF_IPO)
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ${ASLPERF_IPO})
  endif()

  # aslperf-<lib> against ASL_BUILD's library <lib>, if it was built;
  # further arguments are compile definitions.
  function(aslPerfDriver lib srcdir)
    # searched again at every configuration, so that a changed ASL_BUILD
    # takes effect in an existing build directory
    unset(ASLPERF_LIB_${lib} CACHE)
    find_library(ASLPERF_LIB_${lib} NAMES ${lib} NO_DEFAULT_PATH
      PATHS ${ASL_BUILD}/lib/${ASL_CONFIG} ${ASL_BUILD}/lib)
    if(NOT ASLPERF_LIB_${lib})
      message(STATUS "aslperf: no ${lib} library in ${ASL_BUILD}")
      return()
    endif()
    set(name aslperf-${lib})
    add_executable(${name} ${ASLPERF_SOURCES} ${ASLPERF_NODIALOG})
    target_include_directories(${name} PRIVATE ${ASL_BUILD}/include
      ${srcdir})
    target_compile_definitions(${name} PRIVATE ${ARGN})
    if(CMAKE_SIZEOF_VOID_P EQUAL 8)
      target_compile_definitions(${name} PRIVATE No_Control87)
    endif()
    if(MSVC)
      target_compile_definitions(${name} PRIVATE _CRT_SECURE_NO_WARNINGS)
      # the static runtime, as the ASL libraries use
      set_property(TARGET ${name} PROPERTY
        MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
    endif()
    target_link_libraries(${name} PRIVATE ${ASLPERF_LIB_${lib}})
    aslPerfSystemLibs(${name})
    set(ASLPERF_TARGETS ${ASLPERF_TARGETS} ${name} PARENT_SCOPE)
  endfunction()

  set(ASLPERF_TARGETS)
  aslPerfDriver(asl ${ASL_SRC}/src/solvers)
  aslPerfDriver(asl2 ${ASL_SRC}/src/solvers2 ASLPERF_ASL2)
  if(OpenMP_C_FOUND)
    aslPerfDriver(asl2-mt ${ASL_SRC}/src/solvers2 ASLPERF_ASL2
      ALLOW_OPENMP)
    if(TARGET aslperf-asl2-mt)
      target_link_libraries(aslperf-asl2-mt PRIVATE OpenMP::OpenMP_C)
    endif()
  endif()
  enable_testing()
else()
  set(ASLPERF_TARGETS)
  if(BUILD_ASL_LIB)
    aslTestChecker(aslperf-asl asl aslperf.c)
    list(APPEND ASLPERF_TARGETS aslperf-asl)
  endif()
  if(BUILD_ASL2_LIB)
    aslTestChecker(aslperf-asl2 asl2 aslperf.c ASLPERF_ASL2)
    list(APPEND ASLPERF_TARGETS aslperf-asl2)
    if(TARGET asl2-mt)
      aslTestChecker(aslperf-asl2-mt asl2-mt aslperf.c ASLPERF_ASL2)
      list(APPEND ASLPERF_TARGETS aslperf-asl2-mt)
      # macOS without USE_OPENMP_MACOS: the runtime library only (see
      # test/CMakeLists.txt)
      if(ASL_TEST_OMP_RUNTIME)
        target_link_libraries(aslperf-asl2-mt PRIVATE
          ${ASL_TEST_OMP_RUNTIME})
      endif()
    endif()
  endif()
  foreach(t IN LISTS ASLPERF_TARGETS)
    target_sources(${t} PRIVATE perfmeter.c)
    aslPerfSystemLibs(${t})
    # the static runtime of the libraries, as in the standalone build, so
    # that drivers of both settings can be compared (the other checkers
    # keep the default)
    if(MSVC)
      set_property(TARGET ${t} PROPERTY
        MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
    endif()
  endforeach()
endif()

# CHECK lines (two paths of one result) must agree in the smoke tests of
# this tree's libraries; against another build (standalone, e.g. a
# release with known defects) a difference is only reported.
if(ASLPERF_STANDALONE)
  option(ASLPERF_STRICT_CHECKS "Smoke tests fail when CHECK paths differ"
    OFF)
else()
  set(ASLPERF_STRICT_CHECKS ON)
endif()

# Smoke tests: perf.<fixture>.<lib>-<reader>.  Fixtures: a gas network
# (84 variables, 84 constraints), a 30-stage chain of defined variables
# and piecewise-linear terms of linear defined variables.
set(ASLPERF_FIXTURE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../feat/nl)
set(ASLPERF_FIXTURES ind_gasbig ind_chain ind_plcost)

# reader:ops for each library; h and K need Hessians, s, S and I pfgh
set(ASLPERF_RUNS_asl fg:rogcjidxw fgh:rogcjhidxwK pfgh:rogcjhsSidxwIK)
set(ASLPERF_RUNS_asl2 fg:rogcjidxw pfgh:rogcjhsSidxwIK)
set(ASLPERF_RUNS_asl2-mt pfgh:ogcjhsSIK)
foreach(t IN LISTS ASLPERF_TARGETS)
  string(REGEX REPLACE "^aslperf-" "" lib ${t})
  # helper threads for hvcomp with the multithreaded library, and for
  # sphes and sphsetup in this tree (ASL 1.0.2 crashes in a threaded
  # sphes on ind_chain, so a standalone build against it leaves them
  # serial)
  set(threads 0)
  set(sphth 0)
  if(lib MATCHES "-mt$")
    set(threads 2)
    if(NOT ASLPERF_STANDALONE)
      set(sphth 2)
    endif()
  endif()
  foreach(fixture IN LISTS ASLPERF_FIXTURES)
    foreach(run IN LISTS ASLPERF_RUNS_${lib})
      string(REPLACE ":" ";" run ${run})
      list(GET run 0 reader)
      list(GET run 1 ops)
      set(name perf.${fixture}.${lib}-${reader})
      add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
        -DEXE=$<TARGET_FILE:${t}>
        -DSTUB=${ASLPERF_FIXTURE_DIR}/${fixture}
        -DREADER=${reader} -DOPS=${ops} -DTHREADS=${threads}
        -DSPHTH=${sphth} -DSTRICT=${ASLPERF_STRICT_CHECKS}
        -P ${CMAKE_CURRENT_SOURCE_DIR}/smoke.cmake)
      set_tests_properties(${name} PROPERTIES LABELS perf RUN_SERIAL TRUE
        TIMEOUT 60)
    endforeach()
  endforeach()
endforeach()

# The driver refuses what a library or reader does not implement:
# perf.reject.<lib>-<reader>-<ops>.
set(ASLPERF_REJECT_asl fg:h fgh:s pfg:o fg:K fgh:I fgh:S)
set(ASLPERF_REJECT_asl2 fgh:o fg:s fg:I)
foreach(t IN LISTS ASLPERF_TARGETS)
  string(REGEX REPLACE "^aslperf-" "" lib ${t})
  foreach(run IN LISTS ASLPERF_REJECT_${lib})
    string(REPLACE ":" ";" run ${run})
    list(GET run 0 reader)
    list(GET run 1 ops)
    set(name perf.reject.${lib}-${reader}-${ops})
    add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
      -DEXE=$<TARGET_FILE:${t}>
      -DSTUB=${ASLPERF_FIXTURE_DIR}/ind_chain -DREADER=${reader}
      -DOPS=${ops} -DTHREADS=0 -DREJECT=1
      -P ${CMAKE_CURRENT_SOURCE_DIR}/smoke.cmake)
    set_tests_properties(${name} PROPERTIES LABELS perf TIMEOUT 60)
  endforeach()
endforeach()

if(COMMAND aslKnownFailureLabels)
  aslKnownFailureLabels()
endif()
