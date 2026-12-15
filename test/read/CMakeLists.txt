# Variants of AMPL-written files (gen/gen_variants.py) and dumps of what
# the readers deliver (gen/gen_dumps.py, at the end).
#
# nl/<base>__<variant>.nl are files a reader must treat like the base
# file of test/feat or test/ops: comments on every line (written by AMPL),
# CR LF line ends, blanks at line ends, numbers with 17 digits.  Their
# derivcheck records equal those of the base file and their values equal
# the base's AMPL values.  Exception: __tokens (starting values written in
# number-like spellings) is only dumped, against its own dump, which pins
# what the readers make of the spellings today.
#
# bad/<base>__<variant>.nl are damaged files: truncated, a wrong count in
# the header, a variable index out of range, an unknown operator, an
# unknown segment.  Every reader must reject them: the process ends with
# status 1 (or 5, ASL_readerr_corrupt, which some checks use) after a
# message, never with a signal; with
# ASL_return_read_err the reader returns ASL_readerr_corrupt (5).

set(READ_NL ${CMAKE_CURRENT_SOURCE_DIR}/nl)
set(READ_BAD ${CMAKE_CURRENT_SOURCE_DIR}/bad)
set(RUN_COMPARE ${CMAKE_CURRENT_SOURCE_DIR}/../run_compare.cmake)
list(GET ASL_TEST_CONFIGS 0 first)
string(REPLACE ":" "-" first ${first})

function(aslReadBaseDir base outvar)
  if(base MATCHES "^feat_")
    set(${outvar} ${CMAKE_CURRENT_SOURCE_DIR}/../feat/nl PARENT_SCOPE)
  else()
    set(${outvar} ${CMAKE_CURRENT_SOURCE_DIR}/../ops/nl PARENT_SCOPE)
  endif()
endfunction()

file(GLOB READ_VARIANTS RELATIVE ${READ_NL} ${READ_NL}/*.nl)
foreach(file ${READ_VARIANTS})
  string(REGEX REPLACE "\\.nl$" "" v ${file})
  if(v MATCHES "__tokens$")
    continue()	# other starting values than the base: its own dump only
  endif()
  string(REGEX REPLACE "__.*$" "" base ${v})
  aslReadBaseDir(${base} basedir)
  foreach(config ${ASL_TEST_CONFIGS})
    string(REPLACE ":" ";" parts ${config})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    foreach(point 0v 1g)
      string(SUBSTRING ${point} 0 1 seed)
      string(SUBSTRING ${point} 1 1 order)
      # Readers with Hessians: also the Hessian of the base file's
      # Hessian reference (see aslHesRef).
      set(href)
      set(hfix)
      aslHesRef(${base} ${point} hesref)
      if(reader MATCHES "^p?fgh$" AND hesref)
        set(href ${ASL_TEST_OUT_DIR}/${base}.${hesref}.${point})
        set(hfix href.${base}.${point})
      endif()
      add_test(NAME deriv.${v}.${lib}-${reader}.${point}
        COMMAND derivcheck-${lib} ${READ_NL}/${v} ${reader} ${seed} ${order}
        ${ASL_TEST_OUT_DIR}/${v}.${lib}-${reader}.${point}
        ${ASL_TEST_OUT_DIR}/${base}.${first}.${point} ${href})
      set_tests_properties(deriv.${v}.${lib}-${reader}.${point}
        PROPERTIES FIXTURES_REQUIRED "ref.${base}.${point};${hfix}")
    endforeach()
    add_test(NAME value.${v}.${lib}-${reader}
      COMMAND valcheck-${lib} ${READ_NL}/${v} ${reader} d
      ${basedir}/${base}.exp)
  endforeach()
endforeach()

# A negative count of common expressions (__comneg) makes some readers
# allocate gigabytes before they fail: run such tests one at a time, and
# stop them early where a Debug runtime waits on a report instead of
# exiting.  The tests that pass take about 0.1 s; sanitizers slow them
# down, hence a longer default with -fsanitize or /fsanitize in the flags.
set(_asl_flags "${CMAKE_C_FLAGS} ${CMAKE_EXE_LINKER_FLAGS}")
foreach(_c ${CMAKE_CONFIGURATION_TYPES} ${CMAKE_BUILD_TYPE})
  string(TOUPPER "${_c}" _c)
  string(APPEND _asl_flags " ${CMAKE_C_FLAGS_${_c}}")
endforeach()
if(_asl_flags MATCHES "[-/]fsanitize")
  set(_asl_timeout 30)
else()
  set(_asl_timeout 3)
endif()
set(ASL_TEST_BIGMEM_TIMEOUT ${_asl_timeout} CACHE STRING
  "Seconds for the tests of damaged files that allocate much memory")
function(aslBigMemory name v)
  if(v MATCHES "__comneg$")
    set_tests_properties(${name} PROPERTIES
      RESOURCE_LOCK asl_big_memory TIMEOUT ${ASL_TEST_BIGMEM_TIMEOUT})
  endif()
endfunction()

file(GLOB READ_DAMAGED RELATIVE ${READ_BAD} ${READ_BAD}/*.nl)
foreach(file ${READ_DAMAGED})
  string(REGEX REPLACE "\\.nl$" "" v ${file})
  foreach(config ${ASL_TEST_CONFIGS})
    string(REPLACE ":" ";" parts ${config})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    set(name reject.${v}.${lib}-${reader})
    add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
      -DPROG=$<TARGET_FILE:svccheck-${lib}>
      "-DARGS=${reader};${READ_BAD}/${v};parts=0"
      -DDIR=${CMAKE_CURRENT_BINARY_DIR}/run/${name} -DGOT=stdout
      "-DSTATUS=1|5" "-DMESSAGE=[A-Za-z]" -P ${RUN_COMPARE})
    aslBigMemory(${name} ${v})
  endforeach()
  # The error code, for one reader of each library.
  if(v MATCHES "^feat_rows__")
    foreach(lib asl asl2)
      if(TARGET svccheck-${lib})
        add_test(NAME readerr.${v}.${lib}-fg COMMAND svccheck-${lib} fg
          ${READ_BAD}/${v} readerr parts=0)
        set_tests_properties(readerr.${v}.${lib}-fg PROPERTIES
          PASS_REGULAR_EXPRESSION "read returns 5")
        aslBigMemory(readerr.${v}.${lib}-fg ${v})
      endif()
    endforeach()
  endif()
endforeach()

# What the readers deliver (nldump): sizes, bounds, starting values,
# complementarity, objective senses and constants, linear coefficients.
# dump/<fixture>.dump is written by gen/gen_dumps.py from the text file
# alone and checked there against AMPL's listing; every reader, the binary
# file and every storage layout must give it:
#   sep      ASL_sep_U_arrays (Uvx, Urhsx)
#   rowwise  ASL_rowwise_jac (Cgrad goff row-wise; checked by nldump)
#   avals    A_vals allocated by the caller; fortran: with Fortran = 1
#   wantavals  ASL_want_A_vals
#   avalsZ   caller A_vals with ASL_use_Z (A_colstartsZ)
# dump/feat_rows__duals.x<N>[.own].dump: want_xpi0 = N, with X0, pi0, LUv
# and LUrhs allocated by the caller (.own).
set(DUMP_DIR ${CMAKE_CURRENT_SOURCE_DIR}/dump)
set(DUMP_LINEAR feat_lp svc_lin svc_sos)    # also through f_read
set(DUMP_LAYOUTS "sep|flags=0x100000" "rowwise|flags=0x40000"
  "avals|avals=1" "fortran|avals=1|fortran=1" "wantavals|flags=0x80000"
  "avalsZ|avals=1|flags=0x400000")

function(aslDumpTest name lib stub reader expected)
  string(REPLACE "|" ";" args "${stub};${reader};${ARGN}")
  add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
    -DPROG=$<TARGET_FILE:nldump-${lib}> "-DARGS=${args}"
    -DDIR=${CMAKE_CURRENT_BINARY_DIR}/run/${name} -DGOT=stdout -DSTATUS=0
    -DEXPECTED=${expected} -DCMP=$<TARGET_FILE:cmpnum> -P ${RUN_COMPARE})
endfunction()

function(aslDumpDir fixture outvar)
  if(fixture MATCHES "__")
    set(${outvar} ${CMAKE_CURRENT_SOURCE_DIR} PARENT_SCOPE)
  elseif(fixture MATCHES "^(feat|svc)_")
    set(${outvar} ${CMAKE_CURRENT_SOURCE_DIR}/../${CMAKE_MATCH_1}
      PARENT_SCOPE)
  else()
    set(${outvar} ${CMAKE_CURRENT_SOURCE_DIR}/../ops PARENT_SCOPE)
  endif()
endfunction()

function(aslDumpTests fixture)
  aslDumpDir(${fixture} dir)
  set(exp ${DUMP_DIR}/${fixture}.dump)
  foreach(lib asl asl2)
    if(NOT TARGET nldump-${lib})
      continue()
    endif()
    set(readers fg pfgh qp)
    if(lib STREQUAL "asl")
      list(APPEND readers fgh)
    endif()
    if(fixture IN_LIST DUMP_LINEAR)
      list(APPEND readers f)
    endif()
    foreach(reader ${readers})
      aslDumpTest(dump.${fixture}.${lib}-${reader} ${lib} ${dir}/nl/${fixture}
        ${reader} ${exp})
    endforeach()
    if(EXISTS ${dir}/nlb/${fixture}.nl)
      aslDumpTest(dump.${fixture}.${lib}-fg.binary ${lib}
        ${dir}/nlb/${fixture} fg ${exp})
    endif()
    foreach(layout ${DUMP_LAYOUTS})
      string(REGEX REPLACE "\\|.*" "" lname "${layout}")
      string(REGEX REPLACE "^[^|]*\\|" "" largs "${layout}")
      aslDumpTest(dump.${fixture}.${lib}-fg.${lname} ${lib}
        ${dir}/nl/${fixture} fg ${exp} ${largs})
    endforeach()
    aslDumpTest(dump.${fixture}.${lib}-pfgh.sep ${lib} ${dir}/nl/${fixture}
      pfgh ${exp} flags=0x100000)
    aslDumpTest(dump.${fixture}.${lib}-pfgh.rowwise ${lib}
      ${dir}/nl/${fixture} pfgh ${exp} flags=0x40000)
    # pfgh_read with A_vals: two fixtures, a linear and a nonlinear one
    if(fixture MATCHES "^feat_(lp|rows)$")
      aslDumpTest(dump.${fixture}.${lib}-pfgh.avals ${lib}
        ${dir}/nl/${fixture} pfgh ${exp} avals=1)
    endif()
  endforeach()
endfunction()

# Tests of one reader flag as flags.txt declares its outcome (decl: name,
# outcome, arguments).
function(aslFlagTests lib fname fval decl)
  list(GET decl 1 outcome)
  set(nl ${CMAKE_CURRENT_SOURCE_DIR}/..)
  if(outcome STREQUAL "same")
    foreach(fx feat/feat_rows feat/feat_compl svc/svc_suf)
      get_filename_component(area ${fx} DIRECTORY)
      get_filename_component(f ${fx} NAME)
      foreach(reader fg pfgh)
        aslDumpTest(dump.${f}.${lib}-${reader}.${fname} ${lib}
          ${nl}/${area}/nl/${f} ${reader} ${DUMP_DIR}/${f}.dump flags=${fval})
      endforeach()
    endforeach()
  elseif(outcome STREQUAL "dump")
    list(GET decl 2 suffix)
    list(GET decl 3 readers)
    string(REPLACE "|" ";" readers "${readers}")
    file(GLOB dumps RELATIVE ${DUMP_DIR} ${DUMP_DIR}/*.${suffix}.dump)
    foreach(d ${dumps})
      string(REGEX REPLACE "\\..*" "" f ${d})
      aslDumpDir(${f} dir)
      foreach(reader fg pfgh)
        if(reader IN_LIST readers)
          set(exp ${DUMP_DIR}/${d})
        else()
          set(exp ${DUMP_DIR}/${f}.dump)
        endif()
        aslDumpTest(dump.${f}.${lib}-${reader}.${fname} ${lib}
          ${dir}/nl/${f} ${reader} ${exp} flags=${fval})
      endforeach()
    endforeach()
  elseif(outcome STREQUAL "replace")
    list(GET decl 2 suffix)
    list(GET decl 3 target)
    foreach(f feat_objrep feat_objrep_eq)
      if(f STREQUAL target)
        set(exp ${DUMP_DIR}/${f}.${suffix}.dump)
        set(extra val=1)
      else()
        set(exp ${DUMP_DIR}/${f}.dump)
        set(extra)
      endif()
      foreach(reader fg pfgh)
        aslDumpTest(dump.${f}.${lib}-${reader}.${fname} ${lib}
          ${nl}/feat/nl/${f} ${reader} ${exp} flags=${fval} ${extra})
      endforeach()
    endforeach()
  elseif(outcome STREQUAL "jac")
    math(EXPR rowwise "${fval} | 0x40000" OUTPUT_FORMAT HEXADECIMAL)
    foreach(reader fg pfgh)
      foreach(v "${fname}|${fval}" "${fname}.rowwise|${rowwise}")
        string(REPLACE "|" ";" v "${v}")
        list(GET v 0 tname)
        list(GET v 1 tflags)
        set(name flagjac.feat_compl.${lib}-${reader}.${tname})
        add_test(NAME ${name} COMMAND nldump-${lib}
          ${nl}/feat/nl/feat_compl ${reader} flags=${tflags} jac=1)
        set_tests_properties(${name} PROPERTIES
          FAIL_REGULAR_EXPRESSION "(^|\n)(goff|jacval) ")
      endforeach()
    endforeach()
  endif()
endfunction()

file(GLOB DUMP_FILES RELATIVE ${DUMP_DIR} ${DUMP_DIR}/*.dump)
foreach(file ${DUMP_FILES})
  string(REGEX REPLACE "\\.dump$" "" d ${file})
  if(NOT d MATCHES "\\.")
    aslDumpTests(${d})
  elseif(d MATCHES "^([^.]+)\\.x([0-7])(\\.own)?$")
    set(stub ${CMAKE_MATCH_1})
    set(args xpi0=${CMAKE_MATCH_2})
    if(CMAKE_MATCH_3)
      list(APPEND args own=1)
    endif()
    aslDumpDir(${stub} dir)
    foreach(lib asl asl2)
      if(TARGET nldump-${lib})
        foreach(reader fg pfgh)
          aslDumpTest(dump.${d}.${lib}-${reader} ${lib} ${dir}/nl/${stub}
            ${reader} ${DUMP_DIR}/${file} ${args})
        endforeach()
      endif()
    endforeach()
  endif()
endforeach()

# fg_write round trip of the fixtures of test/svc (suffixes, SOS sets,
# logical constraints): the text of the copy and its dump (see
# aslRoundTripCopyTests).  Their values and derivatives have no reference
# records, so the derivcheck forms are left out.
function(aslSvcRoundTrip fixture)
  set(ASL_TEST_NL_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../svc/nl)
  set(ASL_RTRIP_TEXT ON)
  aslRoundTripCopyTests(${fixture})
endfunction()
file(GLOB SVC_FIXTURES RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}/../svc/nl
  ${CMAKE_CURRENT_SOURCE_DIR}/../svc/nl/*.nl)
foreach(file ${SVC_FIXTURES})
  string(REGEX REPLACE "\\.nl$" "" fixture ${file})
  aslSvcRoundTrip(${fixture})
endforeach()

# A missing file: with return_nofile jac0dim returns 0, without it the
# process ends with status 1 after a message.
foreach(lib asl asl2)
  if(TARGET nldump-${lib})
    add_test(NAME nofile.${lib}.return COMMAND nldump-${lib}
      ${CMAKE_CURRENT_BINARY_DIR}/no_such_stub fg nofile=1)
    set_tests_properties(nofile.${lib}.return PROPERTIES
      PASS_REGULAR_EXPRESSION "jac0dim returns 0")
    add_test(NAME nofile.${lib}.exit COMMAND ${CMAKE_COMMAND}
      -DPROG=$<TARGET_FILE:nldump-${lib}>
      "-DARGS=${CMAKE_CURRENT_BINARY_DIR}/no_such_stub;fg"
      -DDIR=${CMAKE_CURRENT_BINARY_DIR}/run/nofile.${lib}.exit -DGOT=stdout
      -DSTATUS=1 -P ${RUN_COMPARE})
  endif()
endforeach()

# Every reader flag (flags.txt): the enum of each library's asl.h, read
# here, against the declared outcomes.
file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/flags.txt FLAG_LINES
  REGEX "^ASL_")
set(declared)
foreach(line ${FLAG_LINES})
  string(REGEX MATCHALL "[^ \t]+" f "${line}")
  list(GET f 0 fname)
  list(APPEND declared ${fname})
  set(FLAG_DECL_${fname} "${f}")
endforeach()
set(undeclared)
foreach(lib asl asl2)
  if(NOT TARGET nldump-${lib})
    continue()
  endif()
  set(dir solvers)
  if(lib STREQUAL "asl2")
    set(dir solvers2)
  endif()
  file(READ ${CMAKE_CURRENT_SOURCE_DIR}/../../src/${dir}/asl.h hdr)
  string(REGEX MATCH "enum ASL_reader_flag_bits[^}]*}" enum "${hdr}")
  string(REGEX MATCHALL "ASL_[A-Za-z0-9_]+[ \t]*=[ \t]*(0x[0-9a-fA-F]+|[0-9]+)"
    items "${enum}")
  foreach(item ${items})
    string(REGEX REPLACE "[ \t]*=.*" "" fname "${item}")
    string(REGEX REPLACE ".*=[ \t]*" "" fval "${item}")
    if(NOT fname IN_LIST declared)
      list(APPEND undeclared ${fname})
      continue()
    endif()
    aslFlagTests(${lib} ${fname} ${fval} "${FLAG_DECL_${fname}}")
  endforeach()
endforeach()
if(undeclared)
  list(REMOVE_DUPLICATES undeclared)
  message(WARNING "reader flags without a declared outcome: ${undeclared}")
  add_test(NAME flags.declared COMMAND ${CMAKE_COMMAND} -E echo
    "undeclared reader flags: ${undeclared}")
  set_tests_properties(flags.declared PROPERTIES WILL_FAIL ON)
else()
  add_test(NAME flags.declared COMMAND ${CMAKE_COMMAND} -E echo ok)
endif()

get_property(read_tests DIRECTORY PROPERTY TESTS)
set_property(TEST ${read_tests} APPEND PROPERTY LABELS read)

aslKnownFailureLabels()
