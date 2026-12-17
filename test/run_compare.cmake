# Runs a program in a scratch directory and compares one result with an
# expected file:
#   cmake -DPROG=<exe> -DARGS=<a;b;..> -DDIR=<scratch dir>
#     -DDATA=<files copied into DIR first, ;-separated>
#     -DGOT=<file to compare: "stdout", "stdout+stderr" or a file in DIR>
#     -DEXPECTED=<file> -DCMP=<cmpnum exe> [-DATOL=..] [-DRTOL=..]
#     (without EXPECTED only the exit status is checked: give STATUS)
#     [-DPRE=<exe|arg|..: a program to run first in DIR>]
#     [-DPRE_STATUS=<allowed exit status of PRE, "|"-separated; default 0>]
#     [-DMKDIR=<subdirectories of DIR to create, ;-separated>]
#     [-DRENAME=<old=new;..: files of DIR renamed after PRE>]
#     [-DENVSET=<N=V;..>]
#     [-DMESSAGE=<regex the program's stderr must match>]
#     -P run_compare.cmake
# The exit status must be 0 unless -DSTATUS=<n> gives the allowed values
# (several separated by "|").  A report of AddressSanitizer,
# UndefinedBehaviorSanitizer or MemorySanitizer in the output fails the
# test whatever the status: a sanitizer that does not abort exits with
# 1, which some tests expect.  MemorySanitizer also ends a crash or an
# oversized allocation with status 1 ("ERROR: MemorySanitizer"), which a
# test of a damaged file would take for a rejection.
cmake_policy(SET CMP0057 NEW)	# if(... IN_LIST ...)
set(SANITIZER_REPORT
  "ERROR: AddressSanitizer|runtime error:|ERROR: LeakSanitizer|WARNING: MemorySanitizer|ERROR: MemorySanitizer")
if(NOT DEFINED STATUS)
  set(STATUS 0)
endif()
file(REMOVE_RECURSE "${DIR}")
file(MAKE_DIRECTORY "${DIR}")
foreach(f ${DATA})
  file(COPY "${f}" DESTINATION "${DIR}")
endforeach()
foreach(ev ${ENVSET})
  string(REGEX MATCH "^([^=]+)=(.*)$" m "${ev}")
  set(ENV{${CMAKE_MATCH_1}} "${CMAKE_MATCH_2}")
endforeach()
foreach(d ${MKDIR})
  file(MAKE_DIRECTORY "${DIR}/${d}")
endforeach()
# The program run first must succeed too: a failure there would show only
# as a later difference.
if(PRE)
  string(REPLACE "|" ";" PRE "${PRE}")
  execute_process(COMMAND ${PRE} WORKING_DIRECTORY "${DIR}"
    OUTPUT_FILE "${DIR}/pre.out" ERROR_FILE "${DIR}/pre.err"
    RESULT_VARIABLE prc)
  if(NOT DEFINED PRE_STATUS)
    set(PRE_STATUS 0)
  endif()
  string(REPLACE "|" ";" pre_allowed "${PRE_STATUS}")
  set(pretext "")
  foreach(f "${DIR}/pre.out" "${DIR}/pre.err")
    if(EXISTS "${f}")
      file(READ "${f}" t)
      string(APPEND pretext "${t}")
    endif()
  endforeach()
  if(NOT prc IN_LIST pre_allowed OR pretext MATCHES "${SANITIZER_REPORT}")
    message(FATAL_ERROR "the program run first (${PRE}) ended with "
      "status ${prc} (allowed: ${PRE_STATUS}) or reported a sanitizer "
      "error:\n${pretext}")
  endif()
endif()
foreach(r ${RENAME})
  string(REGEX MATCH "^([^=]+)=(.*)$" m "${r}")
  file(RENAME "${DIR}/${CMAKE_MATCH_1}" "${DIR}/${CMAKE_MATCH_2}")
endforeach()
set(out "${DIR}/stdout.txt")
if(GOT STREQUAL "stdout+stderr")
  execute_process(COMMAND "${PROG}" ${ARGS} WORKING_DIRECTORY "${DIR}"
    OUTPUT_FILE "${out}" ERROR_FILE "${out}" RESULT_VARIABLE rc)
  set(got "${out}")
else()
  execute_process(COMMAND "${PROG}" ${ARGS} WORKING_DIRECTORY "${DIR}"
    OUTPUT_FILE "${out}" ERROR_FILE "${DIR}/stderr.txt" RESULT_VARIABLE rc)
  if(GOT STREQUAL "stdout")
    set(got "${out}")
  else()
    set(got "${DIR}/${GOT}")
  endif()
endif()
set(errtext "")
foreach(f "${out}" "${DIR}/stderr.txt")
  if(EXISTS "${f}")
    file(READ "${f}" t)
    string(APPEND errtext "${t}")
  endif()
endforeach()
if(errtext MATCHES "${SANITIZER_REPORT}")
  message(FATAL_ERROR "sanitizer report (exit status ${rc}):\n${errtext}")
endif()
string(REPLACE "|" ";" allowed "${STATUS}")
if(NOT rc IN_LIST allowed)
  message(FATAL_ERROR "exit status ${rc}, expected ${STATUS}\n${errtext}")
endif()
if(DEFINED MESSAGE AND NOT errtext MATCHES "${MESSAGE}")
  message(FATAL_ERROR "no message matching '${MESSAGE}' (exit status ${rc})")
endif()
if(NOT EXPECTED)
  return()
endif()
if(NOT EXISTS "${got}")
  message(FATAL_ERROR "${got} was not written (exit status ${rc})")
endif()
if(NOT DEFINED ATOL)
  set(ATOL 0)
endif()
if(NOT DEFINED RTOL)
  set(RTOL 0)
endif()
execute_process(COMMAND "${CMP}" "${EXPECTED}" "${got}" ${ATOL} ${RTOL}
  RESULT_VARIABLE crc OUTPUT_VARIABLE cout ERROR_VARIABLE cout)
message("${cout}")
if(NOT crc EQUAL 0)
  message(FATAL_ERROR "${got} differs from ${EXPECTED}")
endif()
