# Smoke test of aslperf (CMakeLists.txt): run every op of OPS once, with
# one batch of one call, and check the output (README.md, "Output"):
# - the program ends with status 0 and its last line is "DONE rc=0";
# - every line is a PERF, MEM, OP or DONE line with all its keys;
# - the MEM phases are start, read and end, in this order;
# - each requested op printed its OP line (o, g without an objective and
#   c, j without constraints print none), in the order of OPS;
# - nerror is 0 on every OP line.
# With -DREJECT=1 the driver must refuse the reader or ops instead: exit
# status 2, a "not supported" message and no DONE line.
# cmake -DEXE=<aslperf-lib> -DSTUB=<fixture> -DREADER=<reader>
#       -DOPS=<letters> -DTHREADS=<n> [-DREJECT=1] -P smoke.cmake

execute_process(COMMAND ${EXE} ${STUB} ${READER} ${OPS} 1 0 ${THREADS}
  RESULT_VARIABLE rc OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(REJECT)
  if(NOT rc EQUAL 2 OR NOT err MATCHES "not supported" OR
     out MATCHES "DONE")
    message(FATAL_ERROR "not rejected: status ${rc}\n${out}${err}")
  endif()
  message(STATUS "aslperf rejected ${READER} ${OPS}: ${err}")
  return()
endif()
if(NOT rc EQUAL 0)
  message(FATAL_ERROR "exit status ${rc}\n${out}${err}")
endif()

set(num "-?[0-9.]+")
string(CONCAT re_perf "^PERF platform=[a-z]+ lib=asl2? reader=${READER}"
  " nvar=([0-9]+) ncon=([0-9]+) nobj=([0-9]+) nzc=[0-9]+"
  " threads=${THREADS}$")
string(CONCAT re_mem "^MEM phase=([a-z]+) peak_rss_mb=${num}"
  " peak_commit_mb=${num} private_mb=${num} heap_live_mb=${num}"
  " asl_m1_bytes=-?[0-9]+$")
string(CONCAT re_op "^OP op=([a-z]+) reps=[0-9]+ batches=[0-9]+"
  " min_us=${num} med_us=${num} max_us=${num} cpu_per_wall=${num}"
  " nerror=([-0-9]+) checksum=[-+0-9.eE]+$")
string(CONCAT re_hvinit "^OP op=hvinit reps=1 batches=[0-9]+"
  " min_us=${num} med_us=${num} max_us=${num}$")
string(CONCAT re_read "^OP op=read reps=1 batches=3 min_us=${num}"
  " cpu_s=${num}$")

string(REGEX REPLACE "\r?\n$" "" out "${out}")
string(REGEX REPLACE "\r?\n" ";" lines "${out}")
set(phases)
set(ops)
set(last)
foreach(l IN LISTS lines)
  set(last "${l}")
  if(l MATCHES "${re_perf}")
    set(ncon ${CMAKE_MATCH_2})
    set(nobj ${CMAKE_MATCH_3})
  elseif(l MATCHES "${re_mem}")
    list(APPEND phases ${CMAKE_MATCH_1})
  elseif(l MATCHES "${re_op}")
    list(APPEND ops ${CMAKE_MATCH_1})
    if(NOT CMAKE_MATCH_2 EQUAL 0)
      message(FATAL_ERROR "nerror is not 0: ${l}")
    endif()
  elseif(l MATCHES "${re_hvinit}")
    list(APPEND ops hvinit)
  elseif(l MATCHES "${re_read}")
    list(APPEND ops read)
  elseif(NOT l STREQUAL "DONE rc=0")
    message(FATAL_ERROR "unexpected line: ${l}\n${out}")
  endif()
endforeach()
if(NOT last STREQUAL "DONE rc=0")
  message(FATAL_ERROR "the last line is not \"DONE rc=0\"\n${out}")
endif()
if(NOT DEFINED ncon)
  message(FATAL_ERROR "no PERF line\n${out}")
endif()
if(NOT phases STREQUAL "start;read;end")
  message(FATAL_ERROR "MEM phases \"${phases}\", not start;read;end")
endif()

# expected op names, in the order the driver prints them (read last)
set(want)
string(LENGTH "${OPS}" n)
math(EXPR n "${n} - 1")
foreach(i RANGE ${n})
  string(SUBSTRING "${OPS}" ${i} 1 c)
  if(c STREQUAL "o" AND nobj GREATER 0)
    list(APPEND want objval)
  elseif(c STREQUAL "g" AND nobj GREATER 0)
    list(APPEND want objgrd)
  elseif(c STREQUAL "c" AND ncon GREATER 0)
    list(APPEND want conval)
  elseif(c STREQUAL "j" AND ncon GREATER 0)
    list(APPEND want jacval)
  elseif(c STREQUAL "h" AND READER STREQUAL "pfgh")
    list(APPEND want hvinit hvcomp)
  elseif(c STREQUAL "h")
    list(APPEND want hvcomp)
  elseif(c STREQUAL "s")
    list(APPEND want sphes)
  endif()
endforeach()
if(OPS MATCHES "r")
  list(APPEND want read)
endif()
if(NOT ops STREQUAL want)
  message(FATAL_ERROR "ops \"${ops}\", expected \"${want}\"\n${out}")
endif()
message(STATUS "aslperf output parsed: ${ops}")
