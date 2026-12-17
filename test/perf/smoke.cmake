# Smoke test of aslperf (CMakeLists.txt): run every op of OPS once, with
# one batch of one call, and check the output (README.md, "Output"):
# - the program ends with status 0 and its last line is "DONE rc=0";
# - every line is a PERF, MEM, OP, CHECK or DONE line with all its keys;
# - every CHECK line (two paths of one result) has rdiff at most 1e-10
#   (with -DSTRICT=OFF a larger one is only reported);
# - the MEM phases are start, read and end, in this order;
# - each requested op printed its OP line (o, g without an objective,
#   c, j, i, d without constraints, x, w without both print none), and
#   h with pfgh and ihd_limit > 0 its CHECK line, in the order of OPS;
# - nerror is 0 on every OP line.
# With -DREJECT=1 the driver must refuse the reader or ops instead: exit
# status 2, a "not supported" message and no DONE line.
# cmake -DEXE=<aslperf-lib> -DSTUB=<fixture> -DREADER=<reader>
#       -DOPS=<letters> -DTHREADS=<n> [-DSPHTH=<n>] [-DSTRICT=ON]
#       [-DREJECT=1]
# SPHTH: ASLPERF_SPHES_THREADS (threads of sphes and sphsetup).
#       -P smoke.cmake

# Policies of CMake 3.13 for this -P script: without them CMake 3.x uses
# the OLD CMP0054, under which the quoted "c" in if(c STREQUAL "c")
# names the loop variable c and every letter matches (CMake 4 has no
# OLD policies, so the script passed there).
cmake_minimum_required(VERSION 3.13)

if(NOT SPHTH)
  set(SPHTH 0)
endif()
set(ENV{ASLPERF_SPHES_THREADS} ${SPHTH})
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
  " threads=${THREADS} sph_opts=[0-9]+ ihd=-?[0-9]+"
  " sphes_threads=${SPHTH}$")
string(CONCAT re_mem "^MEM phase=([a-z]+) peak_rss_mb=${num}"
  " peak_commit_mb=${num} private_mb=${num} heap_live_mb=${num}"
  " asl_m1_bytes=-?[0-9]+$")
string(CONCAT re_op "^OP op=([a-z]+) reps=[0-9]+ batches=[0-9]+"
  " min_us=${num} med_us=${num} max_us=${num} cpu_per_wall=${num}"
  " nerror=([-0-9]+) checksum=[-+0-9.eE]+$")
string(CONCAT re_hvinit "^OP op=hvinit reps=1 batches=[0-9]+"
  " min_us=${num} med_us=${num} max_us=${num}$")
string(CONCAT re_setup "^OP op=sphsetup reps=1 batches=[0-9]+"
  " min_us=${num} med_us=${num} max_us=${num} sph_nz=[0-9]+$")
string(CONCAT re_check "^CHECK name=([a-z0-9_]+) ihd=[0-9]+"
  " stored=[-+0-9.eE]+ ihd0=[-+0-9.eE]+ rdiff=([-+0-9.eE]+)$")
# rdiff printed with %.3g: 0 or below 1e-10
set(re_small "^(0|[0-9.]+e-(1[0-9]|[2-9][0-9]|[0-9][0-9][0-9]))$")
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
    string(REGEX MATCH "ihd=(-?[0-9]+) " ihd "${l}")
    set(ihd ${CMAKE_MATCH_1})
  elseif(l MATCHES "${re_mem}")
    list(APPEND phases ${CMAKE_MATCH_1})
  elseif(l MATCHES "${re_op}")
    list(APPEND ops ${CMAKE_MATCH_1})
    if(NOT CMAKE_MATCH_2 EQUAL 0)
      message(FATAL_ERROR "nerror is not 0: ${l}")
    endif()
  elseif(l MATCHES "${re_hvinit}")
    list(APPEND ops hvinit)
  elseif(l MATCHES "${re_setup}")
    list(APPEND ops sphsetup)
  elseif(l MATCHES "${re_check}")
    list(APPEND ops ${CMAKE_MATCH_1})
    if(NOT CMAKE_MATCH_2 MATCHES "${re_small}")
      if(STRICT)
        message(FATAL_ERROR "paths differ: ${l}")
      endif()
      message(WARNING "paths differ: ${l}")
    endif()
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
  elseif(c STREQUAL "h" AND READER STREQUAL "pfgh" AND ihd GREATER 0)
    list(APPEND want hvinit hvcomp hvcomp_ihd0)
  elseif(c STREQUAL "h" AND READER STREQUAL "pfgh")
    list(APPEND want hvinit hvcomp)
  elseif(c STREQUAL "h")
    list(APPEND want hvcomp)
  elseif(c STREQUAL "s")
    list(APPEND want sphes)
  elseif(c STREQUAL "S")
    list(APPEND want sphsetup)
  elseif(c STREQUAL "i" AND ncon GREATER 0)
    list(APPEND want conival)
  elseif(c STREQUAL "d" AND ncon GREATER 0)
    list(APPEND want congrd)
  elseif(c STREQUAL "x" AND (ncon GREATER 0 OR nobj GREATER 0))
    list(APPEND want cached)
  elseif(c STREQUAL "w" AND (ncon GREATER 0 OR nobj GREATER 0))
    list(APPEND want noderiv)
  elseif(c STREQUAL "I")
    list(APPEND want ipopt)
  elseif(c STREQUAL "K")
    list(APPEND want knitro)
  endif()
endforeach()
if(OPS MATCHES "r")
  list(APPEND want read)
endif()
if(NOT ops STREQUAL want)
  message(FATAL_ERROR "ops \"${ops}\", expected \"${want}\"\n${out}")
endif()
message(STATUS "aslperf output parsed: ${ops}")
