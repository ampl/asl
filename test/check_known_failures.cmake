# Reports the known failures that passed, after a run of the labelled tests:
#   ctest -L known-failure --output-log <log>
#   cmake -DLOG=<log> [-DSTRICT=ON] [-DLIST=<known_failures.txt>]
#     [-DFLAKY=<known_failures_flaky.txt>] -P check_known_failures.cmake
# Prints one summary line, then the tests of LIST that passed: their
# defect is fixed (or the test no longer sees it), so the name must leave
# the list (gen/known_failures.py).  With STRICT, such a pass fails the
# script; without it, each is printed as a warning ("::warning::", which
# continuous integration shows as an annotation) and the script succeeds.
# Never fails the script:
# - a test matched by FLAKY that passed;
# - a test of a multithreaded library ("<lib>-mt-<reader>") that passed
#   while only its library's test is listed: the list names it only when
#   that test passes, so no edit of the list would account for it;
# - a listed test omitted in another configuration, skipped or disabled,
#   or marked "Not Run" because a test it needs failed. Tests with an
#   explicit result line but no outcome are counted separately.
# Always fails the script: a test that is not listed (nor flaky) and ran
# but did not pass.  It is in the log because it needs a fixture whose
# set-up test is listed (test/CMakeLists.txt gives it the label); once
# that set-up test passes, this run is the only one that sees it.
if(NOT LOG)
  message(FATAL_ERROR "usage: cmake -DLOG=<ctest output log> [-DSTRICT=ON] "
    "[-DLIST=..] [-DFLAKY=..] -P check_known_failures.cmake")
endif()
get_filename_component(here "${CMAKE_CURRENT_LIST_FILE}" DIRECTORY)
if(NOT LIST)
  set(LIST "${here}/known_failures.txt")
endif()
if(NOT FLAKY)
  set(FLAKY "${here}/known_failures_flaky.txt")
endif()

file(STRINGS "${LIST}" lines REGEX "^[^#]")
foreach(l IN LISTS lines)
  # Strip a trailing comment and blanks; a pattern that can match an
  # empty string is an error before CMake 4.
  string(REGEX REPLACE "#.*$" "" l "${l}")
  string(STRIP "${l}" l)
  if(l)
    set(_listed_${l} 1)
  endif()
endforeach()
file(STRINGS "${FLAKY}" flaky_lines REGEX "^[^#]")
set(flaky)
foreach(l IN LISTS flaky_lines)
  string(STRIP "${l}" l)
  if(NOT l STREQUAL "")
    list(APPEND flaky "${l}")
  endif()
endforeach()

# One line per test: "Test #<n>: <name> ....***Failed ..." or "... Passed"
# ("***Not Run", "***Exception", "***Timeout").  Only the matches enter
# the list: the rest of a line may hold "[" or ";", which would join or
# split list elements.
file(READ "${LOG}" log)
string(REGEX MATCHALL "Test +#[0-9]+: [^ ]+ [ .]*[*]*[A-Za-z]+" results
  "${log}")
foreach(v nrun nfail nnotrun npass nflaky nmt nnew)
  set(${v} 0)
endforeach()
set(unexpected)
set(mtpassed)
set(newfail)
foreach(r IN LISTS results)
  if(NOT r MATCHES "Test +#[0-9]+: ([^ ]+) [ .]*(\\*\\*\\*)?([A-Za-z]+)")
    continue()
  endif()
  set(name "${CMAKE_MATCH_1}")
  set(result "${CMAKE_MATCH_3}")
  # a test of a multithreaded library shares the entry of its library
  string(REGEX REPLACE "\\.(asl2?)-mt-" ".\\1-" key "${name}")
  set(isflaky)
  foreach(re IN LISTS flaky)
    if(key MATCHES "${re}")
      set(isflaky 1)
      break()
    endif()
  endforeach()
  if(NOT _listed_${name} AND NOT _listed_${key} AND NOT isflaky)
    # a fixture set-up test, or a test labelled through its fixture
    if(NOT result MATCHES "^(Passed|Not|Skipped|Disabled)$")
      math(EXPR nnew "${nnew} + 1")
      list(APPEND newfail "${name}")
    endif()
    continue()
  endif()
  if(result MATCHES "^(Not|Skipped|Disabled)$")
    math(EXPR nnotrun "${nnotrun} + 1")
    continue()
  endif()
  math(EXPR nrun "${nrun} + 1")
  if(NOT result STREQUAL "Passed")
    math(EXPR nfail "${nfail} + 1")
  elseif(isflaky)
    math(EXPR nflaky "${nflaky} + 1")
  elseif(NOT _listed_${name})	# listed through its library's entry only
    math(EXPR nmt "${nmt} + 1")
    list(APPEND mtpassed "${name}")
  else()
    math(EXPR npass "${npass} + 1")
    list(APPEND unexpected "${name}")
  endif()
endforeach()

message("known failures: ${nrun} run, ${nfail} failed as expected, "
  "${nnotrun} not run, ${nflaky} flaky passed, ${nmt} mt passed with "
  "their library's test listed, ${npass} listed passed, ${nnew} unlisted "
  "failed")
if(nnew)
  string(REPLACE ";" "\n  " u "${newfail}")
  message(SEND_ERROR "${nnew} tests not in known_failures.txt failed "
    "(labelled through a fixture whose set-up test is listed):\n  ${u}")
endif()
if(nmt)
  string(REPLACE ";" "\n  " u "${mtpassed}")
  message("passed, but their library's test is listed (not an error):"
    "\n  ${u}")
endif()
if(npass)
  string(REPLACE ";" "\n  " u "${unexpected}")
  if(STRICT)
    message(FATAL_ERROR "${npass} tests of known_failures.txt passed; "
      "remove them from the list:\n  ${u}")
  endif()
  foreach(t IN LISTS unexpected)
    execute_process(COMMAND ${CMAKE_COMMAND} -E echo
      "::warning::known failure passed here: ${t}")
  endforeach()
  message("${npass} tests of known_failures.txt passed (not checked "
    "strictly in this configuration):\n  ${u}")
endif()
