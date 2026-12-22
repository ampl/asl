# Solver services (svccheck.c): option processing, names, incoming
# suffixes, the .sol file written by write_sol and read by read_sol.
#
# Names and incoming suffixes are compared with listings AMPL wrote with
# the model (nl/*.names, *.nonames, *.suf, *.sufall; gen/gen_fixtures.py).
# The option and solution outputs in expected/ record the library's
# present behaviour; README.md says how each was checked.

set(SVC_NL ${CMAKE_CURRENT_SOURCE_DIR}/nl)
set(SVC_NLB ${CMAKE_CURRENT_SOURCE_DIR}/nlb)
set(SVC_EXP ${CMAKE_CURRENT_SOURCE_DIR}/expected)
set(SVC_OUT ${CMAKE_CURRENT_BINARY_DIR}/run)
set(RUN_COMPARE ${CMAKE_CURRENT_SOURCE_DIR}/../run_compare.cmake)

if(BUILD_ASL_LIB)
  aslTestChecker(svccheck-asl asl ../svccheck.c)
endif()
if(BUILD_ASL2_LIB)
  aslTestChecker(svccheck-asl2 asl2 ../svccheck.c DERIVCHECK_ASL2)
endif()

# aslSvcTest(<name> <lib> <got> <expected> ARGS .. DATA ..
#   [ENVSET N=V..] [STATUS n])
# Runs svccheck-<lib> with ARGS in a scratch directory holding DATA and
# compares <got> ("stdout", "stdout+stderr" or a file) with <expected>.
function(aslSvcTest name lib got expected)
  aslSvcTestProg(${name} svccheck-${lib} ${got} ${expected} ${ARGN})
endfunction()

function(aslSvcTestProg name prog got expected)
  cmake_parse_arguments(T "" "STATUS" "ARGS;DATA;ENVSET" ${ARGN})
  set(status)
  if(DEFINED T_STATUS)
    set(status -DSTATUS=${T_STATUS})
  endif()
  add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
    -DPROG=$<TARGET_FILE:${prog}> "-DARGS=${T_ARGS}"
    -DDIR=${SVC_OUT}/${name} "-DDATA=${T_DATA}" "-DENVSET=${T_ENVSET}"
    -DGOT=${got} -DEXPECTED=${expected} ${status}
    -DCMP=$<TARGET_FILE:cmpnum> -P ${RUN_COMPARE})
endfunction()

# Names and incoming suffixes, for every reader, text and binary files.
function(aslSvcReadTests fixture lib reader)
  set(text ${SVC_NL}/${fixture}.nl ${SVC_NL}/${fixture}.row
    ${SVC_NL}/${fixture}.col)
  set(bin ${SVC_NLB}/${fixture}.nl ${SVC_NLB}/${fixture}.row
    ${SVC_NLB}/${fixture}.col)
  set(id ${fixture}.${lib}-${reader})
  set(exp ${SVC_NL}/${fixture})
  aslSvcTest(names.${id} ${lib} stdout ${exp}.names
    ARGS ${reader} ${fixture} parts=2 DATA ${text})
  aslSvcTest(names.${id}.norowcol ${lib} stdout ${exp}.nonames
    ARGS ${reader} ${fixture} parts=2 DATA ${SVC_NL}/${fixture}.nl)
  aslSvcTest(names.${id}.binary ${lib} stdout ${exp}.names
    ARGS ${reader} ${fixture} parts=2 DATA ${bin})
  aslSvcTest(suffix.${id} ${lib} stdout ${exp}.suf
    ARGS ${reader} ${fixture} parts=4 DATA ${text})
  aslSvcTest(suffix.${id}.keepall ${lib} stdout ${exp}.sufall
    ARGS ${reader} ${fixture} parts=4 keepall DATA ${text})
  aslSvcTest(suffix.${id}.binary ${lib} stdout ${exp}.suf
    ARGS ${reader} ${fixture} parts=4 DATA ${bin})
endfunction()

# f_read takes linear models only (svc_lin, svc_sos).
set(SVC_READERS asl:fg asl:fgh asl:pfgh asl2:fg asl2:pfgh)
file(GLOB SVC_FIXTURES RELATIVE ${SVC_NL} ${SVC_NL}/*.nl)
foreach(file ${SVC_FIXTURES})
  string(REGEX REPLACE "\\.nl$" "" fixture ${file})
  set(readers ${SVC_READERS})
  if(fixture MATCHES "^svc_(lin|sos)$")
    list(APPEND readers asl:f asl2:f)
  endif()
  foreach(config ${readers})
    string(REPLACE ":" ";" parts ${config})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    if(TARGET svccheck-${lib})
      aslSvcReadTests(${fixture} ${lib} ${reader})
    endif()
  endforeach()
endforeach()

# Options and solutions: one reader suffices (the code is shared), both
# libraries.
set(SUF ${SVC_NL}/svc_suf.nl ${SVC_NL}/svc_suf.row ${SVC_NL}/svc_suf.col)
set(SUFB ${SVC_NLB}/svc_suf.nl ${SVC_NLB}/svc_suf.row
  ${SVC_NLB}/svc_suf.col)
foreach(lib asl asl2)
  if(NOT TARGET svccheck-${lib})
    continue()
  endif()
  # Option values: defaults; every keyword function; the environment
  # variable read first, the command line after it; errors.
  aslSvcTest(option.defaults.${lib} ${lib} stdout
    ${SVC_EXP}/opt_defaults.out ARGS jac svc_suf parts=1 DATA ${SUF})
  aslSvcTest(option.kinds.${lib} ${lib} stdout ${SVC_EXP}/opt_kinds.out
    ARGS jac svc_suf cval=abc dkn dval=2.5e-3 fval=12 ikn ival=-7 k1
    "lval 123456789" objno=2 wantsol=9 parts=1 DATA ${SUF})
  aslSvcTest(option.env.${lib} ${lib} stdout ${SVC_EXP}/opt_env.out
    ARGS jac svc_suf ival=6 parts=1 DATA ${SUF}
    ENVSET "svccheck_options=ival=5 dval 3  cval=env")
  aslSvcTest(option.badvalue.${lib} ${lib} stdout+stderr
    ${SVC_EXP}/opt_badvalue.out ARGS jac svc_suf ival=1x parts=1
    DATA ${SUF} STATUS 1)
  aslSvcTest(option.unknown.${lib} ${lib} stdout+stderr
    ${SVC_EXP}/opt_unknown.out ARGS jac svc_suf nosuch=1 parts=1
    DATA ${SUF} STATUS 1)
  aslSvcTest(option.case.${lib} ${lib} stdout ${SVC_EXP}/opt_case.out
    ARGS jac svc_suf IVAL=4 parts=1 DATA ${SUF})
  aslSvcTest(option.list.${lib} ${lib} stdout+stderr
    ${SVC_EXP}/opt_list.out ARGS jac -= DATA ${SUF} STATUS 0)
  aslSvcTest(option.usage.${lib} ${lib} stdout+stderr
    ${SVC_EXP}/opt_usage.out ARGS jac -? DATA ${SUF} STATUS 0)
  # Solutions: the .sol file for AMPL (-AMPL), read back by read_sol;
  # with objno and solve_result_num; binary .sol after a binary .nl;
  # the report on stdout without -AMPL (wantsol).
  aslSvcTest(sol.ampl.${lib} ${lib} svc_suf.sol ${SVC_EXP}/svc_suf.sol
    ARGS fg svc_suf -AMPL parts=8 DATA ${SUF})
  aslSvcTest(sol.readback.${lib} ${lib} stdout ${SVC_EXP}/sol_readback.out
    ARGS fg svc_suf -AMPL parts=8 DATA ${SUF})
  aslSvcTest(sol.objno.${lib} ${lib} svc_suf.sol
    ${SVC_EXP}/svc_suf.objno.sol ARGS fg svc_suf -AMPL objno=1
    solve_result_num=103 parts=8 DATA ${SUF})
  aslSvcTest(sol.binary.${lib} ${lib} stdout ${SVC_EXP}/sol_readback.out
    ARGS fg svc_suf -AMPL parts=8 DATA ${SUFB})
  aslSvcTest(sol.wantsol.${lib} ${lib} stdout ${SVC_EXP}/sol_wantsol.out
    ARGS fg svc_suf wantsol=6 parts=8 DATA ${SUF})
endforeach()

# Special ordered sets (suf_sos) with each flag, for f_read and fg_read;
# the solution written after suf_sos removed AMPL's variables and
# constraints of a piecewise-linear term; priorities from $mip_priorities
# (mip_pri): valid names, bad names (the library exits with status 2),
# "!quit", no .col file.
set(SOS ${SVC_NL}/svc_sos.nl ${SVC_NL}/svc_sos.row ${SVC_NL}/svc_sos.col)
foreach(lib asl asl2)
  if(NOT TARGET svccheck-${lib})
    continue()
  endif()
  foreach(reader f fg)
    foreach(flags 0 2 4)
      aslSvcTest(sos.svc_sos.${lib}-${reader}.flags${flags} ${lib} stdout
        ${SVC_EXP}/sos_flags${flags}.out
        ARGS ${reader} svc_sos parts=16 sosflags=${flags} DATA ${SOS})
    endforeach()
  endforeach()
  aslSvcTest(sos.sol.${lib} ${lib} svc_sos.sol ${SVC_EXP}/svc_sos.sol
    ARGS f svc_sos -AMPL parts=24 DATA ${SOS})
  aslSvcTest(priority.ok.${lib} ${lib} stdout ${SVC_EXP}/pri_ok.out
    ARGS f svc_sos parts=32 DATA ${SOS} ENVSET "mip_priorities=n 5")
  aslSvcTest(priority.badname.${lib} ${lib} stdout+stderr
    ${SVC_EXP}/pri_bad.out ARGS f svc_sos parts=32 DATA ${SOS}
    ENVSET "mip_priorities=n 5 y[1] 3 zz 2" STATUS 2)
  aslSvcTest(priority.noquit.${lib} ${lib} stdout+stderr
    ${SVC_EXP}/pri_noquit.out ARGS f svc_sos parts=32 DATA ${SOS}
    ENVSET "mip_priorities=!quit n 5 y[1] 3 zz 2" STATUS 0)
  aslSvcTest(priority.nocol.${lib} ${lib} stdout+stderr
    ${SVC_EXP}/pri_nocol.out ARGS f svc_sos parts=32
    DATA ${SVC_NL}/svc_sos.nl ENVSET "mip_priorities=n 5" STATUS 2)
endforeach()

# Names from .row and .col files with CR LF line ends and with a name
# longer than the line buffer of the readers (namecheck.c; the files and
# the listings of names/ are written by gen/gen_variants.py).
set(SVC_NAMES ${CMAKE_CURRENT_SOURCE_DIR}/names)
foreach(lib asl asl2)
  if(NOT TARGET ${lib})
    continue()
  endif()
  aslTestChecker(namecheck-${lib} ${lib} namecheck.c)
  aslSvcTestProg(names2.plain.${lib} namecheck-${lib} stdout
    ${SVC_NAMES}/plain.names ARGS svc_suf DATA ${SUF})
  aslSvcTestProg(names2.crlf.${lib} namecheck-${lib} stdout
    ${SVC_NAMES}/plain.names ARGS svc_suf DATA ${SVC_NL}/svc_suf.nl
    ${SVC_NAMES}/crlf/svc_suf.row ${SVC_NAMES}/crlf/svc_suf.col)
  aslSvcTestProg(names2.long.${lib} namecheck-${lib} stdout
    ${SVC_NAMES}/long.names ARGS svc_suf DATA ${SVC_NL}/svc_suf.nl
    ${SVC_NAMES}/long/svc_suf.row ${SVC_NAMES}/long/svc_suf.col)
endforeach()

# Command-line switches of getstub and getopts (optcheck.c): the values
# they set against expected/optsw_*.out; switches that end the program
# by their exit status and message.  "-u" lists the imported functions
# only for a program that asks for it (ASL_OI_want_funcadd, first
# argument "funcadd"); otherwise it is an unknown switch.
# aslOptTest(<name> <lib> <status> <message regex or expected file> args..)
function(aslOptTest name lib status expect)
  set(check "-DMESSAGE=${expect}")
  if(EXISTS ${SVC_EXP}/${expect})
    set(check -DEXPECTED=${SVC_EXP}/${expect} -DCMP=$<TARGET_FILE:cmpnum>)
  endif()
  add_test(NAME optsw.${name}.${lib} COMMAND ${CMAKE_COMMAND}
    -DPROG=$<TARGET_FILE:optcheck-${lib}> "-DARGS=${ARGN}"
    -DDIR=${SVC_OUT}/optsw.${name}.${lib} -DGOT=stdout -DSTATUS=${status}
    ${check} -P ${RUN_COMPARE})
endfunction()

foreach(lib asl asl2)
  if(NOT TARGET ${lib})
    continue()
  endif()
  add_executable(optcheck-${lib} optcheck.c
    ${CMAKE_CURRENT_SOURCE_DIR}/../../src/solvers/funcadd0.c)
  target_link_libraries(optcheck-${lib} PRIVATE ${lib})
  if(UNIX)
    target_link_libraries(optcheck-${lib} PRIVATE m dl)
  endif()
  addToASLFolder(tests optcheck-${lib})
  aslOptTest(plain ${lib} 0 optsw_plain.out stub)
  aslOptTest(switches ${lib} 0 optsw_switches.out
    -s -e -osol.out -b bounds.in stub.nl ival=5)
  aslOptTest(separate ${lib} 0 optsw_separate.out -o sol.out -bbounds.in stub)
  aslOptTest(clopt ${lib} 0 optsw_clopt.out -clval 7 stub)
  aslOptTest(clopteq ${lib} 0 optsw_clopt.out -clval=7 stub)
  aslOptTest(dashes ${lib} 0 optsw_dashes.out -- -stub)
  aslOptTest(ampl ${lib} 0 optsw_ampl.out stub -AMPL ival=4)
  aslOptTest(version ${lib} 0 "optcheck 1.0.*ASL2?\\([0-9]+\\)" -v stub)
  aslOptTest(longversion ${lib} 0 "optcheck 1.0.*ASL2?\\([0-9]+\\)"
    --version stub)
  aslOptTest(help ${lib} 0 "usage: optcheck" --help)
  aslOptTest(nostub ${lib} 1 "usage: optcheck")
  aslOptTest(unknown ${lib} 1 "bad option -z" -z stub)
  aslOptTest(u-funcadd ${lib} 0 "Available nonstandard functions"
    funcadd -u stub)
  aslOptTest(u-nofuncadd ${lib} 1 "bad option -u" -u stub)
endforeach()

# The other forms of write_sol (solforms.c): after jac0dim only, without
# primal or dual values, without Option_Info, write_solf_ASL with a file
# name; the file written (expected/solf_<mode>.sol) and, except for the
# named file, what read_sol returns from it (expected/solf_<mode>.out).
foreach(lib asl asl2)
  if(NOT TARGET ${lib})
    continue()
  endif()
  aslTestChecker(solforms-${lib} ${lib} solforms.c)
  foreach(mode jac none x y nooi)
    aslSvcTestProg(solforms.${mode}.${lib} solforms-${lib} svc_suf.sol
      ${SVC_EXP}/solf_${mode}.sol ARGS ${mode} svc_suf DATA ${SUF})
    aslSvcTestProg(solforms.${mode}.${lib}.readback solforms-${lib} stdout
      ${SVC_EXP}/solf_${mode}.out ARGS ${mode} svc_suf DATA ${SUF})
  endforeach()
  aslSvcTestProg(solforms.solf.${lib} solforms-${lib} named.sol
    ${SVC_EXP}/solf_solf.sol ARGS solf svc_suf DATA ${SUF})
endforeach()

# Call sequences of drivers (drvseq.c) against the plain calls: xknowne
# and xknown with xunknown; a read into the caller's A_vals with Fortran
# subscripts, then jacval of the nonlinear rows through n_conjac.
if(BUILD_ASL_LIB)
  aslTestChecker(drvseq-asl asl drvseq.c)
endif()
if(BUILD_ASL2_LIB)
  aslTestChecker(drvseq-asl2 asl2 drvseq.c DERIVCHECK_ASL2)
endif()
set(DRVSEQ_FIXTURES feat/feat_rows feat/feat_int feat/feat_qp
  feat/feat_objs feat/feat_net ops/cmb_nary)
foreach(fx ${DRVSEQ_FIXTURES})
  get_filename_component(area ${fx} DIRECTORY)
  get_filename_component(fixture ${fx} NAME)
  foreach(config ${ASL_TEST_CONFIGS})
    string(REPLACE ":" ";" parts ${config})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    set(modes xknown)
    if(NOT reader STREQUAL "pfgh")  # pfgh_read needs its own Cgrad
      list(APPEND modes avals)
    endif()
    foreach(mode ${modes})
      add_test(NAME drvseq.${fixture}.${lib}-${reader}.${mode}
        COMMAND drvseq-${lib}
        ${CMAKE_CURRENT_SOURCE_DIR}/../${area}/nl/${fixture} ${reader}
        ${mode})
    endforeach()
  endforeach()
endforeach()

# Numbers: g_fmt, g_fmtp, g_fmtop, strtod, Sprintf and Snprintf against
# the C library (numcheck.c checks itself); the text of infinities and NaN.
foreach(lib asl asl2)
  set(def)
  if(lib STREQUAL "asl2")
    set(def DERIVCHECK_ASL2)
  endif()
  if(TARGET ${lib})
    aslTestChecker(numcheck-${lib} ${lib} ../numcheck.c ${def})
    add_test(NAME numbers.${lib} COMMAND numcheck-${lib})
    add_test(NAME numbers.objprec.${lib} COMMAND numcheck-${lib} objprec 5)
    set_tests_properties(numbers.objprec.${lib} PROPERTIES
      ENVIRONMENT objective_precision=5)
    aslSvcTestProg(numbers.special.${lib} numcheck-${lib} stdout
      ${SVC_EXP}/num_special.out ARGS special)
  endif()
endforeach()

# More call sequences of drivers.  Their own fixtures are in drv/
# (models, and nl/ with .row and .col files) and, for the imported
# functions, in ../feat/func; gen/gen_calls.py writes both.
set(DRV_NL ${CMAKE_CURRENT_SOURCE_DIR}/drv/nl)
set(FUNC_NL ${CMAKE_CURRENT_SOURCE_DIR}/../feat/func/nl)
set(FUNC_NLB ${CMAKE_CURRENT_SOURCE_DIR}/../feat/func/nlb)
set(DRV_ERR ${DRV_NL}/drv_err.nl ${DRV_NL}/drv_err.row ${DRV_NL}/drv_err.col)
set(DRV_ERRDV ${DRV_NL}/drv_errdv.nl ${DRV_NL}/drv_errdv.row
  ${DRV_NL}/drv_errdv.col)
set(DRV_ERRWD1 ${DRV_NL}/drv_err_wd1.nl ${DRV_NL}/drv_err_wd1.row
  ${DRV_NL}/drv_err_wd1.col)

# aslDrvRun(<name> <prog> <status> <message regex or ""> ARGS .. DATA ..)
# Runs a checker in a scratch directory holding DATA; the exit status
# and, if given, a message on the error output are checked.
function(aslDrvRun name prog status message)
  cmake_parse_arguments(T "" "" "ARGS;DATA" ${ARGN})
  set(check)
  if(message)
    set(check "-DMESSAGE=${message}")
  endif()
  add_test(NAME ${name} COMMAND ${CMAKE_COMMAND}
    -DPROG=$<TARGET_FILE:${prog}> "-DARGS=${T_ARGS}"
    -DDIR=${SVC_OUT}/${name} "-DDATA=${T_DATA}" -DGOT=stdout
    -DSTATUS=${status} ${check} -P ${RUN_COMPARE})
endfunction()

# xknown again (drvseq.c).  "xknown_ignore": with the library's switch
# that turns xknown off, calls with another array while x is known must
# differ (a check that the switch takes effect), and everything else must
# agree.  fg and pfgh of the solvers library only: solvers2 drops the
# switch at its first evaluation at a new x and then skips the start
# point's common expressions (drvseq.c).  "xknownerr": a start point with evaluation
# errors, in a function (drv_err) and in a defined variable that
# xknowne itself evaluates (drv_errdv).  "twice": the same start points,
# each routine called twice there without xknown.
foreach(config ${ASL_TEST_CONFIGS})
  string(REPLACE ":" ";" parts ${config})
  list(GET parts 0 lib)
  list(GET parts 1 reader)
  if(lib STREQUAL "asl" AND NOT reader STREQUAL "fgh")
    foreach(fx feat/nl/feat_rows ops/nl/cmb_nary)
      get_filename_component(fixture ${fx} NAME)
      add_test(NAME drvseq.${fixture}.${lib}-${reader}.xknown_ignore
        COMMAND drvseq-${lib} ${CMAKE_CURRENT_SOURCE_DIR}/../${fx}
        ${reader} xknown_ignore)
    endforeach()
  endif()
  add_test(NAME drvseq.drv_err.${lib}-${reader}.xknownerr
    COMMAND drvseq-${lib} ${DRV_NL}/drv_err ${reader} xknownerr)
  add_test(NAME drvseq.drv_errdv.${lib}-${reader}.xknownerr
    COMMAND drvseq-${lib} ${DRV_NL}/drv_errdv ${reader} xknownerr E)
  foreach(fx drv_err drv_errdv)
    add_test(NAME drvseq.${fx}.${lib}-${reader}.twice
      COMMAND drvseq-${lib} ${DRV_NL}/${fx} ${reader} twice)
  endforeach()
endforeach()

# Values with want_deriv = 0, then derivatives at the same x (drvseq.c,
# mode "wantderiv"): the ordinary fixtures of ../nl (not those that the
# readers reject or that have errors at the start point) and those of
# the drvseq call sequences above.  At a point with an evaluation error
# the derivative routines are checked one by one.  From drv/: drv_err_wd*
# (a derivative-only error in a defined variable shared by the objective
# and a constraint, by the constraints only (c), by the objectives only
# (o), and beside one the objective uses too (b)); drv_err_wd1 and
# drv_err_wd1o (one in a variable of one constraint, of one objective:
# only that function reports it); drv_cpow_* (a power
# with a constant base, whose partial values with want_deriv = 0 leave
# 0).
file(GLOB WANTDERIV_FIXTURES ${ASL_TEST_NL_DIR}/*.nl)
list(FILTER WANTDERIV_FIXTURES EXCLUDE REGEX
  "/(linvar_range|dvmiss|owner_|sphserr|hes2err|owerr|negbase|skipall)[^/]*$")
foreach(fx ${DRVSEQ_FIXTURES})
  get_filename_component(area ${fx} DIRECTORY)
  get_filename_component(fixture ${fx} NAME)
  list(APPEND WANTDERIV_FIXTURES
    ${CMAKE_CURRENT_SOURCE_DIR}/../${area}/nl/${fixture}.nl)
endforeach()
foreach(fixture drv_err_wd drv_err_wdc drv_err_wdo drv_err_wdb
    drv_err_wd1 drv_err_wd1o
    drv_cpow_obj drv_cpow_con)
  list(APPEND WANTDERIV_FIXTURES ${DRV_NL}/${fixture}.nl)
endforeach()
foreach(file ${WANTDERIV_FIXTURES})
  string(REGEX REPLACE "\\.nl$" "" stub ${file})
  get_filename_component(fixture ${stub} NAME)
  foreach(config ${ASL_TEST_CONFIGS})
    string(REPLACE ":" ";" parts ${config})
    list(GET parts 0 lib)
    list(GET parts 1 reader)
    add_test(NAME drvseq.${fixture}.${lib}-${reader}.wantderiv
      COMMAND drvseq-${lib} ${stub} ${reader} wantderiv)
  endforeach()
endforeach()

# conval of the first row, then conval of both rows with want_deriv = 0,
# which ends at an error in the second row after a constant-base power
# in the first wrote 0 into its partial; jacval and congrd of the first
# row must evaluate it again (drvseq.c, mode "conjac"; drv_err_cpow).
foreach(config ${ASL_TEST_CONFIGS})
  string(REPLACE ":" ";" parts ${config})
  list(GET parts 0 lib)
  list(GET parts 1 reader)
  add_test(NAME drvseq.drv_err_cpow.${lib}-${reader}.conjac
    COMMAND drvseq-${lib} ${DRV_NL}/drv_err_cpow ${reader} conjac)
endforeach()

# Which evaluations the derivative routines of solvers2 fg_read repeat
# after values with want_deriv = 0 (drvseq.c, mode "reuse"): one letter
# per objective, per constraint and per range of shared defined
# variables, 'e' evaluated again (it skipped partials), 'r' reused;
# see the comments in drv/models/drv_reuse*.mod.
if(TARGET drvseq-asl2)
  add_test(NAME drvseq.drv_reuse1.asl2-fg.reuse
    COMMAND drvseq-asl2 ${DRV_NL}/drv_reuse1 fg reuse rre rreer err)
  add_test(NAME drvseq.drv_reuse2.asl2-fg.reuse
    COMMAND drvseq-asl2 ${DRV_NL}/drv_reuse2 fg reuse rr rr ree)
endif()

# Error control (errctl.c): an evaluation error with a null nerror or
# *nerror < 0 and the jump buffers err_jmp1, err_jmp, both; after
# xknown; what a jump leaves behind ("state").  The standard output
# lists the routines that have an error at the start point
# (expected/errctl_<fixture>.out, the same for every reader and case).
# Without a jump buffer the library ends the program with status 1 and
# a message that names the objective or constraint (from the .row file).
foreach(config ${ASL_TEST_CONFIGS})
  string(REPLACE ":" ";" parts ${config})
  list(GET parts 0 lib)
  list(GET parts 1 reader)
  if(NOT TARGET errctl-${lib})
    set(def)
    if(lib STREQUAL "asl2")
      set(def DERIVCHECK_ASL2)
    endif()
    aslTestChecker(errctl-${lib} ${lib} errctl.c ${def})
  endif()
  set(id ${lib}-${reader})
  foreach(case jmp1 jmp both neg xkjmp1 xkjmp state)
    aslSvcTestProg(errctl.drv_err.${id}.${case} errctl-${lib} stdout
      ${SVC_EXP}/errctl_drv_err.out ARGS drv_err ${reader} ${case}
      DATA ${DRV_ERR})
    aslSvcTestProg(errctl.drv_errdv.${id}.${case} errctl-${lib} stdout
      ${SVC_EXP}/errctl_drv_errdv.out ARGS drv_errdv ${reader} ${case}
      DATA ${DRV_ERRDV})
  endforeach()
  aslDrvRun(errctl.drv_err.${id}.exit-objgrd errctl-${lib} 1
    "objective o gradient: can't evaluate sqrt'\\(0\\)"
    ARGS drv_err ${reader} exit objgrd 0 DATA ${DRV_ERR})
  aslDrvRun(errctl.drv_err.${id}.exit-conival errctl-${lib} 1
    "constraint cval function: can't evaluate log\\(0\\)"
    ARGS drv_err ${reader} exit conival 1 DATA ${DRV_ERR})
  aslDrvRun(errctl.drv_errdv.${id}.exitneg-conval errctl-${lib} 1
    "can't evaluate log\\(0\\)"
    ARGS drv_errdv ${reader} exitneg conval 0 DATA ${DRV_ERRDV})
  # the defined variable named by its number in the NL file: fg gave
  # 3 (ncom0 added twice), fgh none
  aslDrvRun(errctl.drv_err_wd1.${id}.exit-congrd errctl-${lib} 1
    "\"var =\" definition 2: can't evaluate sqrt'\\(0\\)"
    ARGS drv_err_wd1 ${reader} exit congrd 0 DATA ${DRV_ERRWD1})
endforeach()

# Objective replacement (objrep.c): the problem read with
# ASL_obj_replace_ineq, ASL_obj_replace_eq or both against the one read
# without; "R" where the flag applies to the model, "N" where it does
# not (the problem must stay as it is).  ".sol": write_sol of the
# reduced problem, read back on the original one.  ".hes" (pfgh): the
# Hessian of the Lagrangian.  drv_objrep_v removes a variable and a
# constraint that are not the last ones; drv_objrep_none has no
# objective that can be replaced.  ".hesobj" (pfgh): the Hessian after
# objval alone at each point, so that the Hessian routine evaluates the
# constraints itself (hvcompe, column by column); drv_err_objrep has an
# evaluation error at its start point in a nonlinear constraint that
# stays, which it must report.
set(OBJREP_CASES feat/nl/feat_objrep:ineq:R feat/nl/feat_objrep:eq:N
  feat/nl/feat_objrep:both:R feat/nl/feat_objrep_eq:eq:R
  feat/nl/feat_objrep_eq:ineq:N feat/nl/feat_objrep_eq:both:R
  svc/drv/nl/drv_objrep_v:ineq:R svc/drv/nl/drv_objrep_v:both:R
  svc/drv/nl/drv_objrep_none:both:N)
foreach(config ${ASL_TEST_CONFIGS})
  string(REPLACE ":" ";" parts ${config})
  list(GET parts 0 lib)
  list(GET parts 1 reader)
  if(NOT TARGET objrep-${lib})
    set(def)
    if(lib STREQUAL "asl2")
      set(def DERIVCHECK_ASL2)
    endif()
    aslTestChecker(objrep-${lib} ${lib} objrep.c ${def})
  endif()
  foreach(case ${OBJREP_CASES})
    string(REPLACE ":" ";" parts ${case})
    list(GET parts 0 fx)
    list(GET parts 1 flags)
    list(GET parts 2 expect)
    get_filename_component(fixture ${fx} NAME)
    set(stub ${CMAKE_CURRENT_SOURCE_DIR}/../../test/${fx})
    set(name objrep.${fixture}.${lib}-${reader}.${flags})
    add_test(NAME ${name} COMMAND objrep-${lib} ${stub} ${reader} ${flags}
      ${expect})
    if(expect STREQUAL "R" AND flags STREQUAL "both")
      aslDrvRun(${name}.sol objrep-${lib} 0 ""
        ARGS ${fixture} ${reader} both R sol DATA ${stub}.nl)
      if(reader STREQUAL "pfgh")
        add_test(NAME ${name}.hes COMMAND objrep-${lib} ${stub} pfgh both R
          hes)
      endif()
    endif()
  endforeach()
  if(reader STREQUAL "pfgh")
    foreach(fx feat/nl/feat_objrep svc/drv/nl/drv_err_objrep)
      get_filename_component(fixture ${fx} NAME)
      add_test(NAME objrep.${fixture}.${lib}-pfgh.ineq.hesobj
        COMMAND objrep-${lib} ${CMAKE_CURRENT_SOURCE_DIR}/../../test/${fx}
        pfgh ineq R hesobj)
    endforeach()
  endif()
endforeach()

# Several workspaces of one problem (ewcheck.c, solvers2): interleaved
# in one thread, on the fixtures with defined variables and Hessian
# funnels (a workspace holds their values), the combinations of ops and
# some of feat; one workspace at an error point beside another.  With
# the multithreaded library also two threads, each with its workspace
# (label mt; not more than two threads).
if(BUILD_ASL2_LIB)
  aslTestChecker(ewcheck-asl2 asl2 ewcheck.c)
  file(GLOB EW_FIXTURES ${ASL_TEST_NL_DIR}/dv*.nl
    ${ASL_TEST_NL_DIR}/funnel*.nl
    ${CMAKE_CURRENT_SOURCE_DIR}/../ops/nl/cmb_*.nl)
  list(FILTER EW_FIXTURES EXCLUDE REGEX "/dvmiss")  # rejected by the readers
  foreach(f feat_objs feat_rows feat_qp)
    list(APPEND EW_FIXTURES ${CMAKE_CURRENT_SOURCE_DIR}/../feat/nl/${f}.nl)
  endforeach()
  set(EW_THREADS)
  if(ASL_TEST_MT AND TARGET asl2-mt AND UNIX)
    find_package(Threads)
    if(Threads_FOUND)
      aslTestChecker(ewcheck-asl2-mt asl2-mt ewcheck.c EWCHECK_THREADS)
      target_link_libraries(ewcheck-asl2-mt PRIVATE Threads::Threads)
      if(APPLE AND TARGET OpenMP::OpenMP_C)  # see ../CMakeLists.txt
        target_link_libraries(ewcheck-asl2-mt PRIVATE OpenMP::OpenMP_C)
      endif()
      set(EW_THREADS 1)
    endif()
  endif()
  foreach(file ${EW_FIXTURES})
    string(REGEX REPLACE "\\.nl$" "" stub ${file})
    get_filename_component(fixture ${stub} NAME)
    foreach(reader fg pfgh)
      add_test(NAME ewcheck.${fixture}.asl2-${reader}.interleave
        COMMAND ewcheck-asl2 ${stub} ${reader} interleave)
      if(EW_THREADS AND fixture MATCHES "^(cmb_|feat_|dvif|funnel)")
        add_test(NAME ewcheck.${fixture}.asl2-mt-${reader}.threads
          COMMAND ewcheck-asl2-mt ${stub} ${reader} threads)
        set_tests_properties(ewcheck.${fixture}.asl2-mt-${reader}.threads
          PROPERTIES LABELS mt PROCESSORS 2)
      endif()
    endforeach()
  endforeach()
  foreach(reader fg pfgh)
    add_test(NAME ewcheck.drv_err.asl2-${reader}.error
      COMMAND ewcheck-asl2 ${DRV_NL}/drv_err ${reader} error)
    add_test(NAME ewcheck.drv_errdv.asl2-${reader}.error
      COMMAND ewcheck-asl2 ${DRV_NL}/drv_errdv ${reader} error)
  endforeach()
endif()

# Imported functions (funccheck.c registers them itself, through the
# funcadd the readers call; no library is loaded).  "eval": values,
# gradients, Jacobian and Hessian-vector products against the twin
# model with the functions written out (<fixture>__eq.nl), and the
# values against AMPL's (<fixture>.exp).  One fixture per kind of
# argument, func_basic with all of them, and its binary file. The
# shifted copies of func_basic and func_two exercise both forms of a
# call in the solvers2 pfgh reader; func_funnel puts calls with
# nonlinear arguments in shared defined variables (Hessian funnels);
# func_noderiv has an argument that varies but has no derivative;
# func_noderiv2 has many such calls, enough for the solvers2 pfgh
# reader to put the derivative flags of the calls in a block of their
# own (see the model).
# func_ind_thermo and func_ind_nested are process models: property
# calls indexed by stage and component in shared defined variables, and
# calls nested in calls with linear defined variables as arguments;
# func_ind_linarg calls with one linear form scaled and shifted.
# Errors a function reports (func_err), and a function nobody provides
# (func_missing): the reader's return value, its exit with status 4 and
# a message, and ASL_allow_missing_funcs (fg only: asl.h documents the
# flag for that reader; the others end the program as without it).
set(FUNC_FIXTURES func_two func_two_s2 func_str func_strexpr
  func_exprarg func_const func_dv func_basic func_basic_s1 func_basic_s2
  func_funnel func_noderiv func_noderiv2 func_ind_thermo func_ind_nested
  func_ind_linarg)
foreach(config ${ASL_TEST_CONFIGS})
  string(REPLACE ":" ";" parts ${config})
  list(GET parts 0 lib)
  list(GET parts 1 reader)
  if(NOT TARGET funccheck-${lib})
    set(def)
    if(lib STREQUAL "asl2")
      set(def DERIVCHECK_ASL2)
    endif()
    aslTestChecker(funccheck-${lib} ${lib} funccheck.c ${def})
  endif()
  set(id ${lib}-${reader})
  foreach(fixture ${FUNC_FIXTURES})
    add_test(NAME func.${fixture}.${id} COMMAND funccheck-${lib}
      ${FUNC_NL}/${fixture} ${reader} eval ${FUNC_NL}/${fixture}__eq
      ${FUNC_NL}/${fixture}.exp)
  endforeach()
  add_test(NAME func.func_basic.${id}.binary COMMAND funccheck-${lib}
    ${FUNC_NLB}/func_basic ${reader} eval ${FUNC_NL}/func_basic__eq
    ${FUNC_NL}/func_basic.exp)
  add_test(NAME func.func_err.${id} COMMAND funccheck-${lib}
    ${FUNC_NL}/func_err ${reader} err)
  aslDrvRun(func.func_err.${id}.exit funccheck-${lib} 1
    "Error in function fval:.*fval: negative argument"
    ARGS func_err ${reader} errexit DATA ${FUNC_NL}/func_err.nl)
  add_test(NAME func.func_missing.${id}.readerr COMMAND funccheck-${lib}
    ${FUNC_NL}/func_missing ${reader} missing)
  if(reader STREQUAL "fg")
    add_test(NAME func.func_missing.${id}.allow COMMAND funccheck-${lib}
      ${FUNC_NL}/func_missing ${reader} missingok)
  endif()
  aslDrvRun(func.func_missing.${id}.exit funccheck-${lib} 4
    "function nosuch not available"
    ARGS func_missing ${reader} missingexit DATA ${FUNC_NL}/func_missing.nl)
endforeach()

# An evaluation error at a point, then more calls at that point
# (erragain.c): every call there must report it, also after another
# routine met it and after a visit to a point without errors, where the
# results must be those of a new copy of the problem.  drv_errdv: the
# error is in a defined variable shared by an objective and a
# constraint (every entry point meets it); drv_err: in the bodies
# (objective o: sqrt' and sqrt" at 0, constraint cval: log at 0), which
# objval of objective 0 and xknowne itself do not meet.  objval,
# conval, objgrd and jacval run only where drvseq ("twice") and errctl
# do not: with qp_read of the solvers library (in solvers2 it is
# fg_read) and, with the multithreaded solvers2 library, with a second
# workspace that evaluates the other point between the calls ("ws2").
# aslErrAgainTests(<lib> <reader> <entries> [ws2])
function(aslErrAgainTests lib reader entries)
  foreach(fx drv_errdv drv_err)
    foreach(e ${entries})
      if((e MATCHES "^hv" AND reader MATCHES "^(fg|qp)$")
          OR (e MATCHES "^(sphes|fullhes)$" AND NOT reader STREQUAL "pfgh")
          OR (fx STREQUAL "drv_err" AND e MATCHES "^(objval|xknowne)$"))
        continue()
      endif()
      set(name erragain.${fx}.${lib}-${reader}.${e})
      if(ARGN)
        set(name ${name}.ws2)
      endif()
      add_test(NAME ${name} COMMAND erragain-${lib} ${DRV_NL}/${fx}
        ${reader} ${e} ${ARGN})
      if(ARGN)
        set_tests_properties(${name} PROPERTIES LABELS mt)
      endif()
    endforeach()
  endforeach()
endfunction()

# The nerror routines with an option (pfgh): "xk", xknowne before the
# routine (drv_err: xknowne itself meets no error), after which x must
# stay known; "objrep", the routines of objective replacement.
# aslErrAgainOptTests(<lib> <fixture> <entries> <option>)
function(aslErrAgainOptTests lib fx entries opt)
  foreach(e ${entries})
    add_test(NAME erragain.${fx}.${lib}-pfgh.${e}.${opt}
      COMMAND erragain-${lib} ${DRV_NL}/${fx} pfgh ${e} ${opt})
  endforeach()
endfunction()

set(ERRAGAIN_HES xknowne hvcomp hvcompd sphes fullhes)
set(ERRAGAIN_ALL objval conval objgrd jacval ${ERRAGAIN_HES})
# The Hessian routines with nerror (pfgh): after the error they report,
# objval and conval at another point without xknown must evaluate there.
# drv_err_wd (every reader): a derivative-only error (sqrt' at 0 in a
# shared defined variable) after values computed with want_deriv = 0
# must be reported by objgrd, congrd and jacval; ".xk": all of it after
# xknowne, so that the last row the values handled is a linear one;
# ".xk0": want_deriv = 0 already at xknowne.
set(ERRAGAIN_NERR sphese fullhese duthese hvinite hvcompe hvcompde hvcompse)
if(BUILD_ASL_LIB)
  aslTestChecker(erragain-asl asl erragain.c)
  aslErrAgainTests(asl qp "${ERRAGAIN_ALL}")
endif()
if(BUILD_ASL2_LIB)
  aslTestChecker(erragain-asl2 asl2 erragain.c DERIVCHECK_ASL2)
endif()
foreach(config ${ASL_TEST_CONFIGS})
  string(REPLACE ":" ";" parts ${config})
  list(GET parts 0 lib)
  list(GET parts 1 reader)
  aslErrAgainTests(${lib} ${reader} "${ERRAGAIN_HES}")
  if(reader STREQUAL "pfgh")
    aslErrAgainTests(${lib} ${reader} "${ERRAGAIN_NERR}")
    aslErrAgainOptTests(${lib} drv_err "${ERRAGAIN_NERR}" xk)
    aslErrAgainOptTests(${lib} drv_err_objrep "${ERRAGAIN_NERR}" objrep)
  endif()
  foreach(e wdobjgrd wdcongrd wdjacval)
    set(name erragain.drv_err_wd.${lib}-${reader}.${e})
    add_test(NAME ${name} COMMAND erragain-${lib} ${DRV_NL}/drv_err_wd
      ${reader} ${e})
    add_test(NAME ${name}.xk COMMAND erragain-${lib} ${DRV_NL}/drv_err_wd
      ${reader} ${e} xk)
    add_test(NAME ${name}.xk0 COMMAND erragain-${lib} ${DRV_NL}/drv_err_wd
      ${reader} ${e} xk0)
  endforeach()
endforeach()
if(ASL_TEST_MT AND TARGET asl2-mt AND BUILD_ASL2_LIB)
  aslTestChecker(erragain-asl2-mt asl2-mt erragain.c DERIVCHECK_ASL2)
  if(APPLE AND TARGET OpenMP::OpenMP_C)  # see ../CMakeLists.txt
    target_link_libraries(erragain-asl2-mt PRIVATE OpenMP::OpenMP_C)
  endif()
  foreach(reader fg pfgh)
    aslErrAgainTests(asl2-mt ${reader} "${ERRAGAIN_ALL}" ws2)
  endforeach()
endif()

get_property(svc_tests DIRECTORY PROPERTY TESTS)
set_property(TEST ${svc_tests} APPEND PROPERTY LABELS svc)

aslKnownFailureLabels()
