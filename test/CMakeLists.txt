# Numerical regression tests: every reader of both libraries must give
# derivatives consistent with finite differences and values that agree
# with the other readers, on small .nl fixtures (see README.md).

set(ASL_TEST_NL_DIR ${CMAKE_CURRENT_SOURCE_DIR}/nl)
set(ASL_TEST_OUT_DIR ${CMAKE_CURRENT_BINARY_DIR}/out)
file(MAKE_DIRECTORY ${ASL_TEST_OUT_DIR})

# Checker executables and the readers each library provides.
set(ASL_TEST_CONFIGS)
function(aslTestChecker name lib source)
  add_executable(${name} ${source})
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
  aslTestChecker(evalagain-asl2 asl2 evalagain.c EVALAGAIN_ASL2)
  list(APPEND ASL_TEST_CONFIGS asl2:fg asl2:pfgh)
endif()

# One test per fixture, reader and point.  The first configuration writes
# the reference values the others are compared with.  A fixture with a
# "<fixture>.err" file is also evaluated exactly at its start point
# ("0e"), where the routines listed there must report an error.
function(aslDerivTests fixture)
  set(points 0v 1v 1g)
  if(EXISTS ${ASL_TEST_NL_DIR}/${fixture}.err)
    list(APPEND points 0e)
  endif()
  foreach(point ${points})
    string(SUBSTRING ${point} 0 1 seed)
    string(SUBSTRING ${point} 1 1 order)
    set(refname)
    foreach(config ${ASL_TEST_CONFIGS})
      string(REPLACE ":" ";" parts ${config})
      list(GET parts 0 lib)
      list(GET parts 1 reader)
      set(name deriv.${fixture}.${lib}-${reader}.${point})
      set(dumpfile ${ASL_TEST_OUT_DIR}/${fixture}.${lib}-${reader}.${point})
      if(refname)
        add_test(NAME ${name} COMMAND derivcheck-${lib}
          ${ASL_TEST_NL_DIR}/${fixture} ${reader} ${seed} ${order}
          ${dumpfile} ${reffile})
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED ${refname})
      else()
        add_test(NAME ${name} COMMAND derivcheck-${lib}
          ${ASL_TEST_NL_DIR}/${fixture} ${reader} ${seed} ${order} ${dumpfile})
        set(refname ref.${fixture}.${point})
        set(reffile ${dumpfile})
        set_tests_properties(${name} PROPERTIES FIXTURES_SETUP ${refname})
      endif()
    endforeach()
  endforeach()
endfunction()

# One Hessian-vector product at each point of a sequence (pfgh_read): a
# product computed with the Hessian of an earlier point is a mismatch.
# Modes: see hvseq.c; all of them for both libraries.  Modes q Q r R y Y i I
# (first calls, no pass that finds the points with evaluation errors) are
# not run for fixtures named skip*, which have such points.
function(aslHvSeqTests fixture)
  foreach(lib asl asl2)
    if(TARGET hvseq-${lib})
      add_test(NAME hvseq.${fixture}.${lib}-pfgh COMMAND hvseq-${lib}
        ${ASL_TEST_NL_DIR}/${fixture})
      set(modes z d s D S m o h F G)
      if(NOT fixture MATCHES "^skip")
        list(APPEND modes q Q r R y Y i I)
      endif()
      foreach(mode ${modes})
        add_test(NAME hvseq.${fixture}.${lib}-pfgh-${mode} COMMAND hvseq-${lib}
          ${ASL_TEST_NL_DIR}/${fixture} 12 ${mode})
      endforeach()
    endif()
  endforeach()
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

# A reader must reject (or accept) a fixture when asked only to read it.
function(aslReadTest fixture lib reader expectation)
  set(name read.${fixture}.${lib}-${reader})
  add_test(NAME ${name} COMMAND derivcheck-${lib}
    ${ASL_TEST_NL_DIR}/${fixture} ${reader} 0 r)
  set_tests_properties(${name} PROPERTIES
    PASS_REGULAR_EXPRESSION "${expectation}")
endfunction()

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
    foreach(lib asl asl2)	# sphes setting up inside the call
      if(TARGET sphcheck-${lib})
        add_test(NAME sphes1.${fixture}.${lib}-pfgh COMMAND sphcheck-${lib}
          ${ASL_TEST_NL_DIR}/${fixture})
      endif()
    endforeach()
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
