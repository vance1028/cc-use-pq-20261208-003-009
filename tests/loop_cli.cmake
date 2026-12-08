# End-to-end loop workload: full cycle, stop at the pump-stop phase, resume
# from the checkpoint (which now carries the whole solid+fluid state), and
# compare every bundle member byte-for-byte. Then cross-audit the CSV reports
# with the independent Python checker when an interpreter is available.
cmake_minimum_required(VERSION 3.16)
if(NOT DEFINED PROGRAM OR NOT DEFINED CASE OR NOT DEFINED ROOT)
    message(FATAL_ERROR "PROGRAM, CASE and ROOT are required")
endif()
if(NOT DEFINED TOOLS_DIR)
    set(TOOLS_DIR "${CMAKE_CURRENT_LIST_DIR}/../tools")
endif()
file(REMOVE_RECURSE "${ROOT}")
file(MAKE_DIRECTORY "${ROOT}")

function(run_loop output args)
    execute_process(COMMAND "${PROGRAM}" "${CASE}" --output "${output}" ${args}
        RESULT_VARIABLE code OUTPUT_VARIABLE result ERROR_VARIABLE failure)
    if(NOT code EQUAL 0)
        message(FATAL_ERROR "loop replay failed for ${output}:\n${failure}\n${result}")
    endif()
    set(loop_stdout "${result}" PARENT_SCOPE)
endfunction()

run_loop("${ROOT}/direct" "")
if(NOT loop_stdout MATCHES "completed_phases=4 time_ms=13000 cells=72")
    message(FATAL_ERROR "unexpected full loop result: ${loop_stdout}")
endif()

run_loop("${ROOT}/partial" "--stop-after;stopped")
if(NOT loop_stdout MATCHES "completed_phases=2 time_ms=7000")
    message(FATAL_ERROR "unexpected stopped boundary: ${loop_stdout}")
endif()

run_loop("${ROOT}/resumed" "--resume;${ROOT}/partial/checkpoint.txt")
if(NOT loop_stdout MATCHES "completed_phases=4 time_ms=13000")
    message(FATAL_ERROR "unexpected resumed loop result: ${loop_stdout}")
endif()

foreach(member summary.csv patches.csv field.csv fluids.csv flows.csv system.csv checkpoint.txt)
    if(NOT EXISTS "${ROOT}/direct/${member}")
        message(FATAL_ERROR "missing report member ${member}")
    endif()
    file(SHA256 "${ROOT}/direct/${member}" expected)
    file(SHA256 "${ROOT}/resumed/${member}" actual)
    if(NOT expected STREQUAL actual)
        message(FATAL_ERROR "${member} differs after loop resume")
    endif()
endforeach()

file(READ "${ROOT}/direct/flows.csv" flows)
# Full-precision CSV formatting may render 8e-5 as 8.0000000000000007e-05;
# the exact schedule values are asserted by the loop-coupling C++ tests.
foreach(record
    "forward,cool_loop,forward,"
    "stopped,cool_loop,stopped,0,298,0,0,0,"
    "reverse,cool_loop,reverse,"
    "resume,cool_loop,forward,")
    if(NOT flows MATCHES "${record}")
        message(FATAL_ERROR "flows.csv missing schedule record: ${record}\n${flows}")
    endif()
endforeach()
if(NOT flows MATCHES "reverse,cool_loop,reverse,.*,296,")
    message(FATAL_ERROR "flows.csv reverse schedule must carry inlet 296\n${flows}")
endif()
if(NOT flows MATCHES "resume,cool_loop,forward,.*,300,")
    message(FATAL_ERROR "flows.csv resume schedule must carry inlet 300\n${flows}")
endif()

file(READ "${ROOT}/direct/fluids.csv" fluids)
if(NOT fluids MATCHES "stopped,liq_a,cool_loop,cool_a," OR
   NOT fluids MATCHES "reverse,liq_b,cool_loop,cool_b,")
    message(FATAL_ERROR "fluids.csv missing segment audit rows")
endif()

file(READ "${ROOT}/direct/system.csv" system)
if(NOT system MATCHES "^phase,begin_ms,end_ms,solid_start_J" OR
   NOT system MATCHES "forward,0,4000," OR NOT system MATCHES "reverse,7000,11000,")
    message(FATAL_ERROR "system.csv missing phase audit rows")
endif()

# Publishing into an existing directory must still be rejected.
execute_process(COMMAND "${PROGRAM}" "${CASE}" --output "${ROOT}/direct"
    RESULT_VARIABLE code OUTPUT_QUIET ERROR_VARIABLE failure)
if(NOT code EQUAL 1 OR NOT failure MATCHES "output already exists")
    message(FATAL_ERROR "existing loop output was not rejected: ${code} ${failure}")
endif()

find_program(PYTHON_EXECUTABLE NAMES python3 python)
if(PYTHON_EXECUTABLE)
    execute_process(COMMAND "${PYTHON_EXECUTABLE}" -I
        "${TOOLS_DIR}/check_loop_report.py" "${ROOT}/direct"
        RESULT_VARIABLE py_code OUTPUT_VARIABLE py_out ERROR_VARIABLE py_err)
    message(STATUS "${py_out}${py_err}")
    if(NOT py_code EQUAL 0)
        message(FATAL_ERROR "independent loop report audit failed:\n${py_out}\n${py_err}")
    endif()
else()
    message(STATUS "python3 not found; skipping independent CSV audit")
endif()
