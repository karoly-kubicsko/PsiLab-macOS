# ΨLab 29.0: psilab --help names every basis set of the library. The names are taken from the message for an
# unknown set ("basis must be one of STO-1G, ..., got 'none'"), which the program builds from the library.
#   PSILAB   the program
execute_process(COMMAND ${PSILAB} /dev/null molecule=H2 basis=none ERROR_VARIABLE err)
if(NOT "${err}" MATCHES "basis must be one of (.*), got 'none'")
  message(FATAL_ERROR "no list of basis sets in the message for an unknown set:\n${err}")
endif()
# split at ", ": the comma in 6-311++G(2d,2p) is not followed by a blank
string(REPLACE ", " ";" names "${CMAKE_MATCH_1}")
list(LENGTH names n)
execute_process(COMMAND ${PSILAB} --help RESULT_VARIABLE status OUTPUT_VARIABLE help)
if(NOT "${status}" STREQUAL "0")
  message(FATAL_ERROR "psilab --help: exit status ${status}")
endif()
# whole words only: cc-pVDZ is also a part of aug-cc-pVDZ
string(REPLACE "\n" " " help " ${help} ")
set(missing "")
foreach(name IN LISTS names)
  string(FIND "${help}" " ${name} " at)
  if(at EQUAL -1)
    string(APPEND missing " ${name}")
  endif()
endforeach()
if(NOT "${missing}" STREQUAL "")
  message(FATAL_ERROR "psilab --help does not name these basis sets:${missing}")
endif()
message(STATUS "psilab --help names all ${n} basis sets of the library")
