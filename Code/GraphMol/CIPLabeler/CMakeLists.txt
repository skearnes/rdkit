
# The labeler's body is in Shared/, as templates over the molecule type that
# CIPLabeler.cpp builds for ROMol.
rdkit_library(CIPLabeler CIPLabeler.cpp LINK_LIBRARIES GraphMol)
target_compile_definitions(CIPLabeler PRIVATE RDKIT_CIPLABELER_BUILD)

rdkit_headers(CIPLabeler.h
              TooManyNodesException.h
              DEST GraphMol/CIPLabeler)

rdkit_catch_test(testCIPLabeler catch_tests.cpp
                 LINK_LIBRARIES CIPLabeler SmilesParse GraphMol FileParsers
                 MarvinParser)

add_subdirectory(V2)

if(RDK_BUILD_BOOST_PYTHON_WRAPPERS)
add_subdirectory(Wrap)
endif()

if(RDK_BUILD_NANOBIND_WRAPPERS)
  add_subdirectory(nbWrap)
endif()
