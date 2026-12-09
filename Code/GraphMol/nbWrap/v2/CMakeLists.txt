remove_definitions(-DRDKIT_GRAPHMOL_BUILD)

# The targets carry a v2 prefix because v1's modules already own the names
# rdchem, rdmolops, and rdmolfiles; OUTPUT_NAME gives the files the module
# names.
rdkit_nanobind_extension(v2rdchem
                         rdchem.cpp
                         Arrays.cpp
                         AtomBond.cpp
                         DEST Chem/v2
                         LINK_LIBRARIES GraphMolV2 GraphMol)
set_target_properties(v2rdchem PROPERTIES OUTPUT_NAME rdchem)

rdkit_nanobind_extension(v2rdmolops
                         rdmolops.cpp
                         DEST Chem/v2
                         LINK_LIBRARIES GraphMolV2 GraphMol)
set_target_properties(v2rdmolops PROPERTIES OUTPUT_NAME rdmolops)

rdkit_nanobind_extension(v2rdmolfiles
                         rdmolfiles.cpp
                         DEST Chem/v2
                         LINK_LIBRARIES SmilesParse GraphMolV2 GraphMol)
set_target_properties(v2rdmolfiles PROPERTIES OUTPUT_NAME rdmolfiles)

# The v2 bindings compile without warnings, and these settings keep them so.
# v1's modules do not compile cleanly with -Wextra, so a whole-build -Werror
# would fail on them.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(v2rdchem PRIVATE -Wall -Wextra)
  target_compile_options(v2rdmolops PRIVATE -Wall -Wextra)
  target_compile_options(v2rdmolfiles PRIVATE -Wall -Wextra)
endif()
set_target_properties(v2rdchem v2rdmolops v2rdmolfiles PROPERTIES
                      COMPILE_WARNING_AS_ERROR ON)

add_pytest(pyV2 ${CMAKE_CURRENT_SOURCE_DIR}/testV2.py)
add_pytest(pyV2Docs ${CMAKE_CURRENT_SOURCE_DIR}/testDocs.py)
if(RDK_BUILD_NANOBIND_WRAPPERS)
  # A deadlock in the thread tests shows up as a timeout.
  set_tests_properties(pyV2 PROPERTIES TIMEOUT 300)
endif()
