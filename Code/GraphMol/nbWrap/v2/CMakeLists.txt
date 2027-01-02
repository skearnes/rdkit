remove_definitions(-DRDKIT_GRAPHMOL_BUILD)

# The targets carry a v2 prefix because v1's modules already own the names
# rdchem, rdmolops, rdmolfiles, and rdFingerprintGenerator; OUTPUT_NAME gives
# the files the module names.
rdkit_nanobind_extension(v2rdchem
                         rdchem.cpp
                         Arrays.cpp
                         AtomBond.cpp
                         Conformers.cpp
                         StereoGroups.cpp SubstanceGroups.cpp
                         Substruct.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES SmilesParse SubstructMatch GraphMol)
set_target_properties(v2rdchem PROPERTIES OUTPUT_NAME rdchem)

rdkit_nanobind_extension(v2rdmolops
                         rdmolops.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES ChemTransforms GenericGroups GraphMol)
set_target_properties(v2rdmolops PROPERTIES OUTPUT_NAME rdmolops)

rdkit_nanobind_extension(v2rdmolfiles
                         rdmolfiles.cpp
                         MolSuppliers.cpp
                         MolWriters.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES FileParsers SmilesParse
                         GraphMol)
set_target_properties(v2rdmolfiles PROPERTIES OUTPUT_NAME rdmolfiles)

rdkit_nanobind_extension(v2rdFingerprintGenerator
                         rdFingerprintGenerator.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES Fingerprints GraphMol)
set_target_properties(v2rdFingerprintGenerator PROPERTIES
                      OUTPUT_NAME rdFingerprintGenerator)

rdkit_nanobind_extension(v2rdCIPLabeler
                         rdCIPLabeler.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES CIPLabeler GraphMol)
set_target_properties(v2rdCIPLabeler PROPERTIES OUTPUT_NAME rdCIPLabeler)

rdkit_nanobind_extension(v2rdMolDescriptors
                         rdMolDescriptors.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES Descriptors GraphMol)
set_target_properties(v2rdMolDescriptors PROPERTIES OUTPUT_NAME rdMolDescriptors)

rdkit_nanobind_extension(v2rdChemReactions
                         rdChemReactions.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES ChemReactions Depictor GraphMol)
set_target_properties(v2rdChemReactions PROPERTIES OUTPUT_NAME rdChemReactions)

rdkit_nanobind_extension(v2rdDepictor
                         rdDepictor.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES Depictor GraphMol)
set_target_properties(v2rdDepictor PROPERTIES OUTPUT_NAME rdDepictor)

rdkit_nanobind_extension(v2rdMolTransforms
                         rdMolTransforms.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES MolTransforms GraphMol)
set_target_properties(v2rdMolTransforms PROPERTIES OUTPUT_NAME rdMolTransforms)

rdkit_nanobind_extension(v2rdMolAlign
                         rdMolAlign.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES MolAlign GraphMol)
set_target_properties(v2rdMolAlign PROPERTIES OUTPUT_NAME rdMolAlign)

rdkit_nanobind_extension(v2rdPartialCharges
                         rdPartialCharges.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES PartialCharges GraphMol)
set_target_properties(v2rdPartialCharges PROPERTIES
                      OUTPUT_NAME rdPartialCharges)

rdkit_nanobind_extension(v2rdForceFieldHelpers
                         rdForceFieldHelpers.cpp
                         DEST V2/Chem
                         LINK_LIBRARIES ForceFieldHelpers ForceField Trajectory
                         GraphMol)
set_target_properties(v2rdForceFieldHelpers PROPERTIES
                      OUTPUT_NAME rdForceFieldHelpers)

# The v2 bindings compile without warnings, and these settings keep them so.
# v1's modules do not compile cleanly with -Wextra, so a whole-build -Werror
# would fail on them.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  target_compile_options(v2rdchem PRIVATE -Wall -Wextra)
  target_compile_options(v2rdmolops PRIVATE -Wall -Wextra)
  target_compile_options(v2rdmolfiles PRIVATE -Wall -Wextra)
  target_compile_options(v2rdFingerprintGenerator PRIVATE -Wall -Wextra)
  target_compile_options(v2rdCIPLabeler PRIVATE -Wall -Wextra)
  target_compile_options(v2rdMolDescriptors PRIVATE -Wall -Wextra)
  target_compile_options(v2rdChemReactions PRIVATE -Wall -Wextra)
  target_compile_options(v2rdDepictor PRIVATE -Wall -Wextra)
  target_compile_options(v2rdMolTransforms PRIVATE -Wall -Wextra)
  target_compile_options(v2rdMolAlign PRIVATE -Wall -Wextra)
  target_compile_options(v2rdPartialCharges PRIVATE -Wall -Wextra)
  target_compile_options(v2rdForceFieldHelpers PRIVATE -Wall -Wextra)
endif()
set_target_properties(v2rdchem v2rdmolops v2rdmolfiles v2rdFingerprintGenerator
                      v2rdCIPLabeler v2rdMolDescriptors v2rdChemReactions
                      v2rdDepictor v2rdMolTransforms v2rdMolAlign
                      v2rdPartialCharges v2rdForceFieldHelpers
                      PROPERTIES COMPILE_WARNING_AS_ERROR ON)

add_pytest(pyV2 ${CMAKE_CURRENT_SOURCE_DIR}/testV2.py)
add_pytest(pyV2Docs ${CMAKE_CURRENT_SOURCE_DIR}/testDocs.py)
add_pytest(pyV2FingerprintGenerator
           ${CMAKE_CURRENT_SOURCE_DIR}/testFingerprintGenerator.py)
add_pytest(pyV2CIPLabeler ${CMAKE_CURRENT_SOURCE_DIR}/testCIPLabeler.py)
add_pytest(pyV2MolDescriptors
           ${CMAKE_CURRENT_SOURCE_DIR}/testMolDescriptors.py)
add_pytest(pyV2ChemReactions ${CMAKE_CURRENT_SOURCE_DIR}/testChemReactions.py)
add_pytest(pyV2Depictor ${CMAKE_CURRENT_SOURCE_DIR}/testDepictor.py)
add_pytest(pyV2MolTransforms ${CMAKE_CURRENT_SOURCE_DIR}/testMolTransforms.py)
add_pytest(pyV2MolAlign ${CMAKE_CURRENT_SOURCE_DIR}/testMolAlign.py)
add_pytest(pyV2PartialCharges ${CMAKE_CURRENT_SOURCE_DIR}/testPartialCharges.py)
add_pytest(pyV2ForceFieldHelpers
           ${CMAKE_CURRENT_SOURCE_DIR}/testForceFieldHelpers.py)
if(RDK_BUILD_NANOBIND_WRAPPERS)
  # A deadlock in the thread tests shows up as a timeout.
  set_tests_properties(pyV2 pyV2FingerprintGenerator pyV2CIPLabeler
                       pyV2MolDescriptors pyV2ChemReactions pyV2Depictor
                       pyV2MolTransforms pyV2MolAlign pyV2PartialCharges
                       pyV2ForceFieldHelpers
                       PROPERTIES TIMEOUT 300)
endif()
