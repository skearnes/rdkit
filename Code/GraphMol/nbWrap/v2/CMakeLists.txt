remove_definitions(-DRDKIT_GRAPHMOL_BUILD)

# The targets carry a v2 prefix because v1's modules already own the names
# rdchem and rdmolops; OUTPUT_NAME gives the files the module names.
rdkit_nanobind_extension(v2rdchem
                         rdchem.cpp
                         AtomBond.cpp
                         DEST Chem/v2
                         LINK_LIBRARIES GraphMol)
set_target_properties(v2rdchem PROPERTIES OUTPUT_NAME rdchem)

rdkit_nanobind_extension(v2rdmolops
                         rdmolops.cpp
                         DEST Chem/v2
                         LINK_LIBRARIES GraphMol)
set_target_properties(v2rdmolops PROPERTIES OUTPUT_NAME rdmolops)

add_pytest(pyV2 ${CMAKE_CURRENT_SOURCE_DIR}/testV2.py)
