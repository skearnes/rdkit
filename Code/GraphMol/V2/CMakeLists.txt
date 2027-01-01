rdkit_library(GraphMolV2
        RDMol.cpp SubstanceGroup.cpp RDMolConversion.cpp
        ConjugHybrid.cpp AddHs.cpp FindRings.cpp MolOps.cpp Kekulize.cpp
        Aromaticity.cpp Chirality.cpp Atropisomers.cpp Matrices.cpp Atom.cpp
        new_canon.cpp Canon.cpp WedgeBonds.cpp JointRing.cpp QueryOps.cpp
        LINK_LIBRARIES GraphMol DataStructs RDGeneral)
target_compile_definitions(GraphMolV2 PRIVATE RDKIT_GRAPHMOLV2_BUILD)

rdkit_headers(Canon.h
        GraphMolEnums.h
        MolAccess.h
        MolOps.h
        QueryOps.h
        RDMol.h
        RDMolConversion.h
        Rings.h
        new_canon.h
        SubstanceGroup.h
        DEST GraphMol/V2)
rdkit_headers(../Shared/MolHandles.h DEST GraphMol/Shared)

# Linked into every v2 Catch2 suite, where it fails a test case that starts
# a thread without the [threads] tag.
if(RDK_BUILD_CPP_TESTS)
  add_library(v2CatchThreadsTag OBJECT catch_threads_tag.cpp)
  target_link_libraries(v2CatchThreadsTag PUBLIC Catch2::Catch2
                        ${CMAKE_DL_LIBS})
endif()

rdkit_catch_test(rdmolCatch catch_rdmol.cpp
        LINK_LIBRARIES GraphMolV2 v2CatchThreadsTag)

rdkit_catch_test(rdmolConversionCatch catch_rdmol_conversion.cpp
        LINK_LIBRARIES SmilesParseV2 GraphMolV2 v2CatchThreadsTag)

rdkit_catch_test(rdmolOpsCatch catch_rdmol_ops.cpp
        LINK_LIBRARIES FileParsers SmilesParse GraphMolV2 v2CatchThreadsTag
        SHARD_COUNT 8)

rdkit_catch_test(rdmolCanonCatch catch_rdmol_canon.cpp
        LINK_LIBRARIES SmilesParse GraphMolV2 v2CatchThreadsTag)

rdkit_catch_test(molLockCatch catch_mol_lock.cpp
        LINK_LIBRARIES GraphMolV2 v2CatchThreadsTag)
if(RDK_BUILD_CPP_TESTS)
  # A deadlock shows up as a timeout.
  set_tests_properties(molLockCatch PROPERTIES TIMEOUT 300)
endif()

rdkit_catch_test(rdmolQueriesCatch catch_rdmol_queries.cpp
        LINK_LIBRARIES SmilesParse GraphMolV2 v2CatchThreadsTag)

rdkit_catch_test(rdmolStereoCatch catch_rdmol_stereo.cpp
        LINK_LIBRARIES FileParsers SmilesParse GraphMolV2 v2CatchThreadsTag)
