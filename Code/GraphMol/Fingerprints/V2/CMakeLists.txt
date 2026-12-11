rdkit_library(FingerprintsV2 FingerprintGenerator.cpp MorganGenerator.cpp
              RDKitFPGenerator.cpp AtomPairGenerator.cpp
              TopologicalTorsionGenerator.cpp
              LINK_LIBRARIES Fingerprints CIPLabelerV2 SubgraphsV2 GraphMolV2
              GraphMol RDGeneral)
target_compile_definitions(FingerprintsV2 PRIVATE RDKIT_FINGERPRINTSV2_BUILD)
rdkit_headers(FingerprintGenerator.h MorganGenerator.h RDKitFPGenerator.h
              AtomPairGenerator.h TopologicalTorsionGenerator.h
              DEST GraphMol/Fingerprints/V2)
rdkit_catch_test(fingerprintsV2Catch catch_fingerprints.cpp
                 LINK_LIBRARIES FingerprintsV2 Fingerprints SmilesParse
                 GraphMolV2 v2CatchThreadsTag)
