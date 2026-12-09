rdkit_library(FingerprintsV2 FingerprintGenerator.cpp MorganGenerator.cpp
              LINK_LIBRARIES Fingerprints GraphMolV2 GraphMol RDGeneral)
target_compile_definitions(FingerprintsV2 PRIVATE RDKIT_FINGERPRINTSV2_BUILD)
rdkit_headers(FingerprintGenerator.h MorganGenerator.h
              DEST GraphMol/Fingerprints/V2)
rdkit_catch_test(fingerprintsV2Catch catch_fingerprints.cpp
                 LINK_LIBRARIES FingerprintsV2 Fingerprints SmilesParse
                 GraphMolV2)
