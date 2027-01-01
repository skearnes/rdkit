rdkit_headers(FingerprintGenerator.h MorganGenerator.h RDKitFPGenerator.h
              AtomPairGenerator.h TopologicalTorsionGenerator.h
              DEST GraphMol/Fingerprints/V2)
rdkit_catch_test(fingerprintsV2Catch catch_fingerprints.cpp
                 LINK_LIBRARIES Fingerprints CIPLabeler SmilesParse GraphMol
                 v2CatchThreadsTag)
