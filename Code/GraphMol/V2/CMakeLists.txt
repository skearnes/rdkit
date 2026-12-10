rdkit_library(GraphMolV2
        RDMol.cpp SubstanceGroup.cpp RDMolConversion.cpp PropToken.cpp
        ConjugHybrid.cpp AddHs.cpp FindRings.cpp MolOps.cpp Kekulize.cpp
        Aromaticity.cpp Chirality.cpp Atropisomers.cpp Matrices.cpp Atom.cpp
        new_canon.cpp Canon.cpp WedgeBonds.cpp JointRing.cpp
        LINK_LIBRARIES GraphMol RDGeneral)
target_compile_definitions(GraphMolV2 PRIVATE RDKIT_GRAPHMOLV2_BUILD)

rdkit_headers(Canon.h
        GraphMolEnums.h
        MolOps.h
        PropToken.h
        RDMol.h
        RDMolConversion.h
        new_canon.h
        SubstanceGroup.h
        vector_utils.h
        DEST GraphMol/V2)

rdkit_catch_test(rdmolCatch catch_rdmol.cpp LINK_LIBRARIES GraphMolV2)

rdkit_catch_test(rdmolConversionCatch catch_rdmol_conversion.cpp
        LINK_LIBRARIES SmilesParseV2 GraphMolV2)

rdkit_catch_test(rdmolOpsCatch catch_rdmol_ops.cpp
        LINK_LIBRARIES FileParsers SmilesParse GraphMolV2 SHARD_COUNT 8)

rdkit_catch_test(rdmolCanonCatch catch_rdmol_canon.cpp
        LINK_LIBRARIES SmilesParse GraphMolV2)

rdkit_catch_test(rdmolStereoCatch catch_rdmol_stereo.cpp
        LINK_LIBRARIES FileParsers SmilesParse GraphMolV2)
