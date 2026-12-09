# v2's sources build into GraphMol, listed in ../CMakeLists.txt, until no v1
# file defines v2 code (skearnes/rdkit#47).
rdkit_headers(GraphMolEnums.h
        MolOps.h
        PropToken.h
        RDMol.h
        RDMolConversion.h
        SubstanceGroup.h
        vector_utils.h
        DEST GraphMol/V2)

rdkit_catch_test(rdmolCatch catch_rdmol.cpp LINK_LIBRARIES GraphMol)

rdkit_catch_test(rdmolConversionCatch catch_rdmol_conversion.cpp
        LINK_LIBRARIES SmilesParse GraphMol)

rdkit_catch_test(rdmolOpsCatch catch_rdmol_ops.cpp
        LINK_LIBRARIES FileParsers SmilesParse GraphMol SHARD_COUNT 8)
