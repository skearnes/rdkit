rdkit_library(SmilesParseV2 SmilesParse.cpp SmilesWrite.cpp
              LINK_LIBRARIES SmilesParse GraphMolV2 GraphMol RDGeneral)
target_compile_definitions(SmilesParseV2 PRIVATE RDKIT_SMILESPARSEV2_BUILD)

rdkit_headers(SmilesParse.h SmilesWrite.h DEST GraphMol/SmilesParse/V2)

rdkit_catch_test(v2SmilesWriteCatch catch_smiles_write.cpp
        LINK_LIBRARIES SmilesParseV2 v2CatchThreadsTag SHARD_COUNT 4)
rdkit_catch_test(v2SmilesWriteThreadsCatch catch_smiles_write_threads.cpp
        LINK_LIBRARIES SmilesParseV2 v2CatchThreadsTag)
rdkit_catch_test(v2CXSmilesWriteCatch catch_cxsmiles_write.cpp
        LINK_LIBRARIES SmilesParseV2 FileParsers Depictor v2CatchThreadsTag
        SHARD_COUNT 4)
