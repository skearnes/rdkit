rdkit_library(FileParsersV2 MolFileWrite.cpp
              LINK_LIBRARIES SmilesParse GraphMolV2 GraphMol RDGeneral)
target_compile_definitions(FileParsersV2 PRIVATE RDKIT_FILEPARSERSV2_BUILD)

rdkit_headers(MolFileWrite.h DEST GraphMol/FileParsers/V2)

rdkit_catch_test(v2MolFileWriteCatch catch_molfile_write.cpp
        LINK_LIBRARIES FileParsersV2 FileParsers Depictor v2CatchThreadsTag)
