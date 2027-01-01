rdkit_headers(MolFileWrite.h DEST GraphMol/FileParsers/V2)

rdkit_catch_test(v2MolFileWriteCatch catch_molfile_write.cpp
        LINK_LIBRARIES FileParsers Depictor v2CatchThreadsTag)
