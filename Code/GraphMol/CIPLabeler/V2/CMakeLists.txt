rdkit_headers(CIPLabeler.h DEST GraphMol/CIPLabeler/V2)
rdkit_catch_test(cipLabelerV2Catch catch_cip_labeler.cpp
                 LINK_LIBRARIES CIPLabeler FileParsers SmilesParse GraphMol
                 v2CatchThreadsTag)
