rdkit_library(CIPLabelerV2 CIPLabeler.cpp
              LINK_LIBRARIES CIPLabeler GraphMolV2 GraphMol RDGeneral)
target_compile_definitions(CIPLabelerV2 PRIVATE RDKIT_CIPLABELERV2_BUILD)
rdkit_headers(CIPLabeler.h DEST GraphMol/CIPLabeler/V2)
rdkit_catch_test(cipLabelerV2Catch catch_cip_labeler.cpp
                 LINK_LIBRARIES CIPLabelerV2 CIPLabeler FileParsers
                 SmilesParse GraphMolV2 GraphMol v2CatchThreadsTag)
