rdkit_library(SmilesParseV2 SmilesParse.cpp
              LINK_LIBRARIES SmilesParse GraphMolV2 GraphMol RDGeneral)
target_compile_definitions(SmilesParseV2 PRIVATE RDKIT_SMILESPARSEV2_BUILD)

rdkit_headers(SmilesParse.h DEST GraphMol/SmilesParse/V2)
