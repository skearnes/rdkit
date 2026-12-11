rdkit_library(SubgraphsV2 Subgraphs.cpp
              LINK_LIBRARIES GraphMolV2 GraphMol RDGeneral)
target_compile_definitions(SubgraphsV2 PRIVATE RDKIT_SUBGRAPHSV2_BUILD)

rdkit_headers(Subgraphs.h DEST GraphMol/Subgraphs/V2)

rdkit_catch_test(subgraphsV2Catch catch_subgraphs.cpp
                 LINK_LIBRARIES SubgraphsV2 Subgraphs SmilesParse GraphMolV2
                 v2CatchThreadsTag)
