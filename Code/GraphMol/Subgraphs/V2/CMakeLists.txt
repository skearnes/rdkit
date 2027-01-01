rdkit_headers(Subgraphs.h DEST GraphMol/Subgraphs/V2)

rdkit_catch_test(subgraphsV2Catch catch_subgraphs.cpp
                 LINK_LIBRARIES Subgraphs SmilesParse GraphMol v2CatchThreadsTag)
