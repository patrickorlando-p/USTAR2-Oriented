#ifndef USTAR_ORIENTED_GRAPH_H
#define USTAR_ORIENTED_GRAPH_H

#include <string>

#include "DBG.h"

// Trasforma il grafo di BCALM2 in un grafo orientato (DAG) rispetto al genoma
// 4 passi:
// - indice dei k-mer del genoma
// - verso di ogni unitig
// - filtro degli archi
// - orient_nodes: gira i nodi, cosi' "+" vuol dire "nel verso del genoma"
// Restituisce false qualora ci sia un errore.
bool orient_graph(DBG& dbg, const std::string& genome_file, unsigned int k);

#endif