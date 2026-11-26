#ifndef USTAR_ARC_FILTER_H
#define USTAR_ARC_FILTER_H

#include <vector>

#include "DBG.h"
#include "UnitigOrientation.h"

// Risultati del filtro degli archi: quando un arco si tiene o si elimina
const int ARC_OK = 0; // l'arco si tiene
const int ARC_WRONG_SIGN = 1; // si elimina: attraversa un nodo nel verso sbagliato
const int ARC_GOES_BACK = 2; // si elimina: torna indietro nel genoma

// Quanti archi sono stati tenuti o eliminati
struct ArcFilterStats {
    unsigned int arcs_before = 0; // archi prima del filtro
    unsigned int removed_wrong_sign = 0; // eliminati perche' hanno il verso sbagliato
    unsigned int removed_goes_back = 0; // eliminati perche' tornano indietro
    unsigned int arcs_after = 0; // archi dopo il filtro
};

// Controlla un arco della lista del nodo u
// Restituisce ARC_OK, ARC_WRONG_SIGN oppure ARC_GOES_BACK
int check_arc(unsigned int u, const arc_t& arc, const std::vector<OrientedUnitig>& oriented);

// Tiene nel grafo solo gli archi che rispettano l'orientamento: il risultato e' un DAG
void filter_arcs(DBG& dbg, const std::vector<OrientedUnitig>& oriented, ArcFilterStats& stats);

#endif