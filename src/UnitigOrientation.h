#ifndef USTAR_UNITIG_ORIENTATION_H
#define USTAR_UNITIG_ORIENTATION_H

#include <vector>

#include "DBG.h"
#include "GenomicPositions.h"

// Informazioni su un unitig dopo la decisione del verso: inizio, fine e verso scelto
struct OrientedUnitig {
    unsigned int id;        // numero del nodo (lo stesso del file di BCALM2)
    GenomicPosition start;  // s_u
    GenomicPosition end;    // e_u
    bool forward;           // true  = si legge come l'ha scritto BCALM2 (+)
                            // false = si legge al contrario, il reverse complement (-)
};

// Calcola verso, inizio e fine di tutti gli unitig del grafo.
// Riempie il vettore result: result[i] contiene le informazioni del nodo i.
// Restituisce false se un k-mer di qualche unitig non si trova nel genoma.
bool orient_unitigs(DBG& dbg, const GenomicPositions& positions, std::vector<OrientedUnitig>& result);

#endif