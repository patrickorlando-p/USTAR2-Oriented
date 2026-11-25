#include "UnitigOrientation.h"

#include <iostream>
#include <string>

using namespace std;

// Come input prende un grafo DBG e le posizioni dei k-mer nel genoma, salvando in result le informazioni di orientamento di ciascun unitig.
bool orient_unitigs(DBG& dbg, const GenomicPositions& positions, vector<OrientedUnitig>& result) {
    unsigned int k = dbg.get_kmer_size(); // lunghezza dei k-mer
    unsigned int n_nodes = dbg.get_n_nodes(); // numero di unitigs nel grafo

    result.clear();

    for (unsigned int id = 0; id < n_nodes; id++) {
        // Prendo la sequenza dell'unitig, come l'ha scritta BCALM2
        string unitig = dbg.get_node(id).unitig;

        // Prendo il primo (a sinistra) e l'ultimo (a destra) k-mer dell'unitig
        string first_kmer = unitig.substr(0, k);
        string last_kmer = unitig.substr(unitig.size() - k, k);

        // Cerco dove compaiono per la prima volta nel genoma
        GenomicPosition p_first;
        GenomicPosition p_last;
        bool found_first = positions.find(first_kmer, p_first); // salvo in p_first la posizione del primo k-mer
        bool found_last = positions.find(last_kmer, p_last); // salvo in p_last la posizione dell'ultimo k-mer

        if (!found_first || !found_last) {
            cerr << "Errore: un k-mer dell'unitig " << id << " non si trova nel genoma.\n";
            cerr << "Controlla che BCALM2 sia stato lanciato sullo stesso FASTA e con lo stesso k.\n";
            return false;
        }

        // Stabilisco il verso
        OrientedUnitig ou;
        ou.id = id;

        if (p_first < p_last) {
            // il k-mer di sinistra viene prima nel genoma: BCALM2 l'ha scritto nel verso giusto
            ou.forward = true;
        } else if (p_last < p_first) {
            // il k-mer di destra viene prima nel genoma: BCALM2 l'ha scritto al contrario
            ou.forward = false;
        } else {
            // stessa posizione (unitig di un solo k-mer): uso il filamento
            // con cui il k-mer compare nel genoma
            ou.forward = p_first.forward;
        }

        // Salvo inizio e fine nel verso scelto
        if (ou.forward) {
            ou.start = p_first;
            ou.end = p_last;
        } else {
            // letto girato, il k-mer di destra diventa il primo e quello di sinistra l'ultimo
            ou.start = p_last;
            ou.end = p_first;
            // e vengono letti come reverse complement, quindi il filamento si inverte
            ou.start.forward = !p_last.forward;
            ou.end.forward = !p_first.forward;
        }

        // Aggiungo il risultato in fondo al vettore
        result.push_back(ou);
    }

    return true;
}