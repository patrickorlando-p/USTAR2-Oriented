#include "OrientedGraph.h"

#include <iostream>
#include <stdexcept>
#include <vector>

#include "ArcFilter.h"
#include "GenomicPositions.h"
#include "UnitigOrientation.h"

using namespace std;

bool orient_graph(DBG& dbg, const string& genome_file, unsigned int k) {
    // 1: indice dei k-mer del genoma
    cout << "Indexing the genome " << genome_file << "..." << endl;
    GenomicPositions positions(k);
    // try catch per gestire errori di apertura del FASTA
    try {
        positions.load_fasta(genome_file);
    } catch (const exception& ex) {
        cerr << "Errore: " << ex.what() << "\n";
        return false;
    }
    cout << "   sequences:      " << positions.sequence_count() << "\n";
    cout << "   distinct kmers: " << positions.unique_kmers() << "\n";

    // 2: verso di ogni unitig
    vector<OrientedUnitig> oriented;
    if (!orient_unitigs(dbg, positions, oriented)) {
        return false;
    }

    // 3: filtro degli archi
    ArcFilterStats stats;
    filter_arcs(dbg, oriented, stats);

    // 4: giro i nodi nel verso del genoma
    vector<bool> forward;
    unsigned int n_flipped = 0;
    for (unsigned int u = 0; u < oriented.size(); u++) {
        forward.push_back(oriented[u].forward);
        if (!oriented[u].forward) {
            n_flipped++;
        }
    }
    dbg.orient_nodes(forward);

    cout << "Oriented graph:\n";
    cout << "   flipped nodes:              " << n_flipped << " / " << oriented.size() << "\n";
    cout << "   arcs before:                " << stats.arcs_before << "\n";
    cout << "   removed (wrong direction):  " << stats.removed_wrong_sign << "\n";
    cout << "   removed (going back):       " << stats.removed_goes_back << "\n";
    cout << "   arcs after:                 " << stats.arcs_after << "\n\n";
    return true;
}