#include "ArcFilter.h"
#include "DBG.h"
#include "GenomicPositions.h"
#include "UnitigOrientation.h"

#include <iostream>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

// Stampa un arco nella forma  u(+) -> v(-)
void print_arc(unsigned int u, const arc_t& arc) {
    cout << u << (arc.forward ? "(+)" : "(-)") << " -> "
         << arc.successor << (arc.to_forward ? "(+)" : "(-)");
}

int main(int argc, char* argv[]) {
    if (argc != 4) {
        cerr << "Uso: " << argv[0] << " genoma.fa unitigs.fa k\n";
        return 1;
    }

    try {
        string genome_file = argv[1];
        string unitigs_file = argv[2];
        unsigned int k = stoul(argv[3]);

        // 1. Fase 1: posizioni dei k-mer nel genoma
        GenomicPositions positions(k);
        positions.load_fasta(genome_file);

        // 2. Grafo di BCALM2, letto con il codice originale di USTAR2
        DBG dbg(unitigs_file, k);
        unsigned int n_nodes = dbg.get_n_nodes();

        // 3. Fase 2: orientamento degli unitig
        vector<OrientedUnitig> oriented;
        if (!orient_unitigs(dbg, positions, oriented)) {
            return 1;
        }

        // 4. Copio gli archi originali, per poterli confrontare dopo il filtro
        vector<vector<arc_t>> original(n_nodes);
        for (unsigned int u = 0; u < n_nodes; u++) {
            original[u] = dbg.get_node(u).arcs;
        }

        // 5. Fase 3: filtro degli archi
        ArcFilterStats stats;
        filter_arcs(dbg, oriented, stats);

        cout << "Archi prima del filtro: " << stats.arcs_before << "\n";
        cout << "Eliminati (verso sbagliato): " << stats.removed_wrong_sign << "\n";
        cout << "Eliminati (tornano indietro): " << stats.removed_goes_back << "\n";
        cout << "Archi rimasti: " << stats.arcs_after << "\n";

        // Su grafi piccoli stampo il dettaglio di nodi e archi
        if (n_nodes <= 20) {
            cout << "\nNodi (fase 2):\n";
            for (unsigned int u = 0; u < n_nodes; u++) {
                cout << "  nodo " << u << "  verso " << (oriented[u].forward ? "+" : "-")
                     << "  s = (" << oriented[u].start.sequence_id << ", " << oriented[u].start.offset << ")"
                     << "  e = (" << oriented[u].end.sequence_id << ", " << oriented[u].end.offset << ")\n";
            }
            cout << "\nArchi (ogni collegamento compare due volte, una per estremo):\n";
            for (unsigned int u = 0; u < n_nodes; u++) {
                for (unsigned int i = 0; i < original[u].size(); i++) {
                    int result = check_arc(u, original[u][i], oriented);
                    cout << "  ";
                    print_arc(u, original[u][i]);
                    if (result == ARC_OK) {
                        cout << "   tenuto\n";
                    } else if (result == ARC_WRONG_SIGN) {
                        cout << "   ELIMINATO (verso sbagliato)\n";
                    } else {
                        cout << "   ELIMINATO (torna indietro)\n";
                    }
                }
            }
        }

        int n_errors = 0;

        // Controllo 1: ogni arco rimasto rispetta la regola
        unsigned int arcs_in_graph = 0;
        for (unsigned int u = 0; u < n_nodes; u++) {
            const vector<arc_t>& arcs = dbg.get_node(u).arcs;
            arcs_in_graph += arcs.size();
            for (unsigned int i = 0; i < arcs.size(); i++) {
                if (check_arc(u, arcs[i], oriented) != ARC_OK) {
                    cout << "ERRORE: arco rimasto non valido: ";
                    print_arc(u, arcs[i]);
                    cout << "\n";
                    n_errors++;
                }
            }
        }

        // Controllo 2: nessun arco valido e' stato eliminato per sbaglio
        unsigned int valid_in_original = 0;
        for (unsigned int u = 0; u < n_nodes; u++) {
            for (unsigned int i = 0; i < original[u].size(); i++) {
                if (check_arc(u, original[u][i], oriented) == ARC_OK) {
                    valid_in_original++;
                }
            }
        }
        if (valid_in_original != arcs_in_graph || arcs_in_graph != stats.arcs_after) {
            cout << "ERRORE: archi validi " << valid_in_original << ", archi nel grafo " << arcs_in_graph
                 << ", contatore " << stats.arcs_after << "\n";
            n_errors++;
        }

        // Controllo 3: simmetria. Per ogni arco u -> v rimasto deve esserci
        // il suo speculare nella lista di v: v(verso opposto) -> u(verso opposto)
        for (unsigned int u = 0; u < n_nodes; u++) {
            const vector<arc_t>& arcs = dbg.get_node(u).arcs;
            for (unsigned int i = 0; i < arcs.size(); i++) {
                unsigned int v = arcs[i].successor;
                const vector<arc_t>& back = dbg.get_node(v).arcs;
                bool found = false;
                for (unsigned int j = 0; j < back.size(); j++) {
                    if (back[j].successor == u &&
                        back[j].forward == !arcs[i].to_forward &&
                        back[j].to_forward == !arcs[i].forward) {
                        found = true;
                    }
                }
                if (!found) {
                    cout << "ERRORE: manca lo speculare di ";
                    print_arc(u, arcs[i]);
                    cout << "\n";
                    n_errors++;
                }
            }
        }

        // Controllo 4: nessun ciclo (ordinamento topologico).
        // Uso solo gli archi "in avanti" (Caso A): escono da u letto nel suo verso.
        vector<int> in_degree(n_nodes, 0);
        for (unsigned int u = 0; u < n_nodes; u++) {
            const vector<arc_t>& arcs = dbg.get_node(u).arcs;
            for (unsigned int i = 0; i < arcs.size(); i++) {
                if (arcs[i].forward == oriented[u].forward) {
                    in_degree[arcs[i].successor]++;
                }
            }
        }
        queue<unsigned int> ready;      // nodi senza archi entranti ancora da sistemare
        for (unsigned int u = 0; u < n_nodes; u++) {
            if (in_degree[u] == 0) {
                ready.push(u);
            }
        }
        unsigned int n_sorted = 0;
        while (!ready.empty()) {
            unsigned int u = ready.front();
            ready.pop();
            n_sorted++;
            const vector<arc_t>& arcs = dbg.get_node(u).arcs;
            for (unsigned int i = 0; i < arcs.size(); i++) {
                if (arcs[i].forward == oriented[u].forward) {
                    unsigned int v = arcs[i].successor;
                    in_degree[v]--;
                    if (in_degree[v] == 0) {
                        ready.push(v);
                    }
                }
            }
        }
        if (n_sorted != n_nodes) {
            cout << "ERRORE: il grafo contiene un ciclo (" << n_sorted << " nodi su " << n_nodes << " ordinati)\n";
            n_errors++;
        } else {
            cout << "\nOrdinamento topologico riuscito: il grafo e' un DAG\n";
        }

        // Controllo 5: gli archi rimasti uniscono ancora nodi sovrapposti per k-1 basi
        if (!dbg.verify_overlaps()) {
            cout << "ERRORE: verify_overlaps() fallito\n";
            n_errors++;
        }

        cout << "Controlli falliti: " << n_errors << "\n";
        if (n_errors == 0) {
            return 0;
        } else {
            return 1;
        }
    } catch (const exception& ex) {
        cerr << "Errore: " << ex.what() << "\n";
        return 1;
    }
}