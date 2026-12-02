#include "ArcFilter.h"
#include "DBG.h"
#include "GenomicPositions.h"
#include "UnitigOrientation.h"

#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

int main(int argc, char* argv[]) {
    if (argc != 5) {
        cerr << "Uso: " << argv[0] << " genoma.fa unitigs.fa k uscita.fa\n";
        return 1;
    }

    try {
        string genome_file = argv[1];
        string unitigs_file = argv[2];
        unsigned int k = stoul(argv[3]);
        string output_file = argv[4];

        // 1. Fasi 1, 2 e 3
        GenomicPositions positions(k);
        positions.load_fasta(genome_file);
        DBG dbg(unitigs_file, k);
        vector<OrientedUnitig> oriented;
        if (!orient_unitigs(dbg, positions, oriented)) {
            return 1;
        }
        ArcFilterStats stats;
        filter_arcs(dbg, oriented, stats);

        // 2. Copia del grafo filtrato, per confrontarlo dopo
        DBG original = dbg;

        // 3. Giro i nodi dentro l'oggetto
        unsigned int n_nodes = dbg.get_n_nodes();
        vector<bool> forward;
        for (unsigned int u = 0; u < n_nodes; u++) {
            forward.push_back(oriented[u].forward);
        }
        dbg.orient_nodes(forward);

        int n_errors = 0;

        // Controllo 1: sequenze girate quando serve, abbondanze nell'ordine giusto
        for (unsigned int u = 0; u < n_nodes; u++) {
            const node_t& before = original.get_node(u);
            const node_t& after = dbg.get_node(u);
            string expected = before.unitig;
            if (!forward[u]) {
                expected = DBG::reverse_complement(before.unitig);
            }
            bool ok = (after.unitig == expected);
            unsigned int n_ab = before.abundances.size();
            for (unsigned int i = 0; i < n_ab && ok; i++) {
                unsigned int j = i;
                if (!forward[u]) {
                    j = n_ab - 1 - i;
                }
                if (after.abundances[i] != before.abundances[j]) {
                    ok = false;
                }
            }
            if (!ok) {
                cout << "ERRORE: nodo " << u << " girato male\n";
                n_errors++;
            }
        }

        // Controllo 2: solo archi ++ e --, tanti quanti quelli rimasti dopo il filtro
        unsigned int n_arcs = 0;
        for (unsigned int u = 0; u < n_nodes; u++) {
            const vector<arc_t>& arcs = dbg.get_node(u).arcs;
            n_arcs += arcs.size();
            for (unsigned int i = 0; i < arcs.size(); i++) {
                if (arcs[i].forward != arcs[i].to_forward) {
                    cout << "ERRORE: arco misto nel nodo " << u << "\n";
                    n_errors++;
                }
            }
        }
        if (n_arcs != stats.arcs_after) {
            cout << "ERRORE: " << n_arcs << " archi invece di " << stats.arcs_after << "\n";
            n_errors++;
        }

        // Controllo 3: ora "+" e' sempre il verso giusto, quindi ogni arco
        // deve essere valido considerando tutti i nodi letti in "+"
        vector<OrientedUnitig> all_plus = oriented;
        for (unsigned int u = 0; u < n_nodes; u++) {
            all_plus[u].forward = true;
        }
        for (unsigned int u = 0; u < n_nodes; u++) {
            const vector<arc_t>& arcs = dbg.get_node(u).arcs;
            for (unsigned int i = 0; i < arcs.size(); i++) {
                if (check_arc(u, arcs[i], all_plus) != ARC_OK) {
                    cout << "ERRORE: arco non valido, nodo " << u << "\n";
                    n_errors++;
                }
            }
        }

        // Controllo 4: rifacendo la fase 2 sul grafo girato, ogni unitig deve risultare "+".
        // Unica eccezione: un unitig "a forcina" (l'ultimo k-mer e' il reverse complement
        // del primo) si legge uguale nei due versi, quindi puo' risultare "-".
        vector<OrientedUnitig> oriented_again;
        if (!orient_unitigs(dbg, positions, oriented_again)) {
            return 1;
        }
        unsigned int n_hairpins = 0;
        for (unsigned int u = 0; u < n_nodes; u++) {
            if (!oriented_again[u].forward) {
                string seq = dbg.get_node(u).unitig;
                string first = seq.substr(0, k);
                string last = seq.substr(seq.size() - k, k);
                if (first == DBG::reverse_complement(last)) {
                    n_hairpins++;
                } else {
                    cout << "ERRORE: il nodo " << u << " risulta ancora da girare\n";
                    n_errors++;
                }
            }
        }

        // Controllo 5: gli archi uniscono ancora nodi sovrapposti per k-1 basi
        if (!dbg.verify_overlaps()) {
            cout << "ERRORE: verify_overlaps() fallito\n";
            n_errors++;
        }

        // Controllo 6: scrivo il grafo con la funzione del prof, lo rileggo
        // e deve risultare uguale a quello in memoria
        dbg.to_bcalm_file(output_file);
        DBG written(output_file, k);
        if (written.get_n_nodes() != n_nodes) {
            cout << "ERRORE: il file ha " << written.get_n_nodes() << " nodi invece di " << n_nodes << "\n";
            n_errors++;
        } else {
            for (unsigned int u = 0; u < n_nodes; u++) {
                const node_t& a = dbg.get_node(u);
                const node_t& b = written.get_node(u);
                bool ok = (a.unitig == b.unitig && a.abundances == b.abundances && a.arcs.size() == b.arcs.size());
                for (unsigned int i = 0; i < a.arcs.size() && ok; i++) {
                    if (a.arcs[i].successor != b.arcs[i].successor ||
                        a.arcs[i].forward != b.arcs[i].forward ||
                        a.arcs[i].to_forward != b.arcs[i].to_forward) {
                        ok = false;
                    }
                }
                if (!ok) {
                    cout << "ERRORE: nodo " << u << " diverso nel file scritto\n";
                    n_errors++;
                }
            }
        }

        unsigned int n_flipped = 0;
        for (unsigned int u = 0; u < n_nodes; u++) {
            if (!forward[u]) {
                n_flipped++;
            }
        }
        cout << "Nodi: " << n_nodes << " (girati: " << n_flipped << ")\n";
        cout << "Archi: " << n_arcs << "\n";
        cout << "Unitig a forcina: " << n_hairpins << "\n";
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
