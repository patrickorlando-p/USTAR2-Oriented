#include "DBG.h"
#include "GenomicPositions.h"
#include "UnitigOrientation.h"

#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

// Stampa una posizione nella forma (sequenza, offset)
void print_position(const GenomicPosition& p) {
    cout << "(" << p.sequence_id << ", " << p.offset << ")";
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

        // 1. Leggo il genoma e calcolo le posizioni dei k-mer (fase 1)
        GenomicPositions positions(k);
        positions.load_fasta(genome_file);

        // 2. Leggo gli unitig di BCALM2 con il codice originale di USTAR2
        DBG dbg(unitigs_file, k);

        // 3. Calcolo l'orientamento (fase 2)
        vector<OrientedUnitig> oriented;
        if (!orient_unitigs(dbg, positions, oriented)) {
            return 1;
        }

        // 4. Stampo e controllo i risultati
        int n_plus = 0;
        int n_minus = 0;
        int n_single = 0;
        int n_errors = 0;

        for (unsigned int i = 0; i < oriented.size(); i++) {
            OrientedUnitig ou = oriented[i];

            if (ou.forward) {
                n_plus++;
            } else {
                n_minus++;
            }
            if (ou.start == ou.end) {
                n_single++;
            }

            // stampo solo i primi 20 unitig, per non riempire lo schermo
            if (i < 20) {
                cout << "Unitig " << ou.id << "  verso " << (ou.forward ? "+" : "-") << "  s = ";
                print_position(ou.start);
                cout << "  e = ";
                print_position(ou.end);
                cout << "\n";
            }

            // Controllo 1: dentro l'unitig le posizioni non devono scendere (s <= e)
            if (ou.end < ou.start) {
                cout << "ERRORE unitig " << ou.id << ": s > e\n";
                n_errors++;
            }

            // Controllo 2: giro davvero l'unitig nel verso scelto,
            // ricalcolo le posizioni del primo e dell'ultimo k-mer
            // e controllo che siano proprio s ed e
            string unitig = dbg.get_node(ou.id).unitig;
            if (!ou.forward) {
                unitig = DBG::reverse_complement(unitig);
            }
            GenomicPosition s;
            GenomicPosition e;
            positions.find(unitig.substr(0, k), s);
            positions.find(unitig.substr(unitig.size() - k, k), e);

            if (s != ou.start || e != ou.end ||
                s.forward != ou.start.forward || e.forward != ou.end.forward) {
                cout << "ERRORE unitig " << ou.id << ": s ed e non corrispondono al verso scelto\n";
                n_errors++;
            }
        }

        if (oriented.size() > 20) {
            cout << "... altri " << oriented.size() - 20 << " unitig non mostrati\n";
        }

        cout << "\nUnitig totali: " << oriented.size() << "\n";
        cout << "Verso +: " << n_plus << "\n";
        cout << "Verso -: " << n_minus << "\n";
        cout << "Di cui con s = e (un solo k-mer): " << n_single << "\n";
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