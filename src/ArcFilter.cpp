#include "ArcFilter.h"

using namespace std;

int check_arc(unsigned int u, const arc_t& arc, const vector<OrientedUnitig>& oriented) {
    unsigned int v = arc.successor;
    bool o_u = oriented[u].forward; // verso scelto per u
    bool o_v = oriented[v].forward; // verso scelto per v

    if (arc.forward == o_u) {
        // L'arco esce da u letto nel suo verso GIUSTO
        // Porta a un nodo v che deve essere letto nel verso giusto
        // e deve venire tutto DOPO u nel genoma (e_u < s_v).
        if (arc.to_forward != o_v) {
            return ARC_WRONG_SIGN;
        }
        if (oriented[u].end < oriented[v].start) {
            return ARC_OK;
        }
        return ARC_GOES_BACK;
    } else {
        // L'arco esce da u letto al contrario
        // E' lo speculare di un arco v -> u: v deve essere letto al contrario
        // e deve venire tutto PRIMA di u nel genoma (e_v < s_u).
        if (arc.to_forward == o_v) {
            return ARC_WRONG_SIGN;
        }
        if (oriented[v].end < oriented[u].start) {
            return ARC_OK;
        }
        return ARC_GOES_BACK;
    }
}

void filter_arcs(DBG& dbg, const vector<OrientedUnitig>& oriented, ArcFilterStats& stats) {
    stats = ArcFilterStats();
    unsigned int n_nodes = dbg.get_n_nodes();

    for (unsigned int u = 0; u < n_nodes; u++) {
        // copio gli archi attuali del nodo u
        vector<arc_t> old_arcs = dbg.get_node(u).arcs;
        vector<arc_t> new_arcs;

        for (unsigned int i = 0; i < old_arcs.size(); i++) {
            stats.arcs_before++;
            int result = check_arc(u, old_arcs[i], oriented);
            if (result == ARC_OK) {
                new_arcs.push_back(old_arcs[i]);
            } else if (result == ARC_WRONG_SIGN) {
                stats.removed_wrong_sign++;
            } else {
                stats.removed_goes_back++;
            }
        }

        stats.arcs_after += new_arcs.size();
        // sostituisco la lista del nodo con quella filtrata
        dbg.set_arcs(u, new_arcs);
    }
}