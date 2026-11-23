#ifndef USTAR_GENOMIC_POSITIONS_H
#define USTAR_GENOMIC_POSITIONS_H

#include <compare>
#include <cstddef>
#include <string>
#include <tuple>
#include <unordered_map>

struct GenomicPosition {
    std::size_t sequence_id; // in quale sequenza FASTA si trova il k-mer
    std::size_t offset; // a quale offset della sequenza FASTA si trova il k-mer
    bool forward = true;     // true se in quella posizione il k-mer è così com'è, false se capita come reverse complement

    // Creazione di operatori di confronto per GenomicPosition
    // Il campo forward non conta: due posizioni sono uguali se indicano lo stesso punto del genoma.
    // Il compilatore genera automaticamente anche <, <=, >, >= e !=
    // Sarebbe tutto fattibile creando il programma normale con <, <=...
    auto operator<=>(const GenomicPosition& other) const {
        return std::tie(sequence_id, offset) <=> std::tie(other.sequence_id, other.offset);
    }
    // == bisogna esplicitarlo perchè non viene definito in automatico
    bool operator==(const GenomicPosition& other) const {
        return sequence_id == other.sequence_id && offset == other.offset;
    }
};

class GenomicPositions {
public:
    // Costruttore per inizializzare l'oggetto con la lunghezza del k-mer
    // explicit serve a evitare conversioni implicite da size_t a GenomicPositions
    explicit GenomicPositions(std::size_t k);

    // Caricare le sequenze di un file fasta indicizzando i k-mer
    void load_fasta(const std::string& filename);

    // Trovare la prima occorrenza
    bool find(const std::string& kmer, GenomicPosition& position) const;

    // Restituisce il numero di sequenze lette
    std::size_t sequence_count() const;

    // Restituisce il numero di k-mer analizzati
    std::size_t scanned_kmers() const;

    // Restituisce il numero di k-mer canonici distinti
    std::size_t unique_kmers() const;
private:
    
    // Attributi e funzioni membro

    std::size_t k_;
    std::size_t sequence_count_ = 0;
    std::size_t scanned_kmers_ = 0;
    std::unordered_map<std::string, GenomicPosition> first_positions_;
    // funzione per indicizzare i k-mer di una sequenza, memorizzando la prima occorrenza di ciascun k-mer canonico
    void index_sequence(const std::string& sequence, std::size_t sequence_id);
   // Funzione per ottenere il k-mer canonico e determinare se è in direzione forward
    static std::string canonical_kmer(const std::string& kmer, bool& is_forward);
};

#endif
