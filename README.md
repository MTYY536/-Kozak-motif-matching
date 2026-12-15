# -Kozak-motif-matching
Sequence extraction between the mTP and conserved domains and Kozak motif matching

## Analysis question
Whether the mechanism by which mTP-containing proteins in the genome achieve dual targeting via translation initiation from an internal start codon is widespread.
## Workflow

```text
mTP-containing protein sequences in the genome
-> Extract the amino acid linker sequences between the mTP and the conserved domain (including the first amino acid of the conserved domain)
-> Map the extracted amino acid sequences to their corresponding coding DNA sequences
-> Screen for linker DNA sequences harboring the core Kozak sequence motif and extract the corresponding protein IDs
```

## Inputs

| File | Purpose |
|---|---|
| `ZW protein.fasta` | Amino acid sequences of all genes in the genome of strain ZW03-4 |
| `ZW cds.txt` | Coding DNA sequences (CDSs) of the genome of strain ZW03-4 |
| `ZW_hitdata` | Conserved domain prediction results for all genes in the genome of strain ZW03-4 |
| `ZW_summary.txt` | mTP prediction results for all genes in the genome of strain ZW03-4 |
| `Sc protein.fasta` | Amino acid sequences of all genes in the genome of *S. cerevisiae* |
| `Sc_cds.txt` | Coding DNA sequences (CDSs) of the genome of *S. cerevisiae* |
| `Sc_hitdata` | Conserved domain prediction results for all genes in the genome of *S. cerevisiae* |
| `Sc_summary.txt` | mTP prediction results for all genes in the genome of *S. cerevisiae* |
| `Yl protein.fasta` | Amino acid sequences of all genes in the genome of *Y. lipolytica* |
| `Yl_cds.txt` | Coding DNA sequences (CDSs) of the genome of *Y. lipolytica* |
| `Yl_hitdata` | Conserved domain prediction results for all genes in the genome of *Y. lipolytica* |
| `Yl_summary.txt` | mTP prediction results for all genes in the genome of *Y. lipolytica* |

## Running the analysis

Adjust the arguments according to the target strain, actual filenames, and file paths during execution.

```bash
python pipeline_linker_kozak.py \
  --protein data/proteins.fasta \
  --cds data/cds.fasta \
  --cdd data/hitdata.txt \
  --targetp data/targetp_summary.txt \
  --out results \
  --prefix strain_ZW03_4
```

## Deposited outputs

- `ZW_mtp_domain_linkers.fasta` : Amino acid linker sequences between the mTP and the conserved domain (including the first amino acid) in strain ZW03-4.
- `ZW_mtp_domain_linkers_dna.fasta` : Corresponding DNA linker sequences between the mTP and the conserved domain (including the first amino acid) in strain ZW03-4.
- `ZW_kozak_full_sequences` : Protein IDs and corresponding full linker DNA sequences matching the core Kozak motif in strain ZW03-4.
- `Sc_mtp_domain_linkers.fasta` : Amino acid linker sequences between the mTP and the conserved domain (including the first amino acid) in *S. cerevisiae*.
- `Sc_mtp_domain_linkers_dna.fasta` : Corresponding DNA linker sequences between the mTP and the conserved domain (including the first amino acid) in *S. cerevisiae*.
- `Sc_kozak_full_sequences` : Protein IDs and corresponding full linker DNA sequences matching the core Kozak motif in *S. cerevisiae*.
- `Yl_mtp_domain_linkers.fasta` : Amino acid linker sequences between the mTP and the conserved domain (including the first amino acid) in *Y. lipolytica*.
- `Yl_mtp_domain_linkers_dna.fasta` : Corresponding DNA linker sequences between the mTP and the conserved domain (including the first amino acid) in *Y. lipolytica*.
- `Yl_kozak_full_sequences` : Protein IDs and corresponding full linker DNA sequences matching the core Kozak motif in *Y. lipolytica*.


 
