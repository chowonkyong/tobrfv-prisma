# ToBRFV PRISMA curation and metadata audit

This repository holds the code and supplementary tables for a PRISMA guided
curation of global *Tobamovirus fructirugosum* (tomato brown rugose fruit
virus, ToBRFV) sequence records from NCBI nuccore.

The goal is simple. Other researchers should be able to use public ToBRFV
records easily and safely. The code cleans the records, checks the metadata,
and separates complete genomes from short fragments.

## Data

- Database: NCBI nuccore
- Retrieval date: 1 December 2026
- Query: `("Tobamovirus fructirugosum"[Organism] OR "Tomato brown rugose fruit virus"[All Fields])`
- Records retrieved: 1,571
- Records included after screening: 855
  - Complete genomes (at least 6,000 nt): 512
  - Near complete genomes (4,500 to 5,999 nt): 2
  - Partial sequences (below 4,500 nt): 341

All source records are public. The curated accession list and metadata are
in Supplementary Table S1.

## Main result

In 178 of 707 comparable records (25.18%), the sample country and the
submitter country differ. Records with no independently derived submitter
country (n = 141) were excluded from this calculation. They were not counted
as matches.

Record features did not predict this mismatch in held out sample countries.
Host, completeness stratum, sequence length, and year are not enough to flag
mismatches. Geographic work should use the sample country, not the submitter
country.

## Files

- `tobrfv_prisma.py` — record retrieval, screening, curation, audit, figures, and tables
- `mismatch_model.py` — validated model that tests whether record features predict country mismatch
- `supplementary/` — Supplementary Tables S1 to S4
- `requirements.txt` — Python packages

## How to run

Set your email for NCBI Entrez first. NCBI asks for a real email address.

```bash
export NCBI_EMAIL="your@email.address"
pip install -r requirements.txt
```

Then run the steps in order. Use your own working folder.

```bash
python3 tobrfv_prisma.py --base-dir ./work download
python3 tobrfv_prisma.py --base-dir ./work rebuild
python3 tobrfv_prisma.py --base-dir ./work trends
python3 tobrfv_prisma.py --base-dir ./work audit
python3 tobrfv_prisma.py --base-dir ./work complete
python3 tobrfv_prisma.py --base-dir ./work fig01 --variant tobrfv
python3 tobrfv_prisma.py --base-dir ./work fig02
python3 tobrfv_prisma.py --base-dir ./work fig03
python3 tobrfv_prisma.py --base-dir ./work fig04
python3 tobrfv_prisma.py --base-dir ./work figs1
python3 tobrfv_prisma.py --base-dir ./work fig05
python3 tobrfv_prisma.py --base-dir ./work fig06
python3 tobrfv_prisma.py --base-dir ./work fig07
python3 tobrfv_prisma.py --base-dir ./work tables
python3 mismatch_model.py --input ./work/03_tobrfv_stratified_records.tsv --out-dir ./work/results/mismatch_model
```

Note: a new download will not match the frozen dataset exactly. NCBI records
change over time. The numbers in the paper come from the 1 December 2026
retrieval. Supplementary Table S1 lists the exact accessions used.

## Citation

If you use this code or the curated list, please cite the paper and the
archived release (Zenodo DOI: [add DOI after the first release]).

## License

Code: MIT License. Supplementary tables: CC BY 4.0.
Source sequence records remain under the terms of NCBI GenBank.
