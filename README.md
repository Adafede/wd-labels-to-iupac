# Wikidata-Labels-to-IUPAC Dataset

English Wikidata labels that OPSIN parses to a structure whose InChIKey matches the item's Wikidata InChIKey. The labels are not necessarily IUPAC names: they include trivial, CAS-style and salt names that OPSIN can parse.

## Statistics

- Total input: 1,341,787
- Processed: 1,341,787
- Matches: 838,633
- Success rate: 62.50%
- Date: 2025-10-16

"Total input" is the number of unique lowercased English labels returned by
the SPARQL query, after dropping invalid InChIKeys and labels whose rows carry
conflicting InChIKeys (only the first InChIKey seen is kept). "Success rate"
is matches / total input. It measures how many labels OPSIN parses to the same
InChIKey as Wikidata, not IUPAC-name correctness.

## Provenance

The committed data files and the statistics above were produced by **version
0.0.1** of `wd_labels_to_iupac.py` on 2025-10-16 (see the `metadata` block of
`chemical_matches.json`). The code in this repository and `.zenodo.json` are
version 0.0.2; the data have not been regenerated with it. The input is a live,
unpinned SPARQL query against the endpoint configured in the script
(currently `https://qlever.dev/api/wikidata`; the v0.0.1 configuration is not
in this repository's git history), so re-running the script gives different
counts. The committed `wikidata_reference.csv.tar.gz` is the snapshot that was used.

## Files

- `chemical_matches.csv.tar.gz`, `chemical_matches.json.tar.gz`: Successful conversions
- `wikidata_reference.csv.tar.gz`: Original Wikidata data
- `statistics.json`: Processing statistics
- `.zenodo.json`: Dataset metadata

## Usage

```bash
docker build -t wd-labels-to-iupac .
docker run -v $(pwd):/app/output wd-labels-to-iupac
```

## Citation

Adriano Rutz. (2025). Wikidata-Labels-to-IUPAC Conversion Dataset (0.0.1). Zenodo. <https://doi.org/10.5281/zenodo.17378415>

## Acknowledgments

- Egon Willighagen ([0000-0001-7542-0286](https://orcid.org/0000-0001-7542-0286)) for the original idea
- Wikidata contributors
- OPSIN and RDKit developers
