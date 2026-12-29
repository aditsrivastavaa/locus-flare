# Locus Flare

Puts known disease variants on a protein's 3D structure. You give it a gene name, it pulls the missense
variants ClinVar has labelled for that gene, downloads the AlphaFold model, and writes an interactive 3D view
(pathogenic positions in red, benign in blue) plus a few tables.

This is stage 1, the mapping. Stage 2 will test whether pathogenic variants really cluster in space or just
sit in the buried core of the protein. There are no results for that yet, see
[`stage2_sanity_check/`](stage2_sanity_check/README.md).

## Running it

```bash
pip install -r requirements.txt
python locus_flare.py MLH1 TP53 --out results
```

Open `results/MLH1/structure.html` in a browser (it needs internet to load the 3Dmol.js viewer). A finished
example is in [`examples/MLH1/`](examples/MLH1/). I've run it on Python 3.12 and in Google Colab.

Options: `--labels all` uses every label source the API merges together instead of only ClinVar, and
`--plddt-min` changes the confidence cut-off used for the low-confidence count (default 70).

## What it writes

For each gene, in `<out>/<GENE>/`:

- `structure.html`: the 3D viewer. Hover a residue to see its variants. A button recolours by AlphaFold confidence.
- `summary.txt`: counts, what was excluded and why, warnings.
- `positions.csv`: one row per residue that has a variant.
- `variants.csv`: one row per unique missense variant, with its label and the pLDDT at that position.
- `dropped_variants.csv`: variants left out after the checks (only written if there are any).
- the AlphaFold `.pdb` file.

If you run several genes there is also a `summary.csv` with one row per gene.

## Test run

Run on 27 Dec 2026 with AlphaFold DB model version 6. Counts are unique single-residue missense variants
with ClinVar-sourced labels. Most variants have no ClinVar label or an uncertain one, so they stay grey.

| Gene | UniProt | Pathogenic | Benign | Recovered from protein notation | Records excluded |
|---|---|---:|---:|---:|---:|
| MLH1 | P40692 | 204 | 221 | 16 | 572 |
| MSH2 | P43246 | 141 | 755 | 26 | 983 |
| TP53 | P04637 | 347 | 162 | 13 | 1380 |
| BRCA1 | P38398 | 220 | 1131 | 19 | 786 |
| CFTR | P13569 | 352 | 26 | 211 | 869 |
| SOD1 | P00441 | 102 | 1 | 15 | 19 |

None of the six runs had a variant whose wild-type residue disagreed with the structure, or that fell outside it.
Only these six genes have been run against the live services; the tests use mocked data.
The maps are only as good as the labels: SOD1 has one benign variant and CFTR 26, so those maps are almost all
red. Most of the excluded records are not missense at all. For TP53, 915 of them are frameshifts and 137 are
stop codons the API calls "missense".

## How it works

1. The gene symbol has to be the primary gene name of a reviewed human UniProt entry. A looser search for GCK
   also returned a different kinase, which is why it's strict.
2. Variants and their clinical significance come from the EBI Proteins API. Only labels that come from ClinVar
   are used by default.
3. The API's variant records are messy, so each one is sorted out before it goes on the map. Sometimes the
   begin/wildType/alternativeSequence fields hold cDNA positions and DNA bases (`1306 G>A`) and the actual protein
   change (`p.A436T`) only appears in the `locations` list. A, C, G and T are also amino acid letters, so these
   look like normal substitutions. Frameshifts are stored the same way. So:
   - records whose consequence type isn't missense are dropped (frameshift, stop gained, and so on)
   - if a record has a protein notation, that decides the change; if the fields disagree with it the variant is
     recovered from the notation, as long as the cDNA position gives the same codon (ceil(c / 3))
   - stop codons labelled "missense" (`p.Ser131*`) and records with only a `c.` notation are dropped
   - records with no notation at all are taken as they are
   - duplicates are merged, and a variant with both pathogenic and benign labels becomes "uncertain / conflicting"

   `summary.txt` lists how many records fell into each case.
4. The AlphaFold model comes from the URL the API returns. Every variant's wild-type amino acid is checked against
   the model at that position. Mismatches are written to `dropped_variants.csv`, and the run stops if more than
   5% mismatch. The model's sequence is also compared with the
   reference sequence the variants are numbered on, and `summary.txt` says whether they are identical.
5. Each residue is coloured pathogenic first, then benign-only, then uncertain, then unlabelled. Variants in
   low-confidence regions (pLDDT under 70) are counted separately because the position isn't reliable there.

API responses are cached in `.locus_flare_cache/`, so repeat runs don't hit the servers again.

## Limitations

Data

- Only missense variants are shown. Frameshifts, stop codons, in-frame insertions and deletions, and anything
  outside the coding sequence are left out, so "pathogenic" here means pathogenic missense variants, not every
  pathogenic variant in the gene.
- Most variants have no ClinVar label (for MLH1 more than half), so the coloured positions are only part of what
  is known.
- Only the ClinVar label is used. Review status (one submitter or an expert panel) is ignored, "likely pathogenic"
  counts as pathogenic and "likely benign" as benign, and labels vary in quality between genes and sometimes conflict.
- Labels come through the EBI Proteins API, so they may not match the current ClinVar release.
- The API's records are inconsistent (see How it works). The rules were written from what showed up in six genes,
  and a gene with a record type I haven't seen could behave differently. Records with no notation at all are taken
  at face value, so only the wild-type check applies to them; none of the six genes I ran had any, and
  `summary.txt` reports the count. Everything excluded is counted there too.

Structure

- AlphaFold models are single-chain predictions. They say nothing about complexes, ligands, DNA or changes in shape.
- Residues with pLDDT under 70 (often disordered loops) are still mapped, but their positions aren't reliable.
  For MLH1 that covers about 900 of 3,264 variants.
- Positions use the canonical UniProt sequence. Variants numbered against another isoform are dropped by the
  wild-type check, or stop the run if there are too many.
- Proteins too long for a single AlphaFold model aren't handled: only the first model is read, and the run stops
  if the numbering check fails. I haven't tried one.

What the map does and doesn't show

- Colours are per residue, not per variant. A residue is red if any pathogenic variant sits there, even when other
  variants at the same position are benign (15 positions in MLH1).
- It shows where known variants are. It doesn't test whether they cluster, say that a region is functionally
  important, or work as a clinical tool. Testing for clustering is the planned stage 2.

## Tests

```bash
python -m pytest
```

31 tests, all offline with mocked API responses. They cover label handling, gene lookup, the cases above
(including a DNA letter that happens to match the residue at that position), the wild-type check, and the output files.

## Data and tools

- Variants: [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/), through the EBI Proteins API (Nightingale et al., 2017, doi:10.1093/nar/gkx237)
- Proteins: [UniProt](https://www.uniprot.org/) (UniProt Consortium, 2023, doi:10.1093/nar/gkac1052)
- Structures: [AlphaFold DB](https://alphafold.ebi.ac.uk/) (Jumper et al., 2021, doi:10.1038/s41586-021-03819-2; Varadi et al., 2022, doi:10.1093/nar/gkab1061)
- Viewer: [3Dmol.js](https://3dmol.csb.pitt.edu/) (Rego & Koes, 2015, doi:10.1093/bioinformatics/btu829)

MIT licence, see `LICENSE`. Adit Srivastava.
