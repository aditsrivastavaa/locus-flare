# Example output

`MLH1/` is the output of

    python locus_flare.py MLH1 --out results

run on 29 Dec 2026 against AlphaFold DB model AF-P40692-F1 (version 6).

| File | What it is |
|---|---|
| `structure.html` | The 3D viewer. Open it in a browser (it needs internet to load 3Dmol.js). Red = positions with a pathogenic variant, blue = benign only, grey = everything else. Hover a residue to see its variants; a button recolours by AlphaFold confidence. |
| `summary.txt` | Counts, what was excluded and why, warnings |
| `positions.csv` | One row per residue that has a variant (755 of the 756 residues) |
| `variants.csv` | One row per unique missense variant (3,264), with its label, the pLDDT at that position, and whether it was recovered from protein notation |

`dropped_variants.csv` isn't here because nothing was dropped in this run, and the `.pdb` file is left out because
the tool downloads it each time.

## What this run found

- The model has 756 residues, 74% of them with pLDDT of 70 or more (383 at 90+, 173 at 70-89, 47 at 50-69, 153 below 50).
- 3,310 missense records turned into 3,264 unique variants. 204 are pathogenic (at 115 positions) and 221 are benign
  (173 benign-only positions). 978 are uncertain or conflicting and 1,861 have no ClinVar label, so most of the
  protein stays grey. 15 positions have both a pathogenic and a benign variant.
- 16 variants were recovered from the record's protein notation because the record's own fields held nucleotide
  coordinates.
- 572 records were excluded before mapping: 269 frameshifts, 182 stop-gains, 63 stop codons the API labels
  "missense", 32 in-frame deletions, and 26 others (initiator codon, insertion, stop-lost, delins and so on).
- The model's sequence is identical to the sequence the variants are numbered on, and no variant had a wild-type
  residue that disagreed with the structure.
- 900 variants (28%) sit in regions below pLDDT 70, 19 of them pathogenic. Their positions aren't reliable, which is
  why the summary warns about it.

## Reading `summary.txt`

- **Records excluded before mapping** lists the reason for each exclusion. `not_missense:<type>` means the record's
  consequence type isn't missense (frameshift, stop gained, and so on). `stop_codon_labelled_missense` is a stop
  codon the API calls missense. `nucleotide_coordinates_only` is a record with only a `c.` notation.
- **Accepted with no notation to check against** counts records taken at face value. It is 0 here.
- **Variants in low-confidence regions** is a share of variants. The residue breakdown under "Residues by pLDDT" is
  a share of the protein. They aren't the same number.
