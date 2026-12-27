# Locus Flare

Map ClinVar-labelled missense variants for human genes onto their AlphaFold predicted structures, and get an
interactive 3D view plus tidy tables, from one command.

> \*\*Status:\*\* Part 1 (mapping) is complete and tested. Part 2 (a statistical check of whether variants
> really cluster in 3D, beyond protein burial) is in development; see
> \[`part2\_sanity\_check/`](part2\_sanity\_check/README.md). No Part 2 results are claimed here.

## Quick start

```bash
pip install -r requirements.txt
python locus\_flare.py MLH1 TP53 --out results
```

Open `results/MLH1/structure.html` in a browser (an internet connection is needed to load the 3Dmol.js viewer). A finished example is in [`examples/MLH1/`](examples/MLH1/).
Tested on Python 3.12 and in Google Colab.

## What you get per gene

|File|Contents|
|-|-|
|`structure.html`|Interactive 3D model. Red = positions with ClinVar-pathogenic missense variants, blue = benign-only, grey = other. Hover a residue to list its variants. A button recolours by AlphaFold confidence (pLDDT).|
|`summary.txt`|Counts, structure version, what was excluded and why, warnings, run time|
|`positions.csv`|One row per variant-carrying residue: class, pLDDT, variant names|
|`variants.csv`|One row per unique missense variant with label, pLDDT, and whether it was recovered from protein notation|
|`dropped\_variants.csv`|Variants excluded after resolution, with a reason (wild-type disagreed with the structure, or position outside the structure)|
|`<UniProt>.pdb`|The AlphaFold model used|
|`../summary.csv`|One row per gene when several genes are run together|

Options: `--labels all` (use every label source the API aggregates instead of ClinVar only),
`--plddt-min 70` (confidence threshold used for flagging).

## Results of a test run (27 Dec 2026, AlphaFold DB model version 6)

Numbers are unique single-residue missense variants mapped onto the structure, using ClinVar-sourced labels.
Most variants carry no ClinVar label or an uncertain one, so they are not coloured.

|Gene|UniProt|Pathogenic|Benign|Recovered from protein notation|Records excluded before mapping|
|-|-|-:|-:|-:|-:|
|MLH1|P40692|204|221|16|572|
|MSH2|P43246|141|755|26|983|
|TP53|P04637|347|162|13|1380|
|BRCA1|P38398|220|1131|19|786|
|CFTR|P13569|352|26|211|869|
|SOD1|P00441|102|1|15|19|

All six runs mapped every retained variant with a matching wild-type residue (0 mismatches, 0 outside the structure).
Maps are only as informative as the labels: SOD1 has a single benign variant and CFTR 26, so those maps are
almost entirely red. For example, of TP53's excluded records, 915 were frameshifts and 137 were stop codons that the
API labels "missense" (see below).

## How it works

1. **Gene to protein.** The symbol must be the *primary* gene name of a reviewed human UniProt entry.
(A looser search once matched a different kinase that is also nicknamed "GCK".)
2. **Variants.** Missense variants and clinical significance come from the EBI Proteins API.
By default only labels whose source is **ClinVar** are used. The API sometimes stores cDNA coordinates
and DNA bases (e.g. `1306 G>A`) in the amino-acid fields, with the real change only in the record's
`p.` notation (`p.A436T`), and A, C, G and T are also amino-acid letters, so a simple "is this an amino
acid?" test lets such records through. Frameshifts are also stored as `p.Ile8Argfs` in the same fields.
Each record is therefore resolved explicitly:
non-missense consequence types are excluded; a protein-level notation is treated as the truth (the record
is *recovered* from it when its own fields disagree, or excluded if the notations conflict);
a recovered record's cDNA position must also match its protein position (codon = ceil(c / 3));
stop codons that the API labels "missense" (`p.Ser131\*`) and records with only nucleotide notation are excluded.
Duplicate records for one variant are merged; contradictory labels become "uncertain / conflicting".
Counts of each case, by reason, go into `summary.txt`.
3. **Structure.** The AlphaFold DB model is downloaded using the URL the API returns.
4. **Consistency check.** Each variant's wild-type amino acid must match the structure at that position.
Mismatches are dropped and listed; if more than 5% mismatch the run stops (isoform or fragment problem).
5. **Mapping.** Each residue is classed pathogenic > benign-only > uncertain/conflicting > no label.
Variants in low-confidence regions (pLDDT < 70) are counted and flagged because their positions are unreliable.

All web responses are cached in `.locus\_flare\_cache/`, failures name the gene and the reason, and nothing is invented
when a service is unavailable.

## Limitations

* Most variants carry no ClinVar label (for MLH1, over half), so the coloured positions are a minority of all known variants.
* Labels depend on ClinVar submissions, which are uneven across genes and can disagree.
* AlphaFold models are single-chain predictions; they say nothing about complexes or conformational change.
Positions in low-confidence (often disordered) regions are not reliable.
* Very long proteins may not be available as one AlphaFold model; the tool uses the first model returned and stops
if the numbering check fails. It has not been tested on such a protein.
* Variants recovered from protein notation rely on the record's own `p.` annotation; they pass the wild-type check
against the structure, but that check cannot prove a variant is correctly placed.
* A coloured map shows where known variants are. It does not show that a region is a functional hotspot, and it is
not a clinical tool.
* Tested on six genes (table above) plus mocked data in the unit tests, not on every human gene.

## Tests

```bash
python -m pytest
```

29 offline tests with mocked API responses cover label classification and merging, gene lookup, resolution of
nucleotide-coordinate, frameshift and stop-codon records (including the case where a DNA letter coincidentally
matches the residue at that position), the wild-type check, and output generation.

## References

1. UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Res.* 2023;51(D1):D523-D531. doi:10.1093/nar/gkac1052
2. Nightingale A, Antunes R, Alpi E, et al. The Proteins API: accessing key integrated protein and genome information. *Nucleic Acids Res.* 2017;45(W1):W539-W544. doi:10.1093/nar/gkx237
3. Landrum MJ, Lee JM, Benson M, et al. ClinVar: improving access to variant interpretations and supporting evidence. *Nucleic Acids Res.* 2018;46(D1):D1062-D1067. doi:10.1093/nar/gkx1153
4. Jumper J, Evans R, Pritzel A, et al. Highly accurate protein structure prediction with AlphaFold. *Nature.* 2021;596(7873):583-589. doi:10.1038/s41586-021-03819-2
5. Varadi M, Anyango S, Deshpande M, et al. AlphaFold Protein Structure Database: massively expanding the structural coverage of protein-sequence space with high-accuracy models. *Nucleic Acids Res.* 2022;50(D1):D439-D444. doi:10.1093/nar/gkab1061
6. Rego N, Koes D. 3Dmol.js: molecular visualization with WebGL. *Bioinformatics.* 2015;31(8):1322-1324. doi:10.1093/bioinformatics/btu829
7. Cock PJA, Antao T, Chang JT, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics.* 2009;25(11):1422-1423. doi:10.1093/bioinformatics/btp163

