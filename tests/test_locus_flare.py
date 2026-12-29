# all web calls are mocked, these run offline
import re

import pandas as pd
import pytest

import locus_flare as lf

SEQ = "MARGLKDE"                       # toy protein, residues 1-8
PLDDT = [95, 95, 90, 90, 60, 85, 85, 85]   # residue 5 is low confidence
THREE = {"M": "MET", "A": "ALA", "R": "ARG", "G": "GLY", "L": "LEU", "K": "LYS", "D": "ASP", "E": "GLU"}


def toy_pdb():
    lines = []
    for i, (aa, b) in enumerate(zip(SEQ, PLDDT), start=1):
        lines.append(f"ATOM  {i:5d}  CA  {THREE[aa]} A{i:4d}    {i * 3.8:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{b:6.2f}           C")
    return "\n".join(lines) + "\nEND\n"


def feat(pos, wt, alt, sig=None, src="ClinVar"):
    f = {"type": "VARIANT", "begin": str(pos), "end": str(pos), "wildType": wt, "alternativeSequence": alt}
    if sig:
        f["clinicalSignificances"] = [{"type": sig, "sources": [src]}]
    return f


FEATURES = [
    feat(2, "A", "V", "Pathogenic"), feat(2, "A", "V", "Pathogenic"),        # duplicate record
    feat(3, "R", "H", "Benign"), feat(3, "R", "C", "Likely pathogenic"),     # R3 has both classes
    feat(4, "G", "D"),                                                       # no label
    feat(5, "L", "P", "Uncertain significance"),                             # low confidence
    feat(6, "Q", "E", "Pathogenic"),                                         # wrong wild type (structure has K)
    feat(99, "A", "V", "Pathogenic"),                                        # past the end of the protein
    {"type": "VARIANT", "begin": "1", "end": "1", "wildType": "M", "alternativeSequence": "?"},   # start loss
    {"type": "VARIANT", "begin": "7", "end": "7", "wildType": "D", "alternativeSequence": "*"},   # stop
    {"type": "VARIANT", "begin": "7", "end": "8", "wildType": "D", "alternativeSequence": "E"},   # multi-residue
]


@pytest.fixture
def fake_web(monkeypatch, tmp_path):
    monkeypatch.setattr(lf, "CACHE_DIR", str(tmp_path / "cache"))

    def fake(url, params=None, headers=None, as_json=True, **kw):
        if "rest.uniprot.org" in url:
            return {"results": [{"primaryAccession": "Q00001", "genes": [{"geneName": {"value": "OTHER"}}]},
                                {"primaryAccession": "P00001", "genes": [{"geneName": {"value": "TOY"}}]}]}
        if "proteins/api/variation" in url:
            return {"features": FEATURES}
        if "alphafold.ebi.ac.uk/api/prediction" in url:
            return [{"entryId": "AF-P00001-F1", "latestVersion": 6, "pdbUrl": "https://example.org/toy.pdb"}]
        if url == "https://example.org/toy.pdb":
            return toy_pdb()
        raise AssertionError(f"unexpected URL {url}")

    monkeypatch.setattr(lf, "cached_get", fake)


@pytest.mark.parametrize("sigs, expected", [
    ([{"type": "Pathogenic"}], "pathogenic"),
    ([{"type": "Likely pathogenic"}], "pathogenic"),
    ([{"type": "Benign"}, {"type": "Likely benign"}], "benign"),
    ([{"type": "Pathogenic"}, {"type": "Benign"}], "other"),
    ([{"type": "Uncertain significance"}], "other"),
    ([{"type": "Conflicting classifications of pathogenicity"}], "other"),
    ([], "none"),
    (None, "none"),
])
def test_classify(sigs, expected):
    assert lf.classify(sigs) == expected


def test_classify_clinvar_ignores_other_sources():
    assert lf.classify_clinvar([{"type": "Pathogenic", "sources": ["UniProt"]}]) == "none"
    mixed = [{"type": "Pathogenic", "sources": ["ClinVar"]}, {"type": "Benign", "sources": ["Ensembl"]}]
    assert lf.classify_clinvar(mixed) == "pathogenic"


def test_merge_labels():
    assert lf.merge_labels(["pathogenic", "benign"]) == "other"
    assert lf.merge_labels(["none", "pathogenic"]) == "pathogenic"
    assert lf.merge_labels(["none", "other"]) == "other"
    assert lf.merge_labels(["none"]) == "none"


def test_gene_lookup_requires_primary_name(fake_web):
    assert lf.gene_to_uniprot("TOY") == "P00001"
    with pytest.raises(ValueError):
        lf.gene_to_uniprot("NOPE")


def test_fetch_variants_filters_and_merges(fake_web):
    v, n_records, qc = lf.fetch_variants("P00001")
    assert n_records == 8                           # start-loss, stop and multi-residue records excluded
    assert len(v) == 7                              # duplicate A2V collapsed
    assert set(v.variant) == {"A2V", "R3H", "R3C", "G4D", "L5P", "Q6E", "A99V"}
    assert v.set_index("variant").label["A2V"] == "pathogenic"


def test_all_labels_mode_uses_every_source(monkeypatch, fake_web):
    feats = [feat(2, "A", "V", "Pathogenic", src="UniProt")]
    monkeypatch.setattr(lf, "cached_get", lambda *a, **k: {"features": feats})
    assert lf.fetch_variants("X", labels="clinvar")[0].label.iloc[0] == "none"
    assert lf.fetch_variants("X", labels="all")[0].label.iloc[0] == "pathogenic"


def test_end_to_end(fake_web, tmp_path):
    out = tmp_path / "out"
    s = lf.analyze("TOY", str(out), min_match=0.5)       # only a handful of variants, so loosen the 95% check
    assert (s["n_records"], s["n_unique"]) == (8, 7)
    assert s["n_outside"] == 1 and s["n_mismatch"] == 1
    assert s["n_pathogenic"] == 2 and s["n_benign"] == 1 and s["n_other"] == 1 and s["n_none"] == 1
    assert s["pos_pathogenic"] == 2 and s["pos_mixed"] == 1
    assert s["n_lowconf"] == 1 and s["n_lowconf_pathogenic"] == 0

    pos = pd.read_csv(out / "positions.csv").set_index("position")
    assert pos.position_class[2] == "pathogenic" and pos.position_class[3] == "pathogenic"
    assert pos.position_class[4] == "no_clinvar_label" and pos.position_class[5] == "uncertain_or_conflicting"
    dropped = pd.read_csv(out / "dropped_variants.csv")
    assert dict(zip(dropped.variant, dropped.reason)) == {"Q6E": "wild_type_mismatch", "A99V": "outside_structure"}

    for name in ["structure.html", "variants.csv", "summary.txt", "P00001.pdb"]:
        assert (out / name).exists()
    page = (out / "structure.html").read_text()
    assert "TOY" in page and "const PATH = [2, 3];" in page
    assert "Hover over a residue to see its variants.<br>" in page
    assert re.search(r"const BEN = \[\];", page)
    summary = (out / "summary.txt").read_text()
    assert "2 variants at 2 positions" in summary and "does not show" in summary
    assert "Accepted with no notation to check against: 8 records" in summary


def test_numbering_mismatch_raises(fake_web, tmp_path):
    with pytest.raises(RuntimeError, match="numbering mismatch"):
        lf.analyze("TOY", str(tmp_path / "bad"), min_match=0.95)    # 1 of 6 in-range variants has the wrong wild type


def rec(begin, wt, alt, consequence, locs, sig="Pathogenic"):
    f = {"type": "VARIANT", "begin": str(begin), "end": str(begin), "wildType": wt, "alternativeSequence": alt,
         "consequenceType": consequence, "locations": [{"loc": l, "seqId": "ENST1"} for l in locs]}
    if sig:
        f["clinicalSignificances"] = [{"type": sig, "sources": ["ClinVar"]}]
    return f


@pytest.mark.parametrize("record, expected_change, expected_status", [
    # normal one
    (rec(3, "R", "H", "missense", ["p.Arg3His"]), (3, "R", "H"), "as_reported"),
    # cDNA coordinates in the fields, real change only in the p. notation
    (rec(1306, "G", "A", "missense", ["c.1306G>A", "p.A436T"]), (436, "A", "T"), "recovered_from_protein_notation"),
    (rec(121, "G", "T", "missense", ["c.121G>T", "p.D41Y", "p.Asp41Tyr"]), (41, "D", "Y"), "recovered_from_protein_notation"),
    # c.20 is codon 7 but the protein notation says residue 3
    (rec(20, "G", "T", "missense", ["c.20G>T", "p.R3L"]), None, "inconsistent_cdna_protein_position"),
    # one of the transcripts agrees, keep it
    (rec(20, "G", "T", "missense", ["c.20G>T", "c.8G>T", "p.R3L"]), (3, "R", "L"), "recovered_from_protein_notation"),
    # frameshift stored like a substitution
    (rec(8, "I", "R", "frameshift", ["p.Ile8Argfs"]), None, "not_missense"),
    # stop with DNA letters that are also amino-acid letters
    (rec(763, "A", "T", "stop gained", ["c.763A>T", "p.K255*"]), None, "not_missense"),
    # labelled missense but it's a stop codon (both spellings show up)
    (rec(1795, "G", "T", "missense", ["c.1795G>T", "p.E599*"]), None, "stop_codon_labelled_missense"),
    (rec(157, "Y", "*", "missense", ["p.Tyr157Ter", "c.471C>G"]), None, "stop_codon_labelled_missense"),
    # DNA letters, and residue 4 happens to be G so a plain wild-type check lets it through
    (rec(4, "G", "T", "missense", ["c.4G>T"]), None, "nucleotide_coordinates_only"),
    # two different protein changes, can't tell which is right
    (rec(50, "G", "T", "missense", ["p.R3L", "p.K6E"]), None, "conflicting_protein_notation"),
    # no notation at all, take the fields as they are
    (rec(3, "R", "H", None, []), (3, "R", "H"), "as_reported_no_notation"),
    # start loss
    ({"type": "VARIANT", "begin": "1", "end": "1", "wildType": "M", "alternativeSequence": "?"}, None, "not_single_residue_missense"),
])
def test_resolve_variant(record, expected_change, expected_status):
    assert lf.resolve_variant(record) == (expected_change, expected_status)


def test_nucleotide_records_do_not_leak_into_the_map(monkeypatch, fake_web, tmp_path):
    feats = [rec(3, "R", "H", "missense", ["p.Arg3His"], "Benign"),
             rec(4, "G", "T", "missense", ["c.4G>T"]),                       # passes a naive wild-type check
             rec(2, "A", "V", "stop gained", ["c.2A>T", "p.A1*"]),            # residue 2 is A, same trap
             rec(8, "G", "T", "missense", ["c.8G>T", "p.R3L"])]               # recovered as R3L (ceil(8/3) = 3)
    monkeypatch.setattr(lf, "cached_get", lambda url, **k: (
        {"features": feats} if "variation" in url else
        [{"entryId": "E", "latestVersion": 1, "pdbUrl": "https://example.org/toy.pdb"}] if "prediction" in url else
        toy_pdb()))
    v, n, qc = lf.fetch_variants("P00001")
    assert set(v.variant) == {"R3H", "R3L"}
    assert bool(v.set_index("variant").recovered["R3L"]) and not bool(v.set_index("variant").recovered["R3H"])
    assert qc["nucleotide_coordinates_only"] == 1 and qc["not_missense:stop gained"] == 1 and qc["recovered_from_protein_notation"] == 1


def test_reference_sequence_check(monkeypatch, tmp_path):
    def run(seq):
        def fake(url, **k):
            if "rest.uniprot.org" in url:
                return {"results": [{"primaryAccession": "P00001", "genes": [{"geneName": {"value": "TOY"}}]}]}
            if "proteins/api/variation" in url:
                return {"sequence": seq, "features": FEATURES}
            if "alphafold.ebi.ac.uk/api/prediction" in url:
                return [{"entryId": "E", "latestVersion": 1, "pdbUrl": "https://example.org/toy.pdb"}]
            return toy_pdb()
        monkeypatch.setattr(lf, "cached_get", fake)
        return lf.analyze("TOY", str(tmp_path / str(seq)), min_match=0.5)

    same = run(SEQ)
    assert "identical" in same["seq_check"] and not any("differs" in w for w in same["warnings"])
    diff = run("MARGLKDQ")
    assert "DIFFERS" in diff["seq_check"] and any("differs" in w for w in diff["warnings"])
    assert run(None)["seq_check"].startswith("not checked")


def test_confidence_bands_and_share_of_variants(fake_web, tmp_path):
    s = lf.analyze("TOY", str(tmp_path / "o"), min_match=0.5)
    assert s["bands"] == dict(very_high=4, confident=3, low=1, very_low=0)     # PLDDT = 95 95 90 90 60 85 85 85
    assert abs(s["pct_lowconf"] - 1 / 5) < 1e-9                                 # 1 of 5 mapped variants is at residue 5
    text = (tmp_path / "o" / "summary.txt").read_text()
    assert "Residues by pLDDT: >=90: 4, 70-89: 3, 50-69: 1, <50: 0" in text and "20% of mapped variants" in text
