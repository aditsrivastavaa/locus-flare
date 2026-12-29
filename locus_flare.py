"""Locus Flare: put ClinVar missense variants on an AlphaFold structure.

    python locus_flare.py MLH1 TP53 --out results
"""
import argparse
import datetime
import hashlib
import html
import json
import logging
import os
import re
import sys
import time
from collections import Counter

import pandas as pd
import requests
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

__version__ = "0.1.0"
AA = set("ACDEFGHIKLMNPQRSTVWY")
CACHE_DIR = ".locus_flare_cache"
log = logging.getLogger("locus_flare")

# statuses from resolve_variant() for records that end up on the map
KEPT = ("as_reported", "as_reported_no_notation", "recovered_from_protein_notation")


def cached_get(url, params=None, headers=None, as_json=True, retries=3, timeout=60):
    os.makedirs(CACHE_DIR, exist_ok=True)
    key = hashlib.sha256((url + json.dumps(params or {}, sort_keys=True)).encode()).hexdigest()[:20]
    path = f"{CACHE_DIR}/{key}.{'json' if as_json else 'txt'}"
    if os.path.exists(path):
        with open(path) as f:
            return json.load(f) if as_json else f.read()
    for attempt in range(1, retries + 1):
        try:
            r = requests.get(url, params=params, headers=headers, timeout=timeout)
            if r.status_code == 200:
                with open(path, "w") as f:
                    f.write(json.dumps(r.json()) if as_json else r.text)
                return r.json() if as_json else r.text
            log.warning("HTTP %s from %s (attempt %d)", r.status_code, url, attempt)
            if r.status_code == 404:
                break
        except requests.RequestException as e:
            log.warning("%s on %s (attempt %d)", type(e).__name__, url, attempt)
        time.sleep(2 * attempt)
    raise RuntimeError(f"Failed to fetch {url}")


def gene_to_uniprot(gene):
    j = cached_get("https://rest.uniprot.org/uniprotkb/search",
                   params=dict(query=f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true",
                               fields="accession,gene_primary,protein_name,length", format="json"))
    hits = j.get("results", [])

    def primary(h):
        g = h.get("genes", [])
        return g[0].get("geneName", {}).get("value") if g else None

    # a plain search also returns entries that only list the symbol as a synonym
    # (GCK pulls in a different kinase), so the primary name has to match exactly
    exact = [h for h in hits if primary(h) == gene]
    if not exact:
        raise ValueError(f"'{gene}' is not the primary gene name of any reviewed human entry "
                         f"(candidates: {[(h['primaryAccession'], primary(h)) for h in hits]})")
    return exact[0]["primaryAccession"]


def classify(sigs):
    txt = " ".join(s.get("type", "") for s in (sigs or [])).lower()
    if not txt:
        return "none"
    path, ben = "pathogenic" in txt, "benign" in txt
    if path and not ben and "conflict" not in txt:
        return "pathogenic"
    if ben and not path and "conflict" not in txt:
        return "benign"
    return "other"          # uncertain, conflicting, risk factor, contradictory


def classify_clinvar(sigs):
    return classify([s for s in (sigs or []) if "ClinVar" in s.get("sources", [])])


def merge_labels(labels):
    # same variant can show up in several records; if they disagree it goes to "other"
    s = set(labels)
    if {"pathogenic", "benign"} <= s:
        return "other"
    for lab in ("pathogenic", "benign", "other"):
        if lab in s:
            return lab
    return "none"


_P3 = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")   # p.Ala436Thr
_P1 = re.compile(r"^p\.([A-Z])(\d+)([A-Z])$")                    # p.A436T


def protein_changes(f):
    out = set()
    for loc in f.get("locations") or []:
        text = loc.get("loc", "")
        m3, m1 = _P3.match(text), _P1.match(text)
        if m3:
            wt, pos, alt = seq1(m3.group(1)), int(m3.group(2)), seq1(m3.group(3))
        elif m1:
            wt, pos, alt = m1.group(1), int(m1.group(2)), m1.group(3)
        else:
            continue                      # stops, synonymous, delins...
        if wt in AA and alt in AA:
            out.add((pos, wt, alt))
    return out


_STOP = re.compile(r"^p\.(?:[A-Z][a-z]{2}|[A-Z])\d+(?:\*|Ter)$")         # p.Ser131* / p.Ser131Ter
_CDNA = re.compile(r"^c\.(\d+)[ACGT]>[ACGT]$")                          # c.1306G>A


def cdna_positions_agree(f, protein_pos):
    # codon number = ceil(c / 3). only simple substitutions are checked, and if a record
    # has several transcripts one agreeing is enough
    codons = set()
    for loc in f.get("locations") or []:
        m = _CDNA.match(loc.get("loc", ""))
        if m:
            codons.add((int(m.group(1)) + 2) // 3)
    return not codons or protein_pos in codons


def resolve_variant(f):
    # the api sometimes stores cDNA positions and DNA bases (1306 G>A) in begin/wildType/
    # alternativeSequence and only gives the real change (p.A436T) in `locations`. A, C, G and T
    # are also amino acid letters, so these pass a plain "is it an amino acid" check.
    # frameshifts are stored the same way (p.Ile8Argfs). so the p. notation decides.
    ct = (f.get("consequenceType") or "").lower()
    if ct and not ct.startswith("missense"):
        return None, "not_missense"
    wt, alt = f.get("wildType"), f.get("alternativeSequence")
    try:
        begin, end = int(f["begin"]), int(f["end"])
    except (KeyError, ValueError):
        begin = end = None
    prot = protein_changes(f)
    if prot:
        if begin is not None and begin == end and (begin, wt, alt) in prot:
            return (begin, wt, alt), "as_reported"
        if len(prot) == 1:
            change = next(iter(prot))
            if not cdna_positions_agree(f, change[0]):
                return None, "inconsistent_cdna_protein_position"
            return change, "recovered_from_protein_notation"
        return None, "conflicting_protein_notation"
    if any(_STOP.match(loc.get("loc", "")) for loc in f.get("locations") or []):
        return None, "stop_codon_labelled_missense"
    if any(loc.get("loc", "").startswith("c.") for loc in f.get("locations") or []):
        return None, "nucleotide_coordinates_only"
    if begin is not None and begin == end and wt in AA and alt in AA:
        return (begin, wt, alt), "as_reported_no_notation"
    return None, "not_single_residue_missense"


def fetch_variants(acc, labels="clinvar"):
    raw = cached_get(f"https://www.ebi.ac.uk/proteins/api/variation/{acc}",
                     headers={"Accept": "application/json"})
    label_fn = classify_clinvar if labels == "clinvar" else classify
    rows, qc = [], Counter()
    for f in raw.get("features", []):
        if f.get("type") != "VARIANT":
            continue
        change, status = resolve_variant(f)
        qc[f"not_missense:{f.get('consequenceType') or 'unknown'}" if status == "not_missense" else status] += 1
        if change is None:
            continue
        pos, wt, alt = change
        rows.append(dict(position=pos, wt=wt, alt=alt, label=label_fn(f.get("clinicalSignificances")),
                         recovered=(status == "recovered_from_protein_notation")))
    if not rows:
        raise RuntimeError("no single-residue missense variant records returned")
    df = pd.DataFrame(rows)
    uniq = df.groupby(["position", "wt", "alt"]).agg(label=("label", merge_labels),
                                                     recovered=("recovered", "max")).reset_index()
    uniq["variant"] = uniq.wt + uniq.position.astype(str) + uniq.alt
    return uniq, len(df), dict(qc)


def reference_sequence(acc):
    # the variation response carries the UniProt sequence its positions are numbered on (cached, no extra download)
    raw = cached_get(f"https://www.ebi.ac.uk/proteins/api/variation/{acc}", headers={"Accept": "application/json"})
    seq = raw.get("sequence")
    return seq if isinstance(seq, str) and seq else None


def fetch_structure(acc, outdir):
    pred = cached_get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    pred = pred[0] if isinstance(pred, list) else pred
    pdb_text = cached_get(pred["pdbUrl"], as_json=False)
    path = os.path.join(outdir, f"{acc}.pdb")
    with open(path, "w") as f:
        f.write(pdb_text)
    # TODO: very long proteins can come as several fragment models; only the first is used here
    chain = PDBParser(QUIET=True).get_structure(acc, path)[0]["A"]
    st = pd.DataFrame([dict(pos=r.id[1], aa=seq1(r.get_resname()), plddt=r["CA"].get_bfactor())
                       for r in chain if "CA" in r]).set_index("pos")
    meta = dict(entry=pred.get("entryId"), version=pred.get("latestVersion"))
    return st, pdb_text, meta


def map_variants(v, st, min_match=0.95):
    outside = v[~v.position.isin(st.index)].copy()
    outside["reason"] = "outside_structure"
    v = v[v.position.isin(st.index)].copy()
    if v.empty:
        raise RuntimeError("no variants fall inside the structure's residue range")
    v["struct_aa"] = v.position.map(st.aa)
    mism = v[v.wt != v.struct_aa].copy()
    mism["reason"] = "wild_type_mismatch"
    ok = v[v.wt == v.struct_aa].drop(columns="struct_aa").copy()
    match = len(ok) / len(v)
    if match < min_match:
        raise RuntimeError(f"numbering mismatch: only {match:.1%} of wild-type residues match the structure "
                           "(different isoform, or a fragmented AlphaFold model)")
    ok["plddt"] = ok.position.map(st.plddt).round(1)
    return ok, mism, outside


def summarize_positions(ok, st):
    rows = []
    for pos, g in ok.groupby("position"):
        n = {lab: int((g.label == lab).sum()) for lab in ("pathogenic", "benign", "other", "none")}
        if n["pathogenic"]:
            cls = "pathogenic"
        elif n["benign"]:
            cls = "benign_only"
        elif n["other"]:
            cls = "uncertain_or_conflicting"
        else:
            cls = "no_clinvar_label"
        rows.append(dict(position=int(pos), residue=st.loc[pos, "aa"], plddt=round(float(st.loc[pos, "plddt"]), 1),
                         position_class=cls, n_pathogenic=n["pathogenic"], n_benign=n["benign"],
                         n_uncertain_or_conflicting=n["other"], n_no_label=n["none"],
                         pathogenic_and_benign=bool(n["pathogenic"] and n["benign"]),
                         variants=", ".join(sorted(g.variant))))
    return pd.DataFrame(rows)


def write_viewer(path, pdb_text, pos_df, gene, acc):
    path_pos = [int(p) for p in pos_df[pos_df.position_class == "pathogenic"].position]
    ben_pos = [int(p) for p in pos_df[pos_df.position_class == "benign_only"].position]
    info = {}
    for _, r in pos_df.iterrows():
        names = r.variants.split(", ")
        shown = ", ".join(names[:6]) + (f" (+{len(names) - 6} more)" if len(names) > 6 else "")
        info[int(r.position)] = f"{shown} [{r.position_class.replace('_', ' ')}]"
    page = f"""<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>{html.escape(gene)} variants on AlphaFold</title>
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<style>body{{font-family:sans-serif;margin:16px}} button{{margin-right:6px}}
.sw{{display:inline-block;width:12px;height:12px;margin:0 4px 0 12px;vertical-align:middle}}</style></head>
<body>
<h3>{html.escape(gene)} ({html.escape(acc)}): ClinVar missense variants on the AlphaFold model</h3>
<p><button onclick="showVariants()">Colour by variant class</button>
<button onclick="showConfidence()">Colour by AlphaFold confidence (pLDDT)</button>
<span id="legend"></span></p>
<div id="v" style="width:900px;height:620px;position:relative;border:1px solid #ccc"></div>
<p style="font-size:13px;color:#555">Hover over a residue to see its variants.<br>
Positions with variants in low-confidence regions (pLDDT &lt; 70) are not reliably placed. Colours reflect
ClinVar-sourced labels only; this is simply an annotation view, not evidence of any mechanism.</p>
<script>
const INFO = {json.dumps(info)};
const PATH = {json.dumps(path_pos)};
const BEN = {json.dumps(ben_pos)};
const v = $3Dmol.createViewer("v", {{backgroundColor: "white"}});
v.addModel({json.dumps(pdb_text)}, "pdb");
function legend(items) {{
  document.getElementById("legend").innerHTML = items.map(
    i => '<span class="sw" style="background:' + i[0] + '"></span>' + i[1]).join("");
}}
function showVariants() {{
  v.setStyle({{}}, {{cartoon: {{color: "lightgrey"}}}});
  if (PATH.length) v.setStyle({{resi: PATH}}, {{cartoon: {{color: "red"}}}});
  if (BEN.length) v.setStyle({{resi: BEN}}, {{cartoon: {{color: "royalblue"}}}});
  legend([["red", "pathogenic"], ["royalblue", "benign only"], ["lightgrey", "other / no variant"]]);
  v.render();
}}
function plddtColor(a) {{ const b = a.b; return b > 90 ? "#0053d6" : b > 70 ? "#65cbf3" : b > 50 ? "#ffdb13" : "#ff7d45"; }}
function showConfidence() {{
  v.setStyle({{}}, {{cartoon: {{colorfunc: plddtColor}}}});
  legend([["#0053d6", "&gt;90"], ["#65cbf3", "70-90"], ["#ffdb13", "50-70"], ["#ff7d45", "&lt;50"]]);
  v.render();
}}
v.setHoverable({{}}, true,
  function(atom, viewer) {{
    if (!atom.label) {{
      const extra = INFO[atom.resi] ? ": " + INFO[atom.resi] : "";
      atom.label = viewer.addLabel(atom.resn + atom.resi + extra,
        {{position: atom, backgroundColor: "black", backgroundOpacity: 0.8, fontColor: "white"}});
    }}
  }},
  function(atom, viewer) {{
    if (atom.label) {{ viewer.removeLabel(atom.label); delete atom.label; }}
  }});
showVariants(); v.zoomTo(); v.render();
</script></body></html>"""
    with open(path, "w") as f:
        f.write(page)


def write_summary(path, s):
    excluded = {k: n for k, n in sorted(s["qc"].items()) if k not in KEPT}
    L = [f"Locus Flare Stage 1 (mapping) v{__version__}  |  {s['gene']} (UniProt {s['uniprot']})",
         f"Run: {s['run_time']}",
         f"Structure: AlphaFold {s['alphafold']['entry']} (version {s['alphafold']['version']}), "
         f"{s['n_residues']} residues, {s['pct_confident']:.0%} with pLDDT >= {s['plddt_min']}",
         f"Residues by pLDDT: >=90: {s['bands']['very_high']}, 70-89: {s['bands']['confident']}, "
         f"50-69: {s['bands']['low']}, <50: {s['bands']['very_low']}",
         f"Reference sequence check: {s['seq_check']}",
         f"Labels: {s['label_source']}", "",
         f"Missense records: {s['n_records']}  ->  unique variants: {s['n_unique']}",
         f"  pathogenic:                  {s['n_pathogenic']} variants at {s['pos_pathogenic']} positions",
         f"  benign:                      {s['n_benign']} variants (benign-only positions: {s['pos_benign_only']})",
         f"  uncertain / conflicting:     {s['n_other']}",
         f"  no label from this source:   {s['n_none']}",
         f"Positions carrying both pathogenic and benign variants: {s['pos_mixed']}",
         f"Recovered from protein-level notation (record coordinates were nucleotide-based): {s['n_recovered']} variants",
         f"Accepted with no notation to check against: {s['qc'].get('as_reported_no_notation', 0)} records",
         f"Records excluded before mapping: {s['n_excluded_records']} " + str(excluded), "",
         f"Variants in low-confidence regions (pLDDT < {s['plddt_min']}): {s['n_lowconf']} "
         f"({s['pct_lowconf']:.0%} of mapped variants; of which pathogenic: {s['n_lowconf_pathogenic']}); "
         "positions there are not reliable",
         f"Excluded: {s['n_mismatch']} (wild-type residue disagreed with structure), "
         f"{s['n_outside']} (position outside the structure)", ""]
    if s["warnings"]:
        L += ["Warnings:"] + [f"  - {w}" for w in s["warnings"]] + [""]
    L += ["Note: labels are ClinVar-sourced clinical significance as aggregated by the EBI Proteins API.",
          "This is an annotation map of known variants on a predicted structure; it does not show",
          "that any variant is causal or that a region is a mechanistic hotspot."]
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")


def analyze(gene, outdir, labels="clinvar", plddt_min=70, min_match=0.95):
    os.makedirs(outdir, exist_ok=True)
    acc = gene_to_uniprot(gene)
    v, n_records, qc = fetch_variants(acc, labels)
    st, pdb_text, meta = fetch_structure(acc, outdir)
    ok, mism, outside = map_variants(v, st, min_match)
    dropped = pd.concat([mism, outside], ignore_index=True)
    pos_df = summarize_positions(ok, st)

    ok.sort_values(["position", "alt"]).to_csv(os.path.join(outdir, "variants.csv"), index=False)
    pos_df.to_csv(os.path.join(outdir, "positions.csv"), index=False)
    if len(dropped):
        dropped.to_csv(os.path.join(outdir, "dropped_variants.csv"), index=False)
    write_viewer(os.path.join(outdir, "structure.html"), pdb_text, pos_df, gene, acc)

    low = ok.plddt < plddt_min
    warnings = []
    if len(mism):
        warnings.append(f"{len(mism)} variants dropped for wild-type/structure mismatch (see dropped_variants.csv).")
    if len(outside):
        warnings.append(f"{len(outside)} variants lie outside the structure's residue range and were not mapped "
                        "(see dropped_variants.csv).")
    if (ok.label == "pathogenic").sum() == 0:
        warnings.append("No ClinVar-pathogenic missense variants found; the map shows no pathogenic positions.")
    if int(low.sum()) > 0.25 * len(ok):
        warnings.append("More than 25% of variants lie in low-confidence regions of the model.")

    ref_seq, model_seq = reference_sequence(acc), "".join(st.aa)
    if ref_seq is None:
        seq_check = "not checked (the API returned no sequence)"
    elif ref_seq == model_seq:
        seq_check = f"model sequence identical to the sequence the variants are numbered on ({len(ref_seq)} residues)"
    else:
        seq_check = "model sequence DIFFERS from the sequence the variants are numbered on"
        warnings.append("AlphaFold model sequence differs from the reference sequence used for variant positions; "
                        "check isoform/version before trusting positions.")
    p = st.plddt
    bands = dict(very_high=int((p >= 90).sum()), confident=int(((p >= 70) & (p < 90)).sum()),
                 low=int(((p >= 50) & (p < 70)).sum()), very_low=int((p < 50).sum()))

    now = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    s = dict(gene=gene, uniprot=acc, alphafold=meta, run_time=now,
             n_residues=len(st), plddt_min=plddt_min, pct_confident=float((st.plddt >= plddt_min).mean()),
             label_source=("ClinVar-sourced clinical significance via EBI Proteins API "
                           "(likely pathogenic counted as pathogenic, likely benign as benign)" if labels == "clinvar"
                           else "all sources aggregated by the EBI Proteins API (ClinVar, Ensembl, UniProt, TCGA)"),
             n_records=n_records, n_unique=len(v),
             n_pathogenic=int((ok.label == "pathogenic").sum()), n_benign=int((ok.label == "benign").sum()),
             n_other=int((ok.label == "other").sum()), n_none=int((ok.label == "none").sum()),
             pos_pathogenic=int((pos_df.position_class == "pathogenic").sum()),
             pos_benign_only=int((pos_df.position_class == "benign_only").sum()),
             pos_mixed=int(pos_df.pathogenic_and_benign.sum()),
             seq_check=seq_check, bands=bands, pct_lowconf=float(low.mean()),
             n_lowconf=int(low.sum()), n_lowconf_pathogenic=int((low & (ok.label == "pathogenic")).sum()),
             n_mismatch=len(mism), n_outside=len(outside), qc=qc,
             n_recovered=int(v.recovered.sum()),
             n_excluded_records=sum(n for k, n in qc.items() if k not in KEPT),
             warnings=warnings)
    write_summary(os.path.join(outdir, "summary.txt"), s)
    return s


def main(argv=None):
    ap = argparse.ArgumentParser(description="Map ClinVar-labelled missense variants onto an AlphaFold structure.")
    ap.add_argument("genes", nargs="+", help="HGNC gene symbols, e.g. MLH1 TP53")
    ap.add_argument("--out", default="results")
    ap.add_argument("--labels", choices=["clinvar", "all"], default="clinvar",
                    help="clinvar = only ClinVar-sourced labels (default); all = every source the API aggregates")
    ap.add_argument("--plddt-min", type=float, default=70, help="confidence threshold used for flagging")
    a = ap.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

    done, failed = [], []
    for g in a.genes:
        try:
            s = analyze(g, os.path.join(a.out, g), a.labels, a.plddt_min)
            done.append(s)
            print(f"[ok] {g}: {s['n_pathogenic']} pathogenic / {s['n_benign']} benign variants mapped"
                  + (f"  ** {len(s['warnings'])} warning(s), see summary.txt **" if s["warnings"] else ""))
        except Exception as e:
            failed.append((g, str(e)))
            print(f"[FAILED] {g}: {e}", file=sys.stderr)
    if done:
        flat = [{k: v for k, v in s.items() if not isinstance(v, (dict, list))} for s in done]
        pd.DataFrame(flat).to_csv(os.path.join(a.out, "summary.csv"), index=False)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
