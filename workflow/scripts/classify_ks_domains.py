#!/usr/bin/env python3
"""P4 KS-domain classification and non-destructive Track A sidecar annotation.

Subcommands
-----------
distances   Pairwise identity on a trimmed alignment (positions where both
            sequences are non-gap; pairwise-deletion identity).
classify    Interpretable nearest-reference + class-margin classification with
            explicit `ambiguous` outcomes and optional training-derived calibration.
annotate    Join query KS unit classes to frozen Track A hotspots by genomic
            overlap and emit domain/hotspot sidecars. Hotspots and coordinates
            are never modified or removed.
"""

from __future__ import annotations

import argparse
import json
import platform
from collections import Counter, defaultdict
from pathlib import Path
from typing import Optional

import numpy as np
from Bio import SeqIO

import detect_gigasynthase_hotspots as det
import prepare_ks_references as prep

CLASS_FIELDS = [
    "domain_id", "hotspot_id", "contig", "g_start", "g_end", "strand", "orf_id",
    "protein_id", "aa_start", "aa_end", "class", "confidence", "calibrated_confidence",
    "nearest_reference", "nearest_reference_label", "identity", "class_margin",
    "runner_up_class", "phylogenetic_evidence", "abstention_reason", "reference_set_version",
]
HOTSPOT_SUMMARY_FIELDS = [
    "hotspot_id", "contig", "g_start", "g_end", "strand", "n_ks_units", "n_classified",
    "n_ambiguous", "ambiguous_fraction", "n_PKZILLA_like", "n_bacterial_modular_PKS",
    "n_PUFA_synthase", "n_FAS_KAS", "supporting_classes", "conflicting_classes",
    "aggregate_label", "aggregate_rule", "mean_identity_classified", "high_confidence_PKZILLA_like",
]
AGGREGATE_RULE = (
    "no_ks_evidence if n_ks_units==0; ambiguous if n_classified==0 or ambiguous_fraction>0.5; "
    "else top class iff top_count>=2 and top_count>runner_up_count and top_count/n_classified>=0.6; "
    "else ambiguous"
)
AMBIGUOUS = "ambiguous"


def alignment_identity_matrix(aligned: dict[str, str]) -> tuple[list[str], np.ndarray]:
    ids = sorted(aligned)
    lengths = {len(aligned[i]) for i in ids}
    if len(lengths) != 1:
        raise ValueError(f"Alignment rows have unequal lengths: {sorted(lengths)}")
    n = len(ids)
    arr = np.frombuffer("".join(aligned[i] for i in ids).encode("ascii"), dtype=np.uint8).reshape(n, lengths.pop())
    non_gap = (arr != ord("-")) & (arr != ord("."))
    identity = np.zeros((n, n), dtype=np.float32)
    for i in range(n):
        both = non_gap & non_gap[i]
        matches = ((arr == arr[i]) & both).sum(axis=1)
        denom = both.sum(axis=1)
        row = np.divide(matches, denom, out=np.zeros(n, dtype=np.float32), where=denom > 0)
        identity[i] = row
    np.fill_diagonal(identity, 1.0)
    return ids, identity


def load_identity_npz(path: Path) -> tuple[dict[str, int], np.ndarray]:
    with np.load(path, allow_pickle=False) as data:
        ids = [str(x) for x in data["ids"]]
        matrix = data["matrix"]
    return {uid: i for i, uid in enumerate(ids)}, matrix


def classify_unit(
    ref_ids: list[str],
    ref_labels: dict[str, str],
    identities: dict[str, float],
    *,
    min_identity: float,
    min_margin: float,
) -> dict:
    """Nearest-reference class with a class-margin abstention rule.

    margin = best identity of the top class minus best identity of any other
    class; if only one class is represented among references, margin equals the
    best identity (no competing class exists).
    """
    if not ref_ids:
        return {"class": AMBIGUOUS, "confidence": 0.0, "nearest_reference": "",
                "nearest_reference_label": "", "identity": 0.0, "class_margin": 0.0,
                "runner_up_class": "", "abstention_reason": "no_reference"}
    best_by_class: dict[str, tuple[float, str]] = {}
    for rid in ref_ids:
        ident = float(identities[rid])
        label = ref_labels[rid]
        if label not in best_by_class or ident > best_by_class[label][0]:
            best_by_class[label] = (ident, rid)
    ranked = sorted(best_by_class.items(), key=lambda kv: (-kv[1][0], kv[0]))
    top_label, (top_ident, top_ref) = ranked[0]
    runner_label = ranked[1][0] if len(ranked) > 1 else ""
    margin = top_ident - ranked[1][1][0] if len(ranked) > 1 else top_ident
    reason = ""
    if top_ident < min_identity:
        reason = "low_identity"
    elif margin < min_margin:
        reason = "low_margin"
    return {
        "class": AMBIGUOUS if reason else top_label,
        "confidence": top_ident,
        "nearest_reference": top_ref,
        "nearest_reference_label": top_label,
        "identity": top_ident,
        "class_margin": margin,
        "runner_up_class": runner_label,
        "abstention_reason": reason,
    }


def calibrate_confidence(confidence: float, bins: list[dict]) -> float:
    for b in bins:
        if b["lo"] <= confidence < b["hi"] or (b["hi"] == 1.0 and confidence == 1.0):
            return float(b["accuracy"]) if b["n"] > 0 else confidence
    return confidence


def aggregate_hotspot(classes: list[dict]) -> dict:
    """Frozen transparent aggregate rule; never removes or relabels a hotspot as toxic."""
    counts = Counter(c["class"] for c in classes if c["class"] != AMBIGUOUS)
    n_units = len(classes)
    n_classified = sum(counts.values())
    n_ambiguous = n_units - n_classified
    frac = (n_ambiguous / n_units) if n_units else 0.0
    label = AMBIGUOUS
    supporting = ""
    conflicting = ""
    if n_units == 0:
        label = "no_ks_evidence"
    elif n_classified > 0 and frac <= 0.5:
        ranked = counts.most_common()
        top_label, top_count = ranked[0]
        runner_count = ranked[1][1] if len(ranked) > 1 else 0
        if top_count >= 2 and top_count > runner_count and top_count / n_classified >= 0.6:
            label = top_label
            supporting = top_label
            conflicting = ";".join(sorted(l for l in counts if l != top_label))
    # TSV-read rows carry string identities; coerce so both callers work.
    classified_idents = [float(c["identity"]) for c in classes if c["class"] != AMBIGUOUS]
    return {
        "n_ks_units": n_units,
        "n_classified": n_classified,
        "n_ambiguous": n_ambiguous,
        "ambiguous_fraction": round(frac, 6),
        "n_PKZILLA_like": counts.get("PKZILLA_like", 0),
        "n_bacterial_modular_PKS": counts.get("bacterial_modular_PKS", 0),
        "n_PUFA_synthase": counts.get("PUFA_synthase", 0),
        "n_FAS_KAS": counts.get("FAS_KAS", 0),
        "supporting_classes": supporting,
        "conflicting_classes": conflicting,
        "aggregate_label": label,
        "aggregate_rule": AGGREGATE_RULE,
        "mean_identity_classified": round(sum(classified_idents) / len(classified_idents), 6) if classified_idents else "",
        "high_confidence_PKZILLA_like": "true" if label == "PKZILLA_like" else "false",
    }


def cmd_reheader(args: argparse.Namespace) -> int:
    """Restore full unit IDs after trimAl (which truncates names at ':').

    trimAl preserves record order; verify equal counts and rewrite the trimmed
    sequences under the original pre-trim identifiers.
    """
    source_ids = [r.id for r in SeqIO.parse(str(args.source), "fasta")]
    trimmed = list(SeqIO.parse(str(args.trimmed), "fasta"))
    if len(source_ids) != len(trimmed):
        raise ValueError(f"Reheader count mismatch: source={len(source_ids)} trimmed={len(trimmed)}")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    prep.write_fasta(args.out, ((uid, str(rec.seq)) for uid, rec in zip(source_ids, trimmed)))
    print(f"KS alignment reheader PASS: n={len(source_ids)} out={args.out}")
    return 0


def cmd_distances(args: argparse.Namespace) -> int:
    aligned = {r.id: str(r.seq) for r in SeqIO.parse(str(args.alignment), "fasta")}
    if not aligned:
        raise ValueError(f"No sequences in {args.alignment}")
    ids, matrix = alignment_identity_matrix(aligned)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, ids=np.array(ids), matrix=matrix)
    prep.write_json(args.out.with_suffix(".metadata.json"), {
        "format": "hapto_ks_identity_v1",
        "definition": "matches / positions where both sequences are non-gap (pairwise deletion); diagonal=1",
        "alignment": det.file_metadata(args.alignment),
        "n_sequences": len(ids),
        "versions": {"python": platform.python_version(), "numpy": np.__version__},
    })
    print(f"KS identity matrix PASS: n={len(ids)} out={args.out}")
    return 0


def classify_units(
    unit_rows: list[dict],
    ref_ids: list[str],
    ref_labels: dict[str, str],
    id_index: dict[str, int],
    matrix: np.ndarray,
    *,
    min_identity: float,
    min_margin: float,
    calibration_bins: Optional[list[dict]] = None,
    tree_evidence: Optional[dict[str, dict]] = None,
    reference_set_version: str = prep.REFERENCE_SET_VERSION,
) -> list[dict]:
    rows: list[dict] = []
    for unit in unit_rows:
        uid = unit["unit_id"]
        if uid not in id_index:
            raise ValueError(f"Unit {uid} absent from identity matrix")
        qidx = id_index[uid]
        allowed = [r for r in ref_ids if r != uid and r in id_index]
        identities = {r: float(matrix[qidx, id_index[r]]) for r in allowed}
        result = classify_unit(allowed, ref_labels, identities,
                               min_identity=min_identity, min_margin=min_margin)
        phylo = "alignment_only"
        if tree_evidence is not None and uid in tree_evidence:
            ev = tree_evidence[uid]
            phylo = f"tree_NN={ev['tree_nearest_class']};agrees={ev['agrees_with_alignment_NN']}"
        rows.append({
            "domain_id": uid,
            "protein_id": unit["protein_id"],
            "aa_start": unit["aa_start"], "aa_end": unit["aa_end"],
            "class": result["class"],
            "confidence": round(result["confidence"], 6),
            "calibrated_confidence": round(
                calibrate_confidence(result["confidence"], calibration_bins) if calibration_bins else result["confidence"], 6),
            "nearest_reference": result["nearest_reference"],
            "nearest_reference_label": result["nearest_reference_label"],
            "identity": round(result["identity"], 6),
            "class_margin": round(result["class_margin"], 6),
            "runner_up_class": result["runner_up_class"],
            "phylogenetic_evidence": phylo,
            "abstention_reason": result["abstention_reason"],
            "reference_set_version": reference_set_version,
        })
    return rows


def cmd_classify(args: argparse.Namespace) -> int:
    unit_rows = prep.read_tsv(args.units_tsv)
    ref_unit_rows = prep.read_tsv(args.reference_units_tsv)
    manifest = prep.read_tsv(args.manifest)
    labels = {r["ref_protein_id"]: r["label"] for r in manifest}
    ref_labels = {r["unit_id"]: labels[r["protein_id"]] for r in ref_unit_rows}
    id_index, matrix = load_identity_npz(args.identity)
    thresholds = json.loads(args.thresholds.read_text())
    bins = json.loads(args.calibration.read_text())["bins"] if args.calibration else None
    tree_ev = json.loads(args.tree_evidence.read_text())["per_unit"] if args.tree_evidence else None
    rows = classify_units(
        unit_rows, sorted(ref_labels), ref_labels, id_index, matrix,
        min_identity=float(thresholds["min_identity"]), min_margin=float(thresholds["min_margin"]),
        calibration_bins=bins, tree_evidence=tree_ev,
    )
    fields = ["domain_id", "protein_id", "aa_start", "aa_end"] + [
        f for f in CLASS_FIELDS if f not in {"domain_id", "protein_id", "aa_start", "aa_end",
                                            "hotspot_id", "contig", "g_start", "g_end", "strand", "orf_id"}]
    prep.write_tsv(args.out, fields, rows)
    counts = Counter(r["class"] for r in rows)
    print(f"KS classification PASS: units={len(rows)} classes={dict(sorted(counts.items()))} out={args.out}")
    return 0


def cmd_annotate(args: argparse.Namespace) -> int:
    query_units = {r["unit_id"]: r for r in prep.read_tsv(args.query_units_tsv)}
    class_rows = prep.read_tsv(args.classes_tsv)
    hotspots = prep.read_tsv(args.hotspots_tsv)
    by_hotspot: dict[str, list[dict]] = defaultdict(list)
    out_rows: list[dict] = []
    for crow in class_rows:
        unit = query_units[crow["domain_id"]]
        matches = [
            h for h in hotspots
            if h["contig"] == unit["contig"] and h["strand"] == unit["strand"]
            and int(unit["g_start"]) < int(h["g_end"]) and int(h["g_start"]) < int(unit["g_end"])
        ]
        targets = [h["hotspot_id"] for h in matches] or ["none"]
        for hid in targets:
            row = dict(crow)
            row.update({
                "hotspot_id": hid, "contig": unit["contig"],
                "g_start": unit["g_start"], "g_end": unit["g_end"],
                "strand": unit["strand"], "orf_id": unit["orf_id"],
            })
            out_rows.append(row)
            if hid != "none":
                by_hotspot[hid].append(crow)
    summary_rows: list[dict] = []
    for h in hotspots:
        agg = aggregate_hotspot(by_hotspot.get(h["hotspot_id"], []))
        summary_rows.append({
            "hotspot_id": h["hotspot_id"], "contig": h["contig"],
            "g_start": h["g_start"], "g_end": h["g_end"], "strand": h["strand"],
            **agg,
        })
    args.outdir.mkdir(parents=True, exist_ok=True)
    prep.write_tsv(args.outdir / "ks_domain_classes.tsv", CLASS_FIELDS, out_rows)
    prep.write_tsv(args.outdir / "hotspot_ks_summary.tsv", HOTSPOT_SUMMARY_FIELDS, summary_rows)
    prep.write_json(args.outdir / "annotation_metadata.json", {
        "format": "hapto_ks_track_a_annotation_v1",
        "non_destructive": True,
        "aggregate_rule": AGGREGATE_RULE,
        "high_confidence_positive_rule": "aggregate_label == PKZILLA_like (classified units already pass tuned identity/margin thresholds)",
        "interpretation_boundary": "KS family similarity is not toxin identity or biological activity",
        "inputs": {
            "query_units_tsv": det.file_metadata(args.query_units_tsv),
            "classes_tsv": det.file_metadata(args.classes_tsv),
            "hotspots_tsv": det.file_metadata(args.hotspots_tsv),
        },
        "summary": {
            "hotspots": len(hotspots),
            "annotated_ks_units": len(class_rows),
            "aggregate_labels": dict(sorted(Counter(r["aggregate_label"] for r in summary_rows).items())),
        },
    })
    print(
        f"Track A KS annotation PASS: hotspots={len(hotspots)} ks_units={len(class_rows)} "
        f"labels={dict(sorted(Counter(r['aggregate_label'] for r in summary_rows).items()))} outdir={args.outdir}"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    dist = sub.add_parser("distances", help="Pairwise identity from a trimmed alignment.")
    dist.add_argument("--alignment", type=Path, required=True)
    dist.add_argument("--out", type=Path, required=True)

    rh = sub.add_parser("reheader", help="Restore full unit IDs after trimAl name truncation.")
    rh.add_argument("--source", type=Path, required=True)
    rh.add_argument("--trimmed", type=Path, required=True)
    rh.add_argument("--out", type=Path, required=True)

    clf = sub.add_parser("classify", help="Classify KS units against labeled references.")
    clf.add_argument("--units-tsv", type=Path, required=True)
    clf.add_argument("--reference-units-tsv", type=Path, required=True)
    clf.add_argument("--manifest", type=Path, required=True)
    clf.add_argument("--identity", type=Path, required=True)
    clf.add_argument("--thresholds", type=Path, required=True)
    clf.add_argument("--calibration", type=Path, default=None)
    clf.add_argument("--tree-evidence", type=Path, default=None)
    clf.add_argument("--out", type=Path, required=True)

    ann = sub.add_parser("annotate", help="Emit non-destructive Track A sidecars.")
    ann.add_argument("--query-units-tsv", type=Path, required=True)
    ann.add_argument("--classes-tsv", type=Path, required=True)
    ann.add_argument("--hotspots-tsv", type=Path, required=True)
    ann.add_argument("--outdir", type=Path, required=True)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    handlers = {"distances": cmd_distances, "reheader": cmd_reheader,
                "classify": cmd_classify, "annotate": cmd_annotate}
    return handlers[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())