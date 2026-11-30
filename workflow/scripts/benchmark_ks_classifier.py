#!/usr/bin/env python3
"""P4 source-grouped KS classifier validation, phylogenetic evidence, and exit gate.

Subcommands
-----------
freeze         Build source-protein/BGC/near-identity evaluation groups and freeze
               splits, threshold grid, metric definitions, and input checksums
               BEFORE any holdout scoring.
evaluate       Verify the frozen design, tune thresholds only on training partitions
               (nested grouped CV), score held-out groups, and report abstention-aware
               metrics, per-group results, calibration, and comparators.
tree-evidence  IQ-TREE patristic nearest-reference agreement with the alignment
               nearest-reference classifier (independent supporting evidence).
gate           Item-by-item quantitative P4 exit-gate report.
"""

from __future__ import annotations

import argparse
import json
import random
import time
from collections import Counter, defaultdict
from pathlib import Path
from typing import Optional

import numpy as np
from Bio import Phylo

import classify_ks_domains as clf
import detect_gigasynthase_hotspots as det
import prepare_ks_references as prep

CLASSES = ["PKZILLA_like", "bacterial_modular_PKS", "PUFA_synthase", "FAS_KAS"]
ABSTAINED = "abstained"
DEFAULT_SEED = 20261127
MIN_IDENTITY_GRID = [0.20, 0.25, 0.30, 0.35, 0.40, 0.45]
MIN_MARGIN_GRID = [0.0, 0.01, 0.02, 0.05, 0.10]
ADEQUACY_MIN_GROUPS = 3

METRIC_DEFINITIONS = {
    "identity": "matches / positions where both aligned sequences are non-gap (pairwise deletion)",
    "classifier": "nearest-reference class by identity; margin = top-class best identity minus best other-class identity (single-class reference set: margin = top identity)",
    "abstention": "low_identity or low_margin or no_reference; abstentions count as unresolved (false negatives for the true class) in primary recall/F1",
    "primary_pool": "bacterial grouped 5-fold CV folds + PKZILLA leave-one-source-protein-out folds; every test class can have training representation there",
    "small_reference_loso": "FAS_KAS (2 source proteins) and PUFA_synthase (1 source protein) leave-one-source-out folds reported separately with raw counts; PUFA is structurally absent from training in its only fold; these folds are excluded from the primary macro-F1 and reported as an all-folds secondary number",
    "macro_f1": "mean per-class F1 over classes with support > 0 in the evaluated pool",
    "balanced_accuracy": "mean per-class recall over classes with support > 0",
    "adequately_represented": f"class with >= {ADEQUACY_MIN_GROUPS} distinct evaluation groups",
    "calibration": "confidence = nearest-reference identity; reliability bins (0.1 width) estimated from nested out-of-fold TRAINING predictions only; ECE over classified predictions",
    "comparators": "raw 1-NN (no abstention) and majority-class on the same primary folds",
}


class UnionFind:
    def __init__(self) -> None:
        self.parent: dict[str, str] = {}

    def find(self, key: str) -> str:
        self.parent.setdefault(key, key)
        root = key
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[key] != root:
            self.parent[key], key = root, self.parent[key]
        return root

    def union(self, a: str, b: str) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[max(ra, rb)] = min(ra, rb)


def resolve_alias_roots(alias_rows: list[dict]) -> dict[str, str]:
    alias_to_rep = {a["alias_unit_id"]: a["representative_unit_id"] for a in alias_rows}

    def root(uid: str) -> str:
        seen: set[str] = set()
        while uid in alias_to_rep and uid not in seen:
            seen.add(uid)
            uid = alias_to_rep[uid]
        return uid

    return {uid: root(uid) for uid in set(alias_to_rep) | set(alias_to_rep.values())}


def build_groups(
    unit_rows: list[dict], manifest_rows: list[dict], alias_rows: list[dict]
) -> tuple[dict[str, dict], dict[str, str], list[dict]]:
    """Evaluation groups: union of source protein, BGC, and near-identity cluster.

    Multiple KS domains from one source protein never span partitions; all proteins
    of one BGC stay together; each near-identity cluster stays in one partition.
    """
    manifest = {r["ref_protein_id"]: r for r in manifest_rows}
    roots = resolve_alias_roots(alias_rows)
    uf = UnionFind()
    unit_keys: dict[str, list[str]] = {}
    for row in unit_rows:
        uid, pid = row["unit_id"], row["protein_id"]
        keys = [f"protein:{pid}", f"cluster:{roots.get(uid, uid)}"]
        mrow = manifest.get(pid)
        if mrow is None:
            raise ValueError(f"Unit {uid} protein {pid} absent from reference manifest")
        if mrow["source_type"] == "mibig":
            keys.append(f"bgc:{mrow['bgc_accession']}")
        for key in keys:
            uf.find(key)
        for key in keys[1:]:
            uf.union(keys[0], key)
        unit_keys[uid] = keys
    members: dict[str, list[str]] = defaultdict(list)
    for uid, keys in unit_keys.items():
        members[uf.find(keys[0])].append(uid)
    groups: dict[str, dict] = {}
    unit_to_group: dict[str, str] = {}
    conflicts: list[dict] = []
    for i, root in enumerate(sorted(members), start=1):
        gid = f"G{i:04d}"
        uids = sorted(members[root])
        groups[gid] = {"group_id": gid, "canonical_key": root, "unit_ids": uids}
        for uid in uids:
            unit_to_group[uid] = gid
    by_id = {r["unit_id"]: r for r in unit_rows}
    for gid, group in groups.items():
        proteins = sorted({by_id[u]["protein_id"] for u in group["unit_ids"]})
        labels = sorted({manifest[p]["label"] for p in proteins})
        bgcs = sorted({manifest[p]["bgc_accession"] for p in proteins if manifest[p]["source_type"] == "mibig"})
        group.update({
            "label": labels[0] if len(labels) == 1 else "MIXED",
            "protein_ids": proteins, "bgc_accessions": bgcs, "n_units": len(group["unit_ids"]),
        })
        if len(labels) > 1:
            conflicts.append({"group_id": gid, "labels": labels, "proteins": proteins})
    return groups, unit_to_group, conflicts


def balanced_fold_assignment(group_ids: list[str], sizes: dict[str, int], n_folds: int,
                             rng: Optional[random.Random] = None) -> list[list[str]]:
    ordered = sorted(group_ids, key=lambda g: (-sizes[g], g))
    if rng is not None:
        rng.shuffle(ordered)
        ordered = sorted(ordered, key=lambda g: -sizes[g])
    folds: list[list[str]] = [[] for _ in range(n_folds)]
    loads = [0] * n_folds
    for gid in ordered:
        k = min(range(n_folds), key=lambda i: (loads[i], i))
        folds[k].append(gid)
        loads[k] += sizes[gid]
    return folds


def cmd_freeze(args: argparse.Namespace) -> int:
    unit_rows = prep.read_tsv(args.units_tsv)
    manifest_rows = prep.read_tsv(args.manifest)
    alias_rows = prep.read_tsv(args.alias_map)
    groups, unit_to_group, conflicts = build_groups(unit_rows, manifest_rows, alias_rows)
    if conflicts:
        raise ValueError(f"Cross-label evaluation groups (curation conflict): {conflicts}")
    sizes = {gid: g["n_units"] for gid, g in groups.items()}
    bacterial = sorted(gid for gid, g in groups.items() if g["label"] == "bacterial_modular_PKS")
    small = sorted(gid for gid, g in groups.items() if g["label"] != "bacterial_modular_PKS")
    folds: list[dict] = []
    for k, fold_groups in enumerate(balanced_fold_assignment(bacterial, sizes, args.outer_folds), start=1):
        folds.append({"fold_id": f"bacterial_fold{k}", "kind": "bacterial_grouped",
                      "test_group_ids": sorted(fold_groups)})
    for gid in small:
        folds.append({"fold_id": f"loso_{gid}", "kind": "loso", "test_group_ids": [gid]})
    label_groups = Counter(g["label"] for g in groups.values())
    adequacy = {
        label: {"n_groups": label_groups.get(label, 0),
                "adequately_represented": label_groups.get(label, 0) >= ADEQUACY_MIN_GROUPS}
        for label in CLASSES
    }
    design = {
        "format": "hapto_ks_validation_design_v1",
        "frozen_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "seed": args.seed,
        "outer_folds": args.outer_folds,
        "inner_folds": args.inner_folds,
        "classes": CLASSES,
        "threshold_grid": {"min_identity": MIN_IDENTITY_GRID, "min_margin": MIN_MARGIN_GRID},
        "tuning_objective": "maximize inner grouped-CV macro-F1 (abstention as miss); ties: higher coverage, then higher min_margin, then higher min_identity",
        "metric_definitions": METRIC_DEFINITIONS,
        "adequacy": adequacy,
        "groups": groups,
        "unit_to_group": unit_to_group,
        "folds": folds,
        "input_checksums": {
            "units_tsv": det.sha256_file(args.units_tsv),
            "manifest": det.sha256_file(args.manifest),
            "alias_map": det.sha256_file(args.alias_map),
        },
        "limitations": [
            "PKZILLA_like has only 4 source proteins; LOSO results have limited external validity",
            "PUFA_synthase has 1 source protein: its LOSO fold has no PUFA training reference (structural abstention expected)",
            "FAS_KAS has 2 source proteins; LOSO reported with raw counts",
            "local MIBiG 4.0 has no active+high records; user-approved deviation keeps active Type I modular PKS with per-record quality",
        ],
    }
    prep.write_json(args.out, design)
    print(
        f"Validation design FROZEN: groups={len(groups)} folds={len(folds)} "
        f"labels={dict(sorted(label_groups.items()))} out={args.out}"
    )
    return 0


def best_per_class(
    matrix: np.ndarray, test_idx: np.ndarray, train_idx: np.ndarray,
    train_labels: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    sub = matrix[np.ix_(test_idx, train_idx)]
    n_test = len(test_idx)
    best = np.full((n_test, len(CLASSES)), -1.0, dtype=np.float64)
    nearest = np.full((n_test, len(CLASSES)), -1, dtype=np.int64)
    for ci, cls in enumerate(CLASSES):
        mask = train_labels == cls
        if not mask.any():
            continue
        cols = np.flatnonzero(mask)
        block = sub[:, cols]
        arg = block.argmax(axis=1)
        best[:, ci] = block[np.arange(n_test), arg]
        nearest[:, ci] = cols[arg]
    return best, nearest


def predict_from_best(best: np.ndarray, min_identity: float, min_margin: float) -> dict[str, np.ndarray]:
    n = best.shape[0]
    rows = np.arange(n)
    present_count = (best >= 0).sum(axis=1)
    top_idx = best.argmax(axis=1)
    top_val = best[rows, top_idx]
    second_best = best.copy()
    second_best[rows, top_idx] = -1.0
    has_second = (second_best >= 0).any(axis=1)
    second_idx = second_best.argmax(axis=1)
    second_val = np.where(has_second, second_best[rows, second_idx], 0.0)
    margin = top_val - second_val
    reasons = np.full(n, "", dtype=object)
    reasons[present_count == 0] = "no_reference"
    low_id = (present_count > 0) & (top_val < min_identity)
    low_margin = (present_count > 0) & ~low_id & (margin < min_margin)
    reasons[low_id] = "low_identity"
    reasons[low_margin] = "low_margin"
    pred_idx = np.where(reasons == "", top_idx, -1)
    return {"top_idx": top_idx, "top_val": top_val, "margin": margin,
            "pred_idx": pred_idx, "reasons": reasons, "second_idx": second_idx}


def score_predictions(true_labels: list[str], pred_labels: list[str]) -> dict:
    per_class: dict[str, dict] = {}
    confusion: dict[str, Counter] = {t: Counter() for t in CLASSES}
    for t, p in zip(true_labels, pred_labels):
        confusion[t][p] += 1
    for cls in CLASSES:
        support = sum(1 for t in true_labels if t == cls)
        predicted = sum(1 for p in pred_labels if p == cls)
        tp = sum(1 for t, p in zip(true_labels, pred_labels) if t == cls and p == cls)
        precision = tp / predicted if predicted else 0.0
        recall = tp / support if support else 0.0
        f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
        per_class[cls] = {"support": support, "predicted": predicted, "tp": tp,
                          "precision": round(precision, 6), "recall": round(recall, 6),
                          "f1": round(f1, 6)}
    supported = [c for c in CLASSES if per_class[c]["support"] > 0]
    macro_f1 = sum(per_class[c]["f1"] for c in supported) / len(supported) if supported else 0.0
    bal_acc = sum(per_class[c]["recall"] for c in supported) / len(supported) if supported else 0.0
    n = len(true_labels)
    classified = sum(1 for p in pred_labels if p != clf.AMBIGUOUS)
    return {
        "per_class": per_class,
        "macro_f1": round(macro_f1, 6),
        "balanced_accuracy": round(bal_acc, 6),
        "n_units": n,
        "n_classified": classified,
        "coverage": round(classified / n, 6) if n else 0.0,
        "abstention_rate": round(1 - classified / n, 6) if n else 0.0,
        "confusion": {t: dict(confusion[t]) for t in CLASSES},
    }


def _inner_tune(
    matrix, id_index, unit_rows, unit_labels, unit_to_group, train_groups, design, fold_seed
) -> tuple[dict, list[dict], dict]:
    train_groups = sorted(train_groups)
    sizes = {g: sum(1 for u in unit_rows if unit_to_group[u["unit_id"]] == g) for g in train_groups}
    rng = random.Random(fold_seed)
    inner_folds = balanced_fold_assignment(train_groups, sizes, design["inner_folds"], rng)
    grid = [(mi, mm) for mi in design["threshold_grid"]["min_identity"]
            for mm in design["threshold_grid"]["min_margin"]]
    unit_ids = [u["unit_id"] for u in unit_rows]
    labels_arr = np.array([unit_labels[uid] for uid in unit_ids])
    all_idx = np.array([id_index[uid] for uid in unit_ids])
    group_arr = np.array([unit_to_group[uid] for uid in unit_ids])
    scores: dict[tuple[float, float], list[float]] = {g: [] for g in grid}
    coverages: dict[tuple[float, float], list[float]] = {g: [] for g in grid}
    inner_predictions: list[dict] = []
    outer_train_mask = np.isin(group_arr, train_groups)
    excluded_groups = set(group_arr) - set(train_groups)
    inner_test_groups: set[str] = set()
    inner_train_groups: set[str] = set()
    inner_partition_overlaps: set[str] = set()
    n_inner_folds = 0
    for inner in inner_folds:
        test_mask = outer_train_mask & np.isin(group_arr, inner)
        train_mask = outer_train_mask & ~np.isin(group_arr, inner)
        if not test_mask.any() or not train_mask.any():
            continue
        n_inner_folds += 1
        inner_test_groups.update(group_arr[test_mask])
        inner_train_groups.update(group_arr[train_mask])
        inner_partition_overlaps.update(
            set(group_arr[test_mask]) & set(group_arr[train_mask])
        )
        best, nearest = best_per_class(matrix, all_idx[test_mask], all_idx[train_mask], labels_arr[train_mask])
        test_ids = [unit_ids[i] for i in np.flatnonzero(test_mask)]
        true_labels = [unit_labels[uid] for uid in test_ids]
        for (mi, mm) in grid:
            pred = predict_from_best(best, mi, mm)
            pred_labels = [CLASSES[p] if p >= 0 else clf.AMBIGUOUS for p in pred["pred_idx"]]
            metrics = score_predictions(true_labels, pred_labels)
            scores[(mi, mm)].append(metrics["macro_f1"])
            coverages[(mi, mm)].append(metrics["coverage"])
    best_grid = max(
        grid,
        key=lambda g: (
            sum(scores[g]) / len(scores[g]) if scores[g] else 0.0,
            sum(coverages[g]) / len(coverages[g]) if coverages[g] else 0.0,
            g[1], g[0],
        ),
    )
    # Collect out-of-fold training predictions at the chosen thresholds for calibration.
    mi, mm = best_grid
    for inner in inner_folds:
        test_mask = outer_train_mask & np.isin(group_arr, inner)
        train_mask = outer_train_mask & ~np.isin(group_arr, inner)
        if not test_mask.any() or not train_mask.any():
            continue
        best, nearest = best_per_class(matrix, all_idx[test_mask], all_idx[train_mask], labels_arr[train_mask])
        pred = predict_from_best(best, mi, mm)
        test_ids = [unit_ids[i] for i in np.flatnonzero(test_mask)]
        for j, uid in enumerate(test_ids):
            inner_predictions.append({
                "unit_id": uid, "true": unit_labels[uid],
                "pred": CLASSES[pred["pred_idx"][j]] if pred["pred_idx"][j] >= 0 else clf.AMBIGUOUS,
                "confidence": float(pred["top_val"][j]),
            })
    audit = {
        "n_inner_folds": n_inner_folds,
        "outer_holdout_groups_in_inner_training": sorted(excluded_groups & inner_train_groups),
        "outer_holdout_groups_in_inner_testing": sorted(excluded_groups & inner_test_groups),
        "inner_train_test_group_overlap": sorted(inner_partition_overlaps),
    }
    audit["no_train_test_group_overlap"] = not any(audit[key] for key in (
        "outer_holdout_groups_in_inner_training",
        "outer_holdout_groups_in_inner_testing",
        "inner_train_test_group_overlap",
    ))
    return {"min_identity": mi, "min_margin": mm,
            "inner_macro_f1": round(sum(scores[best_grid]) / len(scores[best_grid]), 6) if scores[best_grid] else 0.0}, inner_predictions, audit


def cmd_evaluate(args: argparse.Namespace) -> int:
    design = json.loads(args.design.read_text())
    for name, path in (("units_tsv", args.units_tsv), ("manifest", args.manifest), ("alias_map", args.alias_map)):
        if det.sha256_file(path) != design["input_checksums"][name]:
            raise ValueError(f"Frozen design checksum mismatch for {name}; re-freeze required")
    unit_rows = prep.read_tsv(args.units_tsv)
    manifest_rows = prep.read_tsv(args.manifest)
    labels = {r["ref_protein_id"]: r["label"] for r in manifest_rows}
    unit_labels = {r["unit_id"]: labels[r["protein_id"]] for r in unit_rows}
    unit_to_group = design["unit_to_group"]
    id_index, matrix = clf.load_identity_npz(args.identity)
    unit_ids = [r["unit_id"] for r in unit_rows]
    roots = resolve_alias_roots(prep.read_tsv(args.alias_map))
    missing = [u for u in unit_ids if roots.get(u, u) not in id_index]
    if missing:
        raise ValueError(f"{len(missing)} units absent from identity matrix: {missing[:5]}")
    # The identity matrix covers dedup representatives only; aliased units use
    # their representative's row (build_groups keeps them in the same fold).
    id_index = {u: id_index[roots.get(u, u)] for u in unit_ids}
    labels_arr = np.array([unit_labels[u] for u in unit_ids])
    all_idx = np.array([id_index[u] for u in unit_ids])
    group_arr = np.array([unit_to_group[u] for u in unit_ids])

    per_domain: list[dict] = []
    fold_rows: list[dict] = []
    calibration_pool: list[dict] = []
    comparator_raw: list[tuple[str, str]] = []
    comparator_majority: list[tuple[str, str]] = []
    nested_audits: list[dict] = []
    primary_true: list[str] = []
    primary_pred: list[str] = []
    all_true: list[str] = []
    all_pred: list[str] = []
    for fi, fold in enumerate(design["folds"]):
        test_groups = set(fold["test_group_ids"])
        test_mask = np.isin(group_arr, sorted(test_groups))
        train_mask = ~test_mask
        train_groups = sorted(set(group_arr[train_mask]))
        thresholds, inner_preds, nested_audit = _inner_tune(
            matrix, id_index, unit_rows, unit_labels, unit_to_group, train_groups, design,
            design["seed"] + fi,
        )
        nested_audits.append({
            "fold_id": fold["fold_id"],
            "outer_train_test_group_overlap": sorted(test_groups & set(train_groups)),
            **nested_audit,
        })
        calibration_pool.extend(inner_preds)
        best, nearest = best_per_class(matrix, all_idx[test_mask], all_idx[train_mask], labels_arr[train_mask])
        pred = predict_from_best(best, thresholds["min_identity"], thresholds["min_margin"])
        raw = predict_from_best(best, 0.0, 0.0)
        train_labels_list = labels_arr[train_mask]
        majority = Counter(train_labels_list).most_common(1)[0][0] if len(train_labels_list) else clf.AMBIGUOUS
        test_ids = [unit_ids[i] for i in np.flatnonzero(test_mask)]
        train_ids = [unit_ids[i] for i in np.flatnonzero(train_mask)]
        fold_true: list[str] = []
        fold_pred: list[str] = []
        for j, uid in enumerate(test_ids):
            ti = int(pred["top_idx"][j])
            pi = int(pred["pred_idx"][j])
            true = unit_labels[uid]
            predicted = CLASSES[pi] if pi >= 0 else clf.AMBIGUOUS
            nearest_ref = train_ids[int(nearest[j, ti])] if ti >= 0 and nearest[j, ti] >= 0 else ""
            row = {
                "unit_id": uid, "group_id": unit_to_group[uid], "fold_id": fold["fold_id"],
                "fold_kind": fold["kind"], "true_class": true, "predicted_class": predicted,
                "confidence": round(float(pred["top_val"][j]), 6),
                "class_margin": round(float(pred["margin"][j]), 6),
                "nearest_reference": nearest_ref,
                "nearest_reference_label": CLASSES[ti] if ti >= 0 else "",
                "abstention_reason": str(pred["reasons"][j]),
                "min_identity": thresholds["min_identity"], "min_margin": thresholds["min_margin"],
            }
            per_domain.append(row)
            fold_true.append(true)
            fold_pred.append(predicted)
            all_true.append(true)
            all_pred.append(predicted)
            comparator_raw.append((true, CLASSES[int(raw["top_idx"][j])]))
            comparator_majority.append((true, majority))
        is_primary = fold["kind"] == "bacterial_grouped" or all(
            design["groups"][g]["label"] == "PKZILLA_like" for g in test_groups
        )
        if is_primary:
            primary_true.extend(fold_true)
            primary_pred.extend(fold_pred)
        fold_metrics = score_predictions(fold_true, fold_pred)
        fold_rows.append({
            "fold_id": fold["fold_id"], "kind": fold["kind"],
            "n_test_groups": len(test_groups), "n_test_units": len(fold_true),
            "min_identity": thresholds["min_identity"], "min_margin": thresholds["min_margin"],
            "inner_macro_f1": thresholds["inner_macro_f1"],
            "outer_macro_f1": fold_metrics["macro_f1"], "coverage": fold_metrics["coverage"],
            "primary": "true" if is_primary else "false",
        })

    primary = score_predictions(primary_true, primary_pred)
    all_folds = score_predictions(all_true, all_pred)
    pkzilla_mask = [t == "PKZILLA_like" for t in primary_true]
    pkzilla = score_predictions(
        [t for t, m in zip(primary_true, pkzilla_mask) if m],
        [p for p, m in zip(primary_pred, pkzilla_mask) if m],
    )
    small_true = [t for t, row in zip(all_true, per_domain) if row["fold_kind"] == "loso"
                  and design["groups"][row["group_id"]]["label"] != "PKZILLA_like"]
    small_pred = [row["predicted_class"] for row in per_domain if row["fold_kind"] == "loso"
                  and design["groups"][row["group_id"]]["label"] != "PKZILLA_like"]
    small = score_predictions(small_true, small_pred)

    per_group: list[dict] = []
    for gid, group in sorted(design["groups"].items()):
        rows = [r for r in per_domain if r["group_id"] == gid]
        n = len(rows)
        correct = sum(1 for r in rows if r["predicted_class"] == r["true_class"])
        abstained = sum(1 for r in rows if r["predicted_class"] == clf.AMBIGUOUS)
        hc_pkzilla = sum(1 for r in rows if r["predicted_class"] == "PKZILLA_like")
        per_group.append({
            "group_id": gid, "label": group["label"], "n_units": n,
            "proteins": ";".join(group["protein_ids"]), "bgcs": ";".join(group["bgc_accessions"]),
            "n_correct": correct, "n_abstained": abstained,
            "recall": round(correct / n, 6) if n else 0.0,
            "n_high_confidence_PKZILLA_like": hc_pkzilla,
            "fold_id": rows[0]["fold_id"] if rows else "",
        })

    bins: list[dict] = []
    classified_pool = [p for p in calibration_pool if p["pred"] != clf.AMBIGUOUS]
    for k in range(10):
        lo, hi = k / 10, (k + 1) / 10
        members = [p for p in classified_pool if lo <= p["confidence"] < hi or (hi == 1.0 and p["confidence"] == 1.0)]
        acc = sum(1 for p in members if p["pred"] == p["true"]) / len(members) if members else 0.0
        bins.append({"lo": round(lo, 2), "hi": round(hi, 2), "n": len(members), "accuracy": round(acc, 6)})
    ece = sum(b["n"] * abs(b["accuracy"] - (b["lo"] + b["hi"]) / 2) for b in bins) / len(classified_pool) if classified_pool else 0.0

    adequacy = design["adequacy"]
    gate_classes = [c for c in CLASSES if c != "PKZILLA_like" and adequacy[c]["adequately_represented"]]
    summary = {
        "format": "hapto_ks_validation_summary_v1",
        "design_sha256": det.sha256_file(args.design),
        "design_checksums_verified": True,
        "groups_label_homogeneous": True,
        "no_train_test_group_overlap": all(
            not audit["outer_train_test_group_overlap"] and audit["no_train_test_group_overlap"]
            for audit in nested_audits
        ),
        "nested_cv_group_audit": nested_audits,
        "primary": primary,
        "pkzilla_loso": pkzilla,
        "small_reference_loso": small,
        "all_folds_secondary": all_folds,
        "comparators": {
            "raw_1nn": score_predictions([t for t, _ in comparator_raw], [p for _, p in comparator_raw]),
            "majority_class": score_predictions([t for t, _ in comparator_majority], [p for _, p in comparator_majority]),
        },
        "gate_classes_adequately_represented": gate_classes,
        "calibration": {"bins": bins, "ece_classified": round(ece, 6),
                        "source": "nested out-of-fold training predictions only"},
        "limitations": design["limitations"],
    }
    args.outdir.mkdir(parents=True, exist_ok=True)
    prep.write_json(args.outdir / "validation_summary.json", summary)
    prep.write_json(args.outdir / "calibration.json", {"bins": bins})
    prep.write_tsv(args.outdir / "per_domain_predictions.tsv",
                   ["unit_id", "group_id", "fold_id", "fold_kind", "true_class", "predicted_class",
                    "confidence", "class_margin", "nearest_reference", "nearest_reference_label",
                    "abstention_reason", "min_identity", "min_margin"], per_domain)
    prep.write_tsv(args.outdir / "per_group_metrics.tsv",
                   ["group_id", "label", "n_units", "proteins", "bgcs", "n_correct", "n_abstained",
                    "recall", "n_high_confidence_PKZILLA_like", "fold_id"], per_group)
    prep.write_tsv(args.outdir / "fold_thresholds.tsv",
                   ["fold_id", "kind", "n_test_groups", "n_test_units", "min_identity", "min_margin",
                    "inner_macro_f1", "outer_macro_f1", "coverage", "primary"], fold_rows)
    confusion_rows = [
        {"true_class": t, **{f"pred_{c}": primary["confusion"][t].get(c, 0) for c in CLASSES},
         "pred_abstained": primary["confusion"][t].get(clf.AMBIGUOUS, 0)}
        for t in CLASSES
    ]
    prep.write_tsv(args.outdir / "confusion_matrix.tsv",
                   ["true_class"] + [f"pred_{c}" for c in CLASSES] + ["pred_abstained"], confusion_rows)
    print(
        f"KS validation PASS: primary_macro_f1={primary['macro_f1']} "
        f"primary_balanced_acc={primary['balanced_accuracy']} coverage={primary['coverage']} "
        f"pkzilla_loso_recall={pkzilla['per_class']['PKZILLA_like']['recall']} "
        f"all_folds_macro_f1={all_folds['macro_f1']} outdir={args.outdir}"
    )
    return 0


def cmd_refit(args: argparse.Namespace) -> int:
    """Final annotation thresholds: same frozen tuning objective over ALL reference groups."""
    design = json.loads(args.design.read_text())
    for name, path in (("units_tsv", args.units_tsv), ("manifest", args.manifest), ("alias_map", args.alias_map)):
        if det.sha256_file(path) != design["input_checksums"][name]:
            raise ValueError(f"Frozen design checksum mismatch for {name}; re-freeze required")
    unit_rows = prep.read_tsv(args.units_tsv)
    manifest_rows = prep.read_tsv(args.manifest)
    labels = {r["ref_protein_id"]: r["label"] for r in manifest_rows}
    unit_labels = {r["unit_id"]: labels[r["protein_id"]] for r in unit_rows}
    id_index, matrix = clf.load_identity_npz(args.identity)
    roots = resolve_alias_roots(prep.read_tsv(args.alias_map))
    unit_ids = [r["unit_id"] for r in unit_rows]
    missing = [u for u in unit_ids if roots.get(u, u) not in id_index]
    if missing:
        raise ValueError(f"{len(missing)} units absent from identity matrix: {missing[:5]}")
    # Dedup: aliased units share their representative's identity row.
    id_index = {u: id_index[roots.get(u, u)] for u in unit_ids}
    all_groups = sorted(set(design["unit_to_group"].values()))
    thresholds, _, _ = _inner_tune(
        matrix, id_index, unit_rows, unit_labels, design["unit_to_group"], all_groups,
        design, design["seed"],
    )
    payload = {
        "format": "hapto_ks_final_thresholds_v1",
        "min_identity": thresholds["min_identity"],
        "min_margin": thresholds["min_margin"],
        "inner_macro_f1": thresholds["inner_macro_f1"],
        "method": "frozen nested grouped-CV tuning objective applied to all reference groups; no holdout data involved",
        "design_sha256": det.sha256_file(args.design),
        "seed": design["seed"],
    }
    prep.write_json(args.out, payload)
    print(f"KS threshold refit PASS: min_identity={payload['min_identity']} min_margin={payload['min_margin']} out={args.out}")
    return 0


def cmd_tree_evidence(args: argparse.Namespace) -> int:
    design = json.loads(args.design.read_text())
    unit_to_group = design["unit_to_group"]
    manifest = {r["ref_protein_id"]: r for r in prep.read_tsv(args.manifest)}
    unit_rows = prep.read_tsv(args.units_tsv)
    unit_labels = {r["unit_id"]: manifest[r["protein_id"]]["label"] for r in unit_rows}
    tree = Phylo.read(str(args.treefile), "newick")
    # IQ-TREE sanitizes Newick-unsafe characters in tip names (':' and '+'
    # -> '_'); map back to full unit IDs, verifying the mapping is collision-free.
    desanitize = {u.replace(":", "_").replace("+", "_"): u for u in unit_labels}
    if len(desanitize) != len(unit_labels):
        raise ValueError("Sanitized unit-ID collision; tree tips cannot be mapped uniquely")
    unknown = [t.name for t in tree.get_terminals() if t.name not in desanitize]
    if unknown:
        raise ValueError(f"Tree tips absent from units: {unknown[:5]}")
    for terminal in tree.get_terminals():
        terminal.name = desanitize[terminal.name]
    tips = [t.name for t in tree.get_terminals()]
    id_index, matrix = clf.load_identity_npz(args.identity)
    per_unit: dict[str, dict] = {}
    agree = 0
    for tip in tips:
        group = unit_to_group[tip]
        best_tree: Optional[tuple[float, str]] = None
        best_aln: Optional[tuple[float, str]] = None
        for other in tips:
            if other == tip or unit_to_group[other] == group:
                continue
            dist = tree.distance(tip, other)
            if best_tree is None or dist < best_tree[0]:
                best_tree = (dist, other)
            ident = float(matrix[id_index[tip], id_index[other]])
            if best_aln is None or ident > best_aln[0]:
                best_aln = (ident, other)
        if best_tree is None or best_aln is None:
            continue
        tree_class = unit_labels[best_tree[1]]
        aln_class = unit_labels[best_aln[1]]
        agrees = tree_class == aln_class
        agree += int(agrees)
        per_unit[tip] = {
            "tree_nearest": best_tree[1], "tree_nearest_class": tree_class,
            "tree_patristic_distance": round(float(best_tree[0]), 6),
            "alignment_nearest": best_aln[1], "alignment_nearest_class": aln_class,
            "agrees_with_alignment_NN": agrees,
        }
    by_class: dict[str, dict] = {}
    for cls in CLASSES:
        rows = [v for k, v in per_unit.items() if unit_labels[k] == cls]
        by_class[cls] = {"n": len(rows), "agreement": round(sum(r["agrees_with_alignment_NN"] for r in rows) / len(rows), 6) if rows else 0.0}
    payload = {
        "format": "hapto_ks_tree_evidence_v1",
        "method": "patristic nearest reference in IQ-TREE reference tree vs alignment nearest reference; same evaluation group excluded; queries are not placed (EPA-ng unavailable)",
        "treefile": det.file_metadata(args.treefile),
        "n_tips": len(tips),
        "overall_agreement": round(agree / len(per_unit), 6) if per_unit else 0.0,
        "per_class_agreement": by_class,
        "per_unit": per_unit,
    }
    prep.write_json(args.out, payload)
    print(f"Tree evidence PASS: tips={len(tips)} agreement={payload['overall_agreement']} out={args.out}")
    return 0


def cmd_gate(args: argparse.Namespace) -> int:
    summary = json.loads(args.validation_summary.read_text())
    design = json.loads(args.design.read_text())
    frozen_summary = json.loads((args.frozen_dir / "benchmark_summary.json").read_text())
    recheck_summary = json.loads((args.recheck_dir / "benchmark_summary.json").read_text())
    frozen_loci = (args.frozen_dir / "locus_metrics.tsv").read_bytes()
    recheck_loci = (args.recheck_dir / "locus_metrics.tsv").read_bytes()
    items: list[dict] = []

    def add(name: str, passed: bool, detail: dict) -> None:
        items.append({"item": name, "status": "PASS" if passed else "FAIL", **detail})

    add("provenance_and_leakage_checks",
        summary["design_checksums_verified"] and summary["groups_label_homogeneous"] and summary["no_train_test_group_overlap"],
        {"design_sha256": summary["design_sha256"],
         "nested_cv_folds_audited": len(summary["nested_cv_group_audit"])})
    primary = summary["primary"]
    add("primary_macro_f1_ge_0.90", primary["macro_f1"] >= 0.90,
        {"macro_f1": primary["macro_f1"], "balanced_accuracy": primary["balanced_accuracy"],
         "coverage": primary["coverage"]})
    recall_detail = {}
    recall_ok = True
    for cls in summary["gate_classes_adequately_represented"]:
        rec = primary["per_class"][cls]["recall"]
        recall_detail[cls] = rec
        recall_ok = recall_ok and rec >= 0.80
    add("adequately_represented_non_pkzilla_recall_ge_0.80", recall_ok, recall_detail)
    rs = recheck_summary["summary"]
    loci_identical = frozen_loci == recheck_loci
    coverage_min = rs["pkzilla_min_unmerged_coverage_same_strand"]
    add("frozen_12b1_recall_and_coverage_retained",
        loci_identical and rs["pkzilla_recall_same_strand"] == 3
        and rs["pkzilla_unmerged_loci_total"] == 3 and coverage_min >= 0.90
        and rs == frozen_summary["summary"],
        {"locus_metrics_identical": loci_identical,
         "recall": rs["pkzilla_recall_same_strand"], "min_coverage": coverage_min})
    control_rows = [r for r in prep.read_tsv(args.per_group_metrics)
                    if r["label"] in {"PUFA_synthase", "FAS_KAS"}]
    n_controls = len(control_rows)
    false_calls = [r for r in control_rows if int(r["n_high_confidence_PKZILLA_like"]) > 0]
    rate = len(false_calls) / n_controls if n_controls else 1.0
    add("pufa_fas_control_false_call_rate_lt_5pct", rate < 0.05,
        {"control_source_groups": n_controls, "false_call_groups": len(false_calls),
         "rate": round(rate, 6),
         "raw_high_confidence_PKZILLA_like_units": {r["group_id"]: r["n_high_confidence_PKZILLA_like"] for r in control_rows},
         "note": "tiny control set; raw counts are the primary evidence, not a population estimate"})
    labels_seen = {r["predicted_class"] for r in prep.read_tsv(args.per_domain_predictions)}
    add("labels_within_stable_set_no_toxicity_claims",
        labels_seen <= set(CLASSES) | {clf.AMBIGUOUS},
        {"labels_seen": sorted(labels_seen)})
    report = {
        "format": "hapto_ks_p4_gate_v1",
        "all_pass": all(i["status"] == "PASS" for i in items),
        "items": items,
        "inputs": {
            "validation_summary": det.file_metadata(args.validation_summary),
            "design": det.file_metadata(args.design),
            "frozen_benchmark_summary": det.file_metadata(args.frozen_dir / "benchmark_summary.json"),
            "recheck_benchmark_summary": det.file_metadata(args.recheck_dir / "benchmark_summary.json"),
        },
        "notes": [
            "Snakemake DAG completion and unit tests are verified separately in the ledger",
            "PUFA LOSO has no PUFA training reference (structural); see small_reference_loso",
        ],
    }
    prep.write_json(args.out, report)
    for item in items:
        print(f"GATE {item['status']}: {item['item']}")
    print(f"P4 gate {'PASS' if report['all_pass'] else 'FAIL'}: out={args.out}")
    return 0 if report["all_pass"] else 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    fr = sub.add_parser("freeze", help="Freeze grouped validation design before scoring.")
    fr.add_argument("--units-tsv", type=Path, required=True)
    fr.add_argument("--manifest", type=Path, required=True)
    fr.add_argument("--alias-map", type=Path, required=True)
    fr.add_argument("--out", type=Path, required=True)
    fr.add_argument("--seed", type=int, default=DEFAULT_SEED)
    fr.add_argument("--outer-folds", type=int, default=5)
    fr.add_argument("--inner-folds", type=int, default=3)

    ev = sub.add_parser("evaluate", help="Score the frozen design with training-only tuning.")
    ev.add_argument("--design", type=Path, required=True)
    ev.add_argument("--units-tsv", type=Path, required=True)
    ev.add_argument("--manifest", type=Path, required=True)
    ev.add_argument("--alias-map", type=Path, required=True)
    ev.add_argument("--identity", type=Path, required=True)
    ev.add_argument("--outdir", type=Path, required=True)

    rf = sub.add_parser("refit", help="Final annotation thresholds from the frozen tuning objective on all reference groups.")
    rf.add_argument("--design", type=Path, required=True)
    rf.add_argument("--units-tsv", type=Path, required=True)
    rf.add_argument("--manifest", type=Path, required=True)
    rf.add_argument("--alias-map", type=Path, required=True)
    rf.add_argument("--identity", type=Path, required=True)
    rf.add_argument("--out", type=Path, required=True)

    te = sub.add_parser("tree-evidence", help="Patristic vs alignment nearest-reference agreement.")
    te.add_argument("--treefile", type=Path, required=True)
    te.add_argument("--design", type=Path, required=True)
    te.add_argument("--units-tsv", type=Path, required=True)
    te.add_argument("--manifest", type=Path, required=True)
    te.add_argument("--identity", type=Path, required=True)
    te.add_argument("--out", type=Path, required=True)

    ga = sub.add_parser("gate", help="Quantitative P4 exit-gate report.")
    ga.add_argument("--validation-summary", type=Path, required=True)
    ga.add_argument("--design", type=Path, required=True)
    ga.add_argument("--per-domain-predictions", type=Path, required=True)
    ga.add_argument("--per-group-metrics", type=Path, required=True)
    ga.add_argument("--frozen-dir", type=Path, required=True)
    ga.add_argument("--recheck-dir", type=Path, required=True)
    ga.add_argument("--out", type=Path, required=True)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    handlers = {"freeze": cmd_freeze, "evaluate": cmd_evaluate, "refit": cmd_refit,
                "tree-evidence": cmd_tree_evidence, "gate": cmd_gate}
    return handlers[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())