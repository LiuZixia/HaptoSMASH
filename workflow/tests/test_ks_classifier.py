#!/usr/bin/env python3
"""Unit and synthetic integration tests for the P4 KS reference classifier."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import benchmark_ks_classifier as bm  # noqa: E402
import classify_ks_domains as clf  # noqa: E402
import prepare_ks_references as prep  # noqa: E402


def make_doc(status="active", quality="questionable", subclass="Type I", module_active=True):
    return {
        "accession": "BGC0000001", "version": 5, "status": status, "quality": quality,
        "taxonomy": {"name": "Streptomyces sp.", "ncbiTaxId": 1883},
        "biosynthesis": {
            "classes": [{"class": "PKS", "subclass": subclass}],
            "modules": [{
                "type": "pks-modular", "name": "1", "active": module_active,
                "ks_domain": {"type": "ketosynthase", "gene": "AEK75502.1"},
            }],
        },
    }


def make_record(versioned="BGC0000001.5", gene_id="AEK75502.1", protein_acc="AEK75502.1", seq="M" * 50):
    return prep.MibigFastaRecord(versioned, "c1", "1-150", "+", gene_id, "polyketide_synthase", protein_acc, seq)


def make_call(pid, acc, start, end, env_start=None, env_end=None):
    return prep.KsCall(
        call_id=f"{pid}:{acc}:{start}-{end}", protein_id=pid, accession=acc,
        model_name=acc.split(".")[0], aa_start=start, aa_end=end,
        env_start=start - 5 if env_start is None else env_start,
        env_end=end + 5 if env_end is None else env_end,
        i_evalue=1e-30, c_evalue=1e-30, dom_bitscore=100.0,
        ga_seq_threshold=25.0, ga_dom_threshold=25.0,
    )


# --- P4.1 candidate rule and versioned joins ---------------------------------

def test_candidate_rule_accepts_active_modular_type1():
    assert prep.is_candidate_bgc(make_doc(), require_high_quality=False)


def test_candidate_rule_rejects_retired_wrong_subclass_inactive_module():
    assert not prep.is_candidate_bgc(make_doc(status="retired"), require_high_quality=False)
    assert not prep.is_candidate_bgc(make_doc(subclass="Type II"), require_high_quality=False)
    assert not prep.is_candidate_bgc(make_doc(module_active=False), require_high_quality=False)


def test_candidate_rule_high_quality_guard():
    assert not prep.is_candidate_bgc(make_doc(quality="questionable"), require_high_quality=True)
    assert prep.is_candidate_bgc(make_doc(quality="high"), require_high_quality=True)


def test_join_exact_protein_and_gene_id():
    doc = make_doc()
    rec = make_record(gene_id="locA", protein_acc="AEK75502.1")
    assert prep.join_ks_gene(doc, "AEK75502.1", [rec])[1] == "ok"
    doc2 = make_doc()
    doc2["biosynthesis"]["modules"][0]["ks_domain"]["gene"] = "locA"
    assert prep.join_ks_gene(doc2, "locA", [rec])[1] == "ok"


def test_join_rejects_missing_ambiguous_version_mismatch():
    doc = make_doc()
    assert prep.join_ks_gene(doc, "AEK75502.1", [])[1] == "missing_exact_identifier_join"
    two = [make_record(), make_record(seq="M" * 60)]
    assert prep.join_ks_gene(doc, "AEK75502.1", two)[1] == "ambiguous_multiple_fasta_records"
    wrong_ver = [make_record(versioned="BGC0000001.4")]
    assert prep.join_ks_gene(doc, "AEK75502.1", wrong_ver)[1].startswith("versioned_bgc_mismatch")


def test_taxonomy_xml_superkingdom():
    xml = """<TaxaSet><Taxon><TaxId>1883</TaxId><ScientificName>Streptomyces</ScientificName>
    <LineageEx><Taxon><Rank>superkingdom</Rank><ScientificName>Bacteria</ScientificName></Taxon>
    <Taxon><Rank>phylum</Rank><ScientificName>Actinomycetota</ScientificName></Taxon></LineageEx>
    </Taxon></TaxaSet>"""
    info = prep.parse_taxonomy_xml(xml)
    assert info["superkingdom"] == "Bacteria"
    assert "Actinomycetota" in info["lineage"]


def test_taxonomy_xml_domain_rank_label():
    # current NCBI eutils XML uses rank "domain" instead of legacy "superkingdom"
    xml = """<TaxaSet><Taxon><TaxId>34</TaxId><ScientificName>Myxococcus xanthus</ScientificName>
    <LineageEx><Taxon><Rank>domain</Rank><ScientificName>Bacteria</ScientificName></Taxon>
    <Taxon><Rank>phylum</Rank><ScientificName>Myxococcota</ScientificName></Taxon></LineageEx>
    </Taxon></TaxaSet>"""
    info = prep.parse_taxonomy_xml(xml)
    assert info["superkingdom"] == "Bacteria"


# --- P4.2 extraction grouping and bounds -------------------------------------

def test_overlapping_ks_halves_form_one_unit():
    calls = [make_call("P1", "PF00109.33", 10, 200), make_call("P1", "PF02801.29", 190, 320)]
    units = prep.group_ks_calls(calls)
    assert len(units) == 1
    assert (units[0].aa_start, units[0].aa_end) == (10, 320)
    assert units[0].models == "PF00109.33+PF02801.29"


def test_separated_ks_domains_not_merged():
    calls = [make_call("P1", "PF00109.33", 10, 200), make_call("P1", "PF00109.33", 500, 700)]
    units = prep.group_ks_calls(calls)
    assert len(units) == 2
    assert [u.aa_start for u in units] == [10, 500]


def test_envelope_overlap_chains_calls():
    calls = [make_call("P1", "PF00109.33", 10, 200, 5, 230),
             make_call("P1", "PF16197.13", 220, 300, 210, 310),
             make_call("P1", "PF02801.29", 290, 400, 280, 410)]
    units = prep.group_ks_calls(calls)
    assert len(units) == 1
    assert (units[0].aa_start, units[0].aa_end) == (10, 400)


def test_unit_id_stable_and_bounds_checked():
    uid = prep.make_unit_id("P1", 10, 320, ["PF02801.29", "PF00109.33", "PF00109.33"])
    assert uid == "P1:10-320:PF00109.33+PF02801.29"
    unit = prep.KsUnit(unit_id=uid, protein_id="P1", aa_start=10, aa_end=320)
    with pytest.raises(ValueError):
        unit.sequence("M" * 100)
    assert unit.sequence("M" * 400) == "M" * 310


def test_invalid_call_interval_rejected():
    with pytest.raises(ValueError):
        prep.group_ks_calls([make_call("P1", "PF00109.33", 50, 50)])


def test_exact_dedup_alias_map():
    rows = [
        {"unit_id": "b:1-10:PF00109.33", "sequence_sha256": "shaA"},
        {"unit_id": "a:1-10:PF00109.33", "sequence_sha256": "shaA"},
        {"unit_id": "c:1-10:PF00109.33", "sequence_sha256": "shaB"},
    ]
    reps, aliases = prep.exact_dedup(rows)
    assert reps == ["a:1-10:PF00109.33", "c:1-10:PF00109.33"]
    assert aliases[0]["alias_unit_id"] == "b:1-10:PF00109.33"
    assert aliases[0]["representative_unit_id"] == "a:1-10:PF00109.33"
    assert aliases[0]["kind"] == "exact"


# --- identity and classification ---------------------------------------------

def test_alignment_identity_hand_computed():
    aligned = {"a": "AC-GT", "b": "ACG-T", "c": "TT-GA"}
    ids, mat = clf.alignment_identity_matrix(aligned)
    ia, ib, ic = ids.index("a"), ids.index("b"), ids.index("c")
    # a vs b: both non-gap at pos 0,1,3,4 -> A,C,G,T vs A,C,-,T wait pos3 a=G b=- -> excluded
    # positions both non-gap: 0(A,A),1(C,C),4(T,T) -> 3/3 = 1.0
    assert mat[ia, ib] == pytest.approx(1.0)
    # a vs c: pos0 A/T,1 C/T,3 G/G,4 T/A -> 1/4
    assert mat[ia, ic] == pytest.approx(0.25)
    assert mat[ia, ia] == 1.0


def test_alignment_unequal_lengths_rejected():
    with pytest.raises(ValueError):
        clf.alignment_identity_matrix({"a": "AC", "b": "A"})


def test_reheader_restores_unit_ids(tmp_path):
    # trimAl truncates names at ':'; reheader must restore full unit IDs by order
    source = tmp_path / "source.fasta"
    trimmed = tmp_path / "trimmed.fasta"
    out = tmp_path / "restored.fasta"
    ids = ["P1:10-200:PF00109.33", "P1:500-700:PF00109.33"]
    prep.write_fasta(source, ((uid, "ACDE") for uid in ids))
    prep.write_fasta(trimmed, (("P1", "ACE"), ("P1", "ADE")))
    args = clf.build_parser().parse_args([
        "reheader", "--source", str(source), "--trimmed", str(trimmed), "--out", str(out),
    ])
    assert clf.cmd_reheader(args) == 0
    from Bio import SeqIO
    recs = list(SeqIO.parse(str(out), "fasta"))
    assert [r.id for r in recs] == ids
    assert [str(r.seq) for r in recs] == ["ACE", "ADE"]
    prep.write_fasta(trimmed, (("P1", "ACE"),))
    with pytest.raises(ValueError, match="count mismatch"):
        clf.cmd_reheader(args)


def test_classify_unit_confident_and_abstentions():
    refs = ["r1", "r2", "r3"]
    labels = {"r1": "PKZILLA_like", "r2": "PKZILLA_like", "r3": "bacterial_modular_PKS"}
    ident = {"r1": 0.8, "r2": 0.7, "r3": 0.4}
    out = clf.classify_unit(refs, labels, ident, min_identity=0.3, min_margin=0.05)
    assert out["class"] == "PKZILLA_like"
    assert out["nearest_reference"] == "r1"
    assert out["class_margin"] == pytest.approx(0.4)
    low = clf.classify_unit(refs, labels, ident, min_identity=0.9, min_margin=0.05)
    assert low["class"] == "ambiguous" and low["abstention_reason"] == "low_identity"
    tight = clf.classify_unit(refs, labels, {"r1": 0.8, "r2": 0.7, "r3": 0.79},
                              min_identity=0.3, min_margin=0.05)
    assert tight["class"] == "ambiguous" and tight["abstention_reason"] == "low_margin"
    none = clf.classify_unit([], {}, {}, min_identity=0.3, min_margin=0.05)
    assert none["abstention_reason"] == "no_reference"
    single = clf.classify_unit(["r1"], {"r1": "PKZILLA_like"}, {"r1": 0.8},
                               min_identity=0.3, min_margin=0.05)
    assert single["class"] == "PKZILLA_like" and single["class_margin"] == pytest.approx(0.8)


def test_vectorized_matches_dict_classifier():
    rng = np.random.default_rng(7)
    n = 10
    mat = rng.uniform(0.1, 0.95, size=(n, n)).astype(np.float32)
    mat = (mat + mat.T) / 2
    np.fill_diagonal(mat, 1.0)
    classes = bm.CLASSES
    labels = np.array([classes[i % 4] for i in range(n)])
    train_idx = np.arange(0, 8)
    test_idx = np.arange(8, 10)
    best, _ = bm.best_per_class(mat, test_idx, train_idx, labels[train_idx])
    pred = bm.predict_from_best(best, 0.3, 0.05)
    ids = [f"u{i}" for i in range(n)]
    ref_labels = {ids[i]: labels[i] for i in train_idx}
    for j, qi in enumerate(test_idx):
        ident = {ids[i]: float(mat[qi, i]) for i in train_idx}
        ref = clf.classify_unit([ids[i] for i in train_idx], ref_labels, ident,
                                min_identity=0.3, min_margin=0.05)
        vi = int(pred["pred_idx"][j])
        vclass = classes[vi] if vi >= 0 else clf.AMBIGUOUS
        assert ref["class"] == vclass
        assert ref["class_margin"] == pytest.approx(float(pred["margin"][j]), abs=1e-5)
        assert ref["identity"] == pytest.approx(float(pred["top_val"][j]), abs=1e-5)


def test_score_counts_abstention_as_miss():
    true = ["PKZILLA_like", "PKZILLA_like", "bacterial_modular_PKS"]
    pred = ["PKZILLA_like", clf.AMBIGUOUS, "bacterial_modular_PKS"]
    metrics = clf_score(true, pred)
    assert metrics["per_class"]["PKZILLA_like"]["recall"] == pytest.approx(0.5)
    assert metrics["coverage"] == pytest.approx(2 / 3)


def clf_score(true, pred):
    return bm.score_predictions(true, pred)


def test_aggregate_hotspot_rule():
    pk = [{"class": "PKZILLA_like", "identity": 0.8}] * 3
    bac = [{"class": "bacterial_modular_PKS", "identity": 0.7}]
    amb = [{"class": "ambiguous", "identity": 0.2}]
    assert clf.aggregate_hotspot(pk + bac)["aggregate_label"] == "PKZILLA_like"
    assert clf.aggregate_hotspot(pk + bac)["high_confidence_PKZILLA_like"] == "true"
    assert clf.aggregate_hotspot([])["aggregate_label"] == "no_ks_evidence"
    assert clf.aggregate_hotspot(amb * 4)["aggregate_label"] == "ambiguous"
    assert clf.aggregate_hotspot(pk[:1] + bac)["aggregate_label"] == "ambiguous"  # tie
    assert clf.aggregate_hotspot(pk + amb * 4)["aggregate_label"] == "ambiguous"  # >50% ambiguous
    # TSV-read rows carry string identities (cmd_annotate path)
    tsv_rows = [{"class": "PKZILLA_like", "identity": "0.9"},
                {"class": "PKZILLA_like", "identity": "0.8"}]
    agg = clf.aggregate_hotspot(tsv_rows)
    assert agg["aggregate_label"] == "PKZILLA_like"
    assert agg["mean_identity_classified"] == pytest.approx(0.85)


# --- grouped validation design -----------------------------------------------

def synthetic_manifest():
    rows = []
    for i in range(6):
        rows.append({"ref_protein_id": f"B{i}", "label": "bacterial_modular_PKS",
                     "source_type": "mibig", "bgc_accession": f"BGC{i:07d}"})
    rows.append({"ref_protein_id": "PKZILLA-1", "label": "PKZILLA_like",
                 "source_type": "seed", "bgc_accession": ""})
    rows.append({"ref_protein_id": "PFAA_SHEON", "label": "PUFA_synthase",
                 "source_type": "seed", "bgc_accession": ""})
    rows.append({"ref_protein_id": "FAS1", "label": "FAS_KAS",
                 "source_type": "seed", "bgc_accession": ""})
    return rows


def synthetic_units():
    rows = []
    for prot in [r["ref_protein_id"] for r in synthetic_manifest()]:
        for k, (s, e) in enumerate([(10, 200), (500, 700)]):
            rows.append({"unit_id": f"{prot}:{s}-{e}:PF00109.33", "protein_id": prot,
                         "aa_start": s, "aa_end": e, "sequence_sha256": f"sha_{prot}_{k}"})
    return rows


def test_groups_union_bgc_protein_and_near_identity():
    units = synthetic_units()
    manifest = synthetic_manifest()
    # two proteins of one BGC must share a group
    manifest[1]["bgc_accession"] = manifest[0]["bgc_accession"]
    alias = [{"alias_unit_id": units[4]["unit_id"], "representative_unit_id": units[0]["unit_id"],
              "kind": "near_identity", "sequence_sha256": ""}]
    groups, u2g, conflicts = bm.build_groups(units, manifest, alias)
    assert not conflicts
    assert u2g[units[0]["unit_id"]] == u2g[units[1]["unit_id"]]  # same protein
    assert u2g[units[0]["unit_id"]] == u2g[units[2]["unit_id"]]  # same BGC
    assert u2g[units[0]["unit_id"]] == u2g[units[4]["unit_id"]]  # near-identity chain
    assert u2g[units[0]["unit_id"]] != u2g["PKZILLA-1:10-200:PF00109.33"]


def test_cross_label_group_conflict_detected():
    units = synthetic_units()
    manifest = synthetic_manifest()
    alias = [{"alias_unit_id": "PKZILLA-1:10-200:PF00109.33",
              "representative_unit_id": units[0]["unit_id"], "kind": "near_identity", "sequence_sha256": ""}]
    _, _, conflicts = bm.build_groups(units, manifest, alias)
    assert conflicts


def write_synthetic_inputs(tmp_path: Path):
    units = synthetic_units()
    manifest = synthetic_manifest()
    units_tsv = tmp_path / "units.tsv"
    manifest_tsv = tmp_path / "manifest.tsv"
    alias_tsv = tmp_path / "alias.tsv"
    prep.write_tsv(units_tsv, ["unit_id", "protein_id", "aa_start", "aa_end", "sequence_sha256"], units)
    prep.write_tsv(manifest_tsv, ["ref_protein_id", "label", "source_type", "bgc_accession"], manifest)
    prep.write_tsv(alias_tsv, ["alias_unit_id", "representative_unit_id", "kind", "sequence_sha256"], [])
    ids = sorted(u["unit_id"] for u in units)
    idx = {u: i for i, u in enumerate(ids)}
    labels = {r["ref_protein_id"]: r["label"] for r in manifest}
    n = len(ids)
    # cross-class identity 0.1 is below every grid min_identity, so held-out
    # singleton classes must abstain (low_identity) regardless of tuning
    mat = np.full((n, n), 0.1, dtype=np.float32)
    for u in units:
        for v in units:
            if labels[u["protein_id"]] == labels[v["protein_id"]]:
                mat[idx[u["unit_id"]], idx[v["unit_id"]]] = 0.9
    np.fill_diagonal(mat, 1.0)
    identity = tmp_path / "identity.npz"
    np.savez_compressed(identity, ids=np.array(ids), matrix=mat)
    return units_tsv, manifest_tsv, alias_tsv, identity


def test_inner_tune_excludes_outer_holdout_groups(tmp_path, monkeypatch):
    _, manifest_tsv, _, identity = write_synthetic_inputs(tmp_path)
    units = synthetic_units()
    manifest = prep.read_tsv(manifest_tsv)
    labels = {r["ref_protein_id"]: r["label"] for r in manifest}
    unit_labels = {u["unit_id"]: labels[u["protein_id"]] for u in units}
    unit_to_group = {u["unit_id"]: f"G_{u['protein_id']}" for u in units}
    data = np.load(identity)
    ids = [str(uid) for uid in data["ids"]]
    id_index = {uid: i for i, uid in enumerate(ids)}
    outer_holdouts = {"G_B0", "G_PKZILLA-1"}
    train_groups = sorted(set(unit_to_group.values()) - outer_holdouts)
    design = {
        "inner_folds": 3,
        "threshold_grid": {"min_identity": [0.45], "min_margin": [0.02]},
    }
    observed_partitions = []
    real_best_per_class = bm.best_per_class

    def spy_best_per_class(matrix, test_idx, train_idx, train_labels):
        observed_partitions.append((
            {unit_to_group[ids[i]] for i in test_idx},
            {unit_to_group[ids[i]] for i in train_idx},
        ))
        return real_best_per_class(matrix, test_idx, train_idx, train_labels)

    monkeypatch.setattr(bm, "best_per_class", spy_best_per_class)
    _, inner_predictions, audit = bm._inner_tune(
        data["matrix"], id_index, units, unit_labels, unit_to_group,
        train_groups, design, 17,
    )

    # Three folds in threshold selection plus three in calibration collection.
    assert len(observed_partitions) == 6
    for inner_test, inner_train in observed_partitions:
        assert inner_test <= set(train_groups)
        assert inner_train <= set(train_groups)
        assert inner_test.isdisjoint(outer_holdouts)
        assert inner_train.isdisjoint(outer_holdouts)
        assert inner_test.isdisjoint(inner_train)
    assert all(unit_to_group[p["unit_id"]] not in outer_holdouts for p in inner_predictions)
    assert audit["n_inner_folds"] == 3
    assert audit["outer_holdout_groups_in_inner_training"] == []
    assert audit["outer_holdout_groups_in_inner_testing"] == []
    assert audit["inner_train_test_group_overlap"] == []
    assert audit["no_train_test_group_overlap"]


def test_synthetic_freeze_evaluate_and_checksum_enforcement(tmp_path):
    units_tsv, manifest_tsv, alias_tsv, identity = write_synthetic_inputs(tmp_path)
    design_path = tmp_path / "design.json"
    args = bm.build_parser().parse_args([
        "freeze", "--units-tsv", str(units_tsv), "--manifest", str(manifest_tsv),
        "--alias-map", str(alias_tsv), "--out", str(design_path),
    ])
    assert bm.cmd_freeze(args) == 0
    design = json.loads(design_path.read_text())
    # every unit in exactly one outer test fold; no group tested twice
    seen_units = []
    seen_groups = []
    for fold in design["folds"]:
        for gid in fold["test_group_ids"]:
            seen_groups.append(gid)
            seen_units.extend(design["groups"][gid]["unit_ids"])
    assert len(seen_groups) == len(set(seen_groups))
    assert sorted(seen_units) == sorted(design["unit_to_group"])
    outdir = tmp_path / "validation"
    args = bm.build_parser().parse_args([
        "evaluate", "--design", str(design_path), "--units-tsv", str(units_tsv),
        "--manifest", str(manifest_tsv), "--alias-map", str(alias_tsv),
        "--identity", str(identity), "--outdir", str(outdir),
    ])
    assert bm.cmd_evaluate(args) == 0
    summary = json.loads((outdir / "validation_summary.json").read_text())
    assert summary["design_checksums_verified"]
    assert summary["primary"]["per_class"]["bacterial_modular_PKS"]["recall"] == pytest.approx(1.0)
    # single PKZILLA source protein held out -> no PKZILLA training reference -> abstention
    per_domain = prep.read_tsv(outdir / "per_domain_predictions.tsv")
    pk_rows = [r for r in per_domain if r["true_class"] == "PKZILLA_like"]
    assert pk_rows and all(r["predicted_class"] == "ambiguous" for r in pk_rows)
    # refit: final annotation thresholds from the same frozen objective on all groups
    refit_out = tmp_path / "final_thresholds.json"
    args = bm.build_parser().parse_args([
        "refit", "--design", str(design_path), "--units-tsv", str(units_tsv),
        "--manifest", str(manifest_tsv), "--alias-map", str(alias_tsv),
        "--identity", str(identity), "--out", str(refit_out),
    ])
    assert bm.cmd_refit(args) == 0
    final = json.loads(refit_out.read_text())
    assert final["min_identity"] in bm.MIN_IDENTITY_GRID
    assert final["min_margin"] in bm.MIN_MARGIN_GRID
    assert final["design_sha256"] == summary["design_sha256"]
    # tampering with inputs after freeze must be rejected
    with units_tsv.open("a", encoding="utf-8") as handle:
        handle.write("\n")
    with pytest.raises(ValueError, match="checksum mismatch"):
        bm.cmd_evaluate(args)


def test_evaluate_alias_units_use_representative_rows(tmp_path):
    # Dedup: the identity matrix contains representatives only; aliased units
    # must be evaluated via their representative's row, in the same fold.
    units_tsv, manifest_tsv, alias_tsv, identity = write_synthetic_inputs(tmp_path)
    units = synthetic_units()
    alias_id, rep_id = units[4]["unit_id"], units[0]["unit_id"]
    prep.write_tsv(alias_tsv, ["alias_unit_id", "representative_unit_id", "kind", "sequence_sha256"],
                   [{"alias_unit_id": alias_id, "representative_unit_id": rep_id,
                     "kind": "near_identity", "sequence_sha256": ""}])
    data = np.load(identity)
    ids, mat = list(data["ids"]), data["matrix"]
    keep = [i for i, u in enumerate(ids) if u != alias_id]
    np.savez_compressed(identity, ids=np.array([ids[i] for i in keep]),
                        matrix=mat[np.ix_(keep, keep)])
    design_path = tmp_path / "design.json"
    args = bm.build_parser().parse_args([
        "freeze", "--units-tsv", str(units_tsv), "--manifest", str(manifest_tsv),
        "--alias-map", str(alias_tsv), "--out", str(design_path),
    ])
    assert bm.cmd_freeze(args) == 0
    design = json.loads(design_path.read_text())
    assert design["unit_to_group"][alias_id] == design["unit_to_group"][rep_id]
    outdir = tmp_path / "validation"
    args = bm.build_parser().parse_args([
        "evaluate", "--design", str(design_path), "--units-tsv", str(units_tsv),
        "--manifest", str(manifest_tsv), "--alias-map", str(alias_tsv),
        "--identity", str(identity), "--outdir", str(outdir),
    ])
    assert bm.cmd_evaluate(args) == 0
    per_domain = prep.read_tsv(outdir / "per_domain_predictions.tsv")
    alias_rows = [r for r in per_domain if r["unit_id"] == alias_id]
    assert len(alias_rows) == 1
    assert alias_rows[0]["predicted_class"] == "bacterial_modular_PKS"
    args = bm.build_parser().parse_args([
        "refit", "--design", str(design_path), "--units-tsv", str(units_tsv),
        "--manifest", str(manifest_tsv), "--alias-map", str(alias_tsv),
        "--identity", str(identity), "--out", str(tmp_path / "final_thresholds.json"),
    ])
    assert bm.cmd_refit(args) == 0


def test_tree_evidence_desanitizes_tip_names(tmp_path):
    # IQ-TREE writes ':' as '_' in Newick tip names; evidence must map back.
    units_tsv, manifest_tsv, alias_tsv, identity = write_synthetic_inputs(tmp_path)
    design_path = tmp_path / "design.json"
    args = bm.build_parser().parse_args([
        "freeze", "--units-tsv", str(units_tsv), "--manifest", str(manifest_tsv),
        "--alias-map", str(alias_tsv), "--out", str(design_path),
    ])
    assert bm.cmd_freeze(args) == 0
    units = synthetic_units()
    sanitized = [u["unit_id"].replace(":", "_").replace("+", "_") for u in units]
    treefile = tmp_path / "ref.treefile"
    treefile.write_text("(" + ",".join(f"{name}:0.1" for name in sanitized) + ");\n")
    out = tmp_path / "tree_evidence.json"
    args = bm.build_parser().parse_args([
        "tree-evidence", "--treefile", str(treefile), "--design", str(design_path),
        "--units-tsv", str(units_tsv), "--manifest", str(manifest_tsv),
        "--identity", str(identity), "--out", str(out),
    ])
    assert bm.cmd_tree_evidence(args) == 0
    payload = json.loads(out.read_text())
    assert payload["n_tips"] == len(units)
    assert set(payload["per_unit"]) == {u["unit_id"] for u in units}