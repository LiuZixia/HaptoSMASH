#!/usr/bin/env python3
"""P4 KS reference curation, consistent KS-domain extraction, and deduplication.

Subcommands
-----------
curate          Enumerate MIBiG bacterial modular-PKS candidates (approved deviation:
                active + Type I + active pks-modular ks_domain; per-record quality kept),
                verify bacterial taxonomy via dated NCBI eutils cache, join versioned
                FASTA BGC/protein identifiers exactly, add sha256-verified seed anchors.
extract         Scan full-length proteins with the four versioned Track A KS HMMs at
                gathering thresholds; group overlapping calls into KS units with an
                explicit evidence map; optionally cross-check protein-relative truth BEDs.
extract-track-a Build query KS units from an existing Track A domains.tsv through the
                frozen six-frame ORF coordinate contract (no re-scanning, no new filters).
dedup           Exact SHA-256 deduplication with alias map plus MMseqs2 near-identity
                clustering; each near-identity cluster stays in one evaluation partition.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, Optional

import Bio
import pyhmmer
from Bio import SeqIO

import detect_gigasynthase_hotspots as det

REFERENCE_SET_VERSION = "ks_ref_v1"
SEED_LABELS = {
    "PKZILLA-1": "PKZILLA_like",
    "PKZILLA-2": "PKZILLA_like",
    "PKZILLA-3": "PKZILLA_like",
    "PKZILLA-B1": "PKZILLA_like",
    "PFAA_SHEON": "PUFA_synthase",
    "XP_005790240.1": "FAS_KAS",
    "XP_005793321.1": "FAS_KAS",
}
STABLE_LABELS = frozenset({"PKZILLA_like", "bacterial_modular_PKS", "PUFA_synthase", "FAS_KAS"})
EUTILS_TAXONOMY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=taxonomy&id={taxid}&retmode=xml"

MANIFEST_FIELDS = [
    "ref_protein_id", "label", "source_type", "bgc_accession", "bgc_version",
    "organism", "ncbi_taxid", "taxonomy_superkingdom", "taxonomy_source",
    "source_protein_accession", "source_gene_id", "ks_module_names", "mibig_status",
    "mibig_quality", "length_aa", "sequence_sha256", "source_file", "source_sha256",
    "evidence_notes",
]
RAW_CALL_FIELDS = [
    "call_id", "protein_id", "accession", "model_name", "aa_start", "aa_end",
    "env_start", "env_end", "i_evalue", "c_evalue", "dom_bitscore",
    "ga_seq_threshold", "ga_dom_threshold", "threshold_mode",
]
UNIT_FIELDS = [
    "unit_id", "protein_id", "aa_start", "aa_end", "length_aa", "models",
    "n_calls", "member_call_ids", "sequence_sha256",
]
QUERY_UNIT_FIELDS = UNIT_FIELDS + ["orf_id", "contig", "strand", "frame", "g_start", "g_end"]


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
        handle.write("\n")
    tmp.replace(path)


def write_tsv(path: Path, fields: list[str], rows: Iterable[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_fasta(path: Path, records: Iterable[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            for i in range(0, len(seq), 60):
                handle.write(seq[i:i + 60] + "\n")


# ---------------------------------------------------------------------------
# P4.1 curate
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class MibigFastaRecord:
    versioned_bgc: str
    contig: str
    span: str
    strand: str
    gene_id: str
    annotation: str
    protein_acc: str
    sequence: str

    @property
    def bgc_accession(self) -> str:
        return self.versioned_bgc.split(".")[0]


def is_candidate_bgc(doc: dict, *, require_high_quality: bool) -> bool:
    """Approved deviation (user-approved 2026-11-27): quality=='high' is never co-active
    in local MIBiG 4.0, so the default rule keeps active + Type I + active modular KS
    and records per-record quality instead of filtering on it."""
    if doc.get("status") != "active":
        return False
    if require_high_quality and doc.get("quality") != "high":
        return False
    classes = doc.get("biosynthesis", {}).get("classes", [])
    if not any(c.get("class") == "PKS" and c.get("subclass") == "Type I" for c in classes):
        return False
    return any(
        m.get("type") == "pks-modular" and m.get("ks_domain") and m.get("active")
        for m in doc.get("biosynthesis", {}).get("modules", [])
    )


def active_ks_modules(doc: dict) -> list[dict]:
    return [
        m for m in doc.get("biosynthesis", {}).get("modules", [])
        if m.get("type") == "pks-modular" and m.get("ks_domain") and m.get("active")
    ]


def parse_mibig_fasta(path: Path) -> tuple[dict[str, list[MibigFastaRecord]], list[dict]]:
    by_bgc: dict[str, list[MibigFastaRecord]] = defaultdict(list)
    malformed: list[dict] = []
    for record in SeqIO.parse(str(path), "fasta"):
        fields = record.description.split("|")
        if len(fields) != 7:
            malformed.append({"header": record.description, "reason": "expected_7_pipe_fields"})
            continue
        rec = MibigFastaRecord(
            versioned_bgc=fields[0], contig=fields[1], span=fields[2], strand=fields[3],
            gene_id=fields[4], annotation=fields[5], protein_acc=fields[6],
            sequence=str(record.seq),
        )
        by_bgc[rec.bgc_accession].append(rec)
    return by_bgc, malformed


def join_ks_gene(
    doc: dict, gene: str, records: list[MibigFastaRecord]
) -> tuple[Optional[MibigFastaRecord], str]:
    """Exact identifier join within the same versioned BGC; never annotation text."""
    expected = f"{doc['accession']}.{doc.get('version')}"
    matches = [r for r in records if gene in (r.gene_id, r.protein_acc)]
    if not matches:
        return None, "missing_exact_identifier_join"
    if len(matches) > 1:
        return None, "ambiguous_multiple_fasta_records"
    rec = matches[0]
    if rec.versioned_bgc != expected:
        return None, f"versioned_bgc_mismatch:{rec.versioned_bgc}!={expected}"
    return rec, "ok"


def parse_taxonomy_xml(xml_text: str) -> dict:
    root = ET.fromstring(xml_text)
    taxon = root.find(".//Taxon")
    if taxon is None:
        raise ValueError("No Taxon element in taxonomy XML")
    name_el = taxon.find("ScientificName")
    lineage_el = taxon.find("LineageEx")
    superkingdom = ""
    lineage: list[str] = []
    if lineage_el is not None:
        for member in lineage_el.findall("Taxon"):
            rank = member.findtext("Rank", "")
            sci = member.findtext("ScientificName", "")
            lineage.append(f"{rank}:{sci}")
            # NCBI's current taxonomy XML labels the top cellular rank "domain"
            # (legacy dumps use "superkingdom"); both denote the same level.
            if rank in ("superkingdom", "domain"):
                superkingdom = sci
    return {
        "scientific_name": name_el.text if name_el is not None else "",
        "superkingdom": superkingdom,
        "lineage": ";".join(lineage),
    }


def verify_taxonomy(
    taxids: Iterable[int], cache_dir: Path, *, offline: bool, pace_seconds: float = 0.4
) -> tuple[dict[int, dict], list[dict]]:
    cache_dir.mkdir(parents=True, exist_ok=True)
    results: dict[int, dict] = {}
    fetch_log: list[dict] = []
    for taxid in sorted(set(taxids)):
        cache_path = cache_dir / f"{taxid}.xml"
        url = EUTILS_TAXONOMY_URL.format(taxid=taxid)
        if cache_path.exists():
            fetched = "cache"
        elif offline:
            raise FileNotFoundError(f"Taxonomy cache miss for {taxid} in offline mode: {cache_path}")
        else:
            time.sleep(pace_seconds)
            with urllib.request.urlopen(url, timeout=60) as response:
                payload = response.read()
            cache_path.write_bytes(payload)
            fetched = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
        xml_text = cache_path.read_text(encoding="utf-8")
        info = parse_taxonomy_xml(xml_text)
        info.update({
            "ncbi_taxid": taxid,
            "source_url": url,
            "fetched_utc": fetched,
            "cache_sha256": det.sha256_file(cache_path),
        })
        results[taxid] = info
        fetch_log.append({"ncbi_taxid": taxid, "fetched": fetched, "cache": str(cache_path)})
    return results, fetch_log


def load_seed_anchors(
    pkzilla_faa: Path, pufa_faa: Path, seeds_manifest: Path
) -> list[dict]:
    manifest_rows = {row["sequence_id"]: row for row in read_tsv(seeds_manifest)}
    anchors: list[dict] = []
    for path in (pkzilla_faa, pufa_faa):
        source_sha = det.sha256_file(path)
        for record in SeqIO.parse(str(path), "fasta"):
            if record.id not in SEED_LABELS:
                continue
            seq = str(record.seq)
            seq_sha = sha256_text(seq)
            manifest_row = manifest_rows.get(record.id)
            if manifest_row is None:
                raise ValueError(f"Seed {record.id} absent from seeds manifest")
            if manifest_row["sequence_sha256"] != seq_sha:
                raise ValueError(f"Seed {record.id} sequence sha256 mismatch vs manifest")
            anchors.append({
                "ref_protein_id": record.id,
                "label": SEED_LABELS[record.id],
                "source_type": "seed",
                "bgc_accession": "", "bgc_version": "",
                "organism": manifest_row["species_strain"],
                "ncbi_taxid": "", "taxonomy_superkingdom": "",
                "taxonomy_source": "resources/seeds/manifest.tsv (curated provenance)",
                "source_protein_accession": manifest_row["source_identifier_or_coordinates"],
                "source_gene_id": record.id,
                "ks_module_names": "", "mibig_status": "", "mibig_quality": "",
                "length_aa": len(seq), "sequence_sha256": seq_sha,
                "source_file": str(path), "source_sha256": source_sha,
                "evidence_notes": manifest_row["evidence_notes"],
                "_sequence": seq,
            })
    missing = set(SEED_LABELS) - {a["ref_protein_id"] for a in anchors}
    if missing:
        raise ValueError(f"Missing seed anchors: {sorted(missing)}")
    return anchors


def cmd_curate(args: argparse.Namespace) -> int:
    docs = [json.loads(p.read_text()) for p in sorted(args.mibig_json_dir.glob("*.json"))]
    candidates = [d for d in docs if is_candidate_bgc(d, require_high_quality=args.require_high_quality)]
    by_bgc, malformed = parse_mibig_fasta(args.mibig_fasta)

    joined: dict[str, dict] = {}
    rejected: list[dict] = list(malformed)
    candidate_rows: list[dict] = []
    for doc in candidates:
        acc = doc["accession"]
        records = by_bgc.get(acc, [])
        modules = active_ks_modules(doc)
        genes = sorted({m["ks_domain"]["gene"] for m in modules})
        n_ok = 0
        for gene in genes:
            rec, reason = join_ks_gene(doc, gene, records)
            if rec is None:
                rejected.append({"bgc_accession": acc, "gene": gene, "reason": reason, "details": ""})
                continue
            n_ok += 1
            pid = f"{rec.versioned_bgc}__{rec.protein_acc}"
            if pid not in joined:
                joined[pid] = {
                    "record": rec, "doc": doc, "genes": set(), "modules": [],
                }
            joined[pid]["genes"].add(gene)
            joined[pid]["modules"].extend(
                str(m.get("name", "")) for m in modules if m["ks_domain"]["gene"] == gene
            )
        candidate_rows.append({
            "bgc_accession": acc,
            "bgc_version": str(doc.get("version", "")),
            "organism": doc["taxonomy"]["name"],
            "ncbi_taxid": doc["taxonomy"]["ncbiTaxId"],
            "mibig_status": doc.get("status", ""),
            "mibig_quality": doc.get("quality", ""),
            "n_active_ks_modules": len(modules),
            "n_ks_genes": len(genes),
            "n_exact_joins": n_ok,
        })

    taxids = {joined[pid]["doc"]["taxonomy"]["ncbiTaxId"] for pid in joined}
    taxonomy, fetch_log = verify_taxonomy(taxids, args.taxonomy_cache_dir, offline=args.offline)

    rows: list[dict] = []
    sequences: list[tuple[str, str]] = []
    for pid in sorted(joined):
        entry = joined[pid]
        rec, doc = entry["record"], entry["doc"]
        tax = taxonomy[doc["taxonomy"]["ncbiTaxId"]]
        if tax["superkingdom"] != "Bacteria":
            rejected.append({
                "bgc_accession": doc["accession"], "gene": ";".join(sorted(entry["genes"])),
                "reason": "non_bacterial_taxonomy",
                "details": f"superkingdom={tax['superkingdom']};lineage={tax['lineage']}",
            })
            continue
        seq = rec.sequence
        rows.append({
            "ref_protein_id": pid,
            "label": "bacterial_modular_PKS",
            "source_type": "mibig",
            "bgc_accession": doc["accession"],
            "bgc_version": str(doc.get("version", "")),
            "organism": doc["taxonomy"]["name"],
            "ncbi_taxid": doc["taxonomy"]["ncbiTaxId"],
            "taxonomy_superkingdom": tax["superkingdom"],
            "taxonomy_source": f"{tax['source_url']} (fetched {tax['fetched_utc']})",
            "source_protein_accession": rec.protein_acc,
            "source_gene_id": rec.gene_id,
            "ks_module_names": ";".join(sorted(set(entry["modules"]))),
            "mibig_status": doc.get("status", ""),
            "mibig_quality": doc.get("quality", ""),
            "length_aa": len(seq),
            "sequence_sha256": sha256_text(seq),
            "source_file": str(args.mibig_fasta),
            "source_sha256": det.sha256_file(args.mibig_fasta),
            "evidence_notes": f"exact join genes={','.join(sorted(entry['genes']))}; span={rec.span}; strand={rec.strand}",
        })
        sequences.append((pid, seq))

    anchors = load_seed_anchors(args.pkzilla_faa, args.pufa_faa, args.seeds_manifest)
    for anchor in anchors:
        seq = anchor.pop("_sequence")
        rows.append(anchor)
        sequences.append((anchor["ref_protein_id"], seq))

    args.outdir.mkdir(parents=True, exist_ok=True)
    write_fasta(args.outdir / "ks_reference_proteins.faa", sequences)
    write_tsv(args.outdir / "ks_reference_manifest.tsv", MANIFEST_FIELDS, rows)
    write_tsv(args.outdir / "rejected_mappings.tsv",
              ["bgc_accession", "gene", "reason", "details"], rejected)
    write_tsv(args.outdir / "candidate_bgcs.tsv",
              ["bgc_accession", "bgc_version", "organism", "ncbi_taxid", "mibig_status",
               "mibig_quality", "n_active_ks_modules", "n_ks_genes", "n_exact_joins"],
              candidate_rows)
    write_json(args.outdir / "taxonomy_fetch_log.json", {"fetches": fetch_log})
    label_counts = Counter(r["label"] for r in rows)
    write_json(args.outdir / "prepare_metadata.json", {
        "format": "hapto_ks_reference_curation_v1",
        "reference_set_version": REFERENCE_SET_VERSION,
        "script": "workflow/scripts/prepare_ks_references.py",
        "versions": {"python": platform.python_version(), "biopython": Bio.__version__},
        "selection_rule": (
            "active + class=PKS + subclass=Type I + active pks-modular module with ks_domain; "
            "quality recorded per record (user-approved deviation 2026-11-27: local MIBiG 4.0 "
            "has zero active+high records; see ledger R-0156/R-0157)"
            if not args.require_high_quality else
            "active + high quality + class=PKS + subclass=Type I + active pks-modular ks_domain"
        ),
        "inputs": {
            "mibig_fasta": det.file_metadata(args.mibig_fasta),
            "mibig_json_dir": str(args.mibig_json_dir),
            "mibig_json_count": len(docs),
            "pkzilla_faa": det.file_metadata(args.pkzilla_faa),
            "pufa_faa": det.file_metadata(args.pufa_faa),
            "seeds_manifest": det.file_metadata(args.seeds_manifest),
        },
        "summary": {
            "candidate_bgcs": len(candidates),
            "bgcs_with_exact_join": len({r["bgc_accession"] for r in rows if r["source_type"] == "mibig"}),
            "reference_proteins": len(rows),
            "label_counts": dict(sorted(label_counts.items())),
            "rejected_mappings": len(rejected),
            "distinct_taxids_verified": len(taxonomy),
        },
        "outputs": {
            "ks_reference_proteins_faa": det.file_metadata(args.outdir / "ks_reference_proteins.faa"),
            "ks_reference_manifest_tsv": det.file_metadata(args.outdir / "ks_reference_manifest.tsv"),
        },
    })
    print(
        f"KS reference curation PASS: candidates={len(candidates)} proteins={len(rows)} "
        f"labels={dict(sorted(label_counts.items()))} rejected={len(rejected)} outdir={args.outdir}"
    )
    return 0


# ---------------------------------------------------------------------------
# P4.2 extract
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class KsCall:
    call_id: str
    protein_id: str
    accession: str
    model_name: str
    aa_start: int
    aa_end: int
    env_start: int
    env_end: int
    i_evalue: float
    c_evalue: float
    dom_bitscore: float
    ga_seq_threshold: float
    ga_dom_threshold: float
    threshold_mode: str = "gathering"


@dataclass
class KsUnit:
    unit_id: str
    protein_id: str
    aa_start: int
    aa_end: int
    calls: list[KsCall] = field(default_factory=list)

    @property
    def models(self) -> str:
        return "+".join(sorted({c.accession for c in self.calls}))

    def sequence(self, protein_seq: str) -> str:
        if not (0 <= self.aa_start < self.aa_end <= len(protein_seq)):
            raise ValueError(
                f"Unit {self.unit_id} bounds [{self.aa_start},{self.aa_end}) exceed protein length {len(protein_seq)}"
            )
        return protein_seq[self.aa_start:self.aa_end]


def make_unit_id(protein_id: str, aa_start: int, aa_end: int, accessions: Iterable[str]) -> str:
    return f"{protein_id}:{aa_start}-{aa_end}:{'+'.join(sorted(set(accessions)))}"


def group_ks_calls(calls: Iterable[KsCall]) -> list[KsUnit]:
    """Group calls whose envelope intervals overlap into one KS unit per protein.

    Overlapping N-/C-terminal KS model calls describe one KS domain; genuinely
    separated KS domains (non-overlapping envelopes) are never merged.
    """
    units: list[KsUnit] = []
    by_protein: dict[str, list[KsCall]] = defaultdict(list)
    for call in calls:
        if call.aa_start < 0 or call.aa_end <= call.aa_start:
            raise ValueError(f"Invalid call interval for {call.call_id}")
        by_protein[call.protein_id].append(call)
    for protein_id in sorted(by_protein):
        ordered = sorted(by_protein[protein_id], key=lambda c: (c.env_start, c.env_end, c.accession))
        current: list[KsCall] = []
        max_env_end = -1
        for call in ordered:
            if current and call.env_start >= max_env_end:
                units.append(_finalize_unit(protein_id, current))
                current = []
                max_env_end = -1
            current.append(call)
            max_env_end = max(max_env_end, call.env_end)
        if current:
            units.append(_finalize_unit(protein_id, current))
    return units


def _finalize_unit(protein_id: str, calls: list[KsCall]) -> KsUnit:
    start = min(c.aa_start for c in calls)
    end = max(c.aa_end for c in calls)
    unit_id = make_unit_id(protein_id, start, end, (c.accession for c in calls))
    return KsUnit(unit_id=unit_id, protein_id=protein_id, aa_start=start, aa_end=end, calls=list(calls))


def load_ks_hmms(hmm_path: Path, pfam_list: Path):
    table = det.load_pfam_table(pfam_list)
    hmms, ga_cutoffs = det.load_hmms(hmm_path, table)
    ks_hmms = [h for h in hmms if det.as_str(h.accession) in det.KS_ACCESSIONS]
    found = {det.as_str(h.accession) for h in ks_hmms}
    if found != set(det.KS_ACCESSIONS):
        raise ValueError(f"Missing KS models in {hmm_path}: {sorted(set(det.KS_ACCESSIONS) - found)}")
    return ks_hmms, {acc: ga_cutoffs[acc] for acc in det.KS_ACCESSIONS}, table


def scan_proteins_to_calls(
    proteins: dict[str, str], ks_hmms, ga_cutoffs: dict[str, tuple[float, float]], *, cpus: int
) -> list[KsCall]:
    alphabet = pyhmmer.easel.Alphabet.amino()
    seqs = [
        pyhmmer.easel.TextSequence(name=pid, sequence=seq).digitize(alphabet)
        for pid, seq in proteins.items()
    ]
    calls: list[KsCall] = []
    for top_hits in pyhmmer.hmmscan(seqs, ks_hmms, bit_cutoffs="gathering", cpus=cpus):
        pid = det.as_str(top_hits.query.name)
        for hit in top_hits:
            if not hit.included:
                continue
            acc = det.as_str(hit.accession)
            ga_seq, ga_dom = ga_cutoffs[acc]
            for dom in hit.domains.included:
                aln = dom.alignment
                aa_start, aa_end = int(aln.target_from) - 1, int(aln.target_to)
                calls.append(KsCall(
                    call_id=f"{pid}:{acc}:{aa_start}-{aa_end}",
                    protein_id=pid, accession=acc, model_name=det.as_str(hit.name),
                    aa_start=aa_start, aa_end=aa_end,
                    env_start=int(dom.env_from) - 1, env_end=int(dom.env_to),
                    i_evalue=float(dom.i_evalue), c_evalue=float(dom.c_evalue),
                    dom_bitscore=float(dom.score),
                    ga_seq_threshold=ga_seq, ga_dom_threshold=ga_dom,
                ))
    calls.sort(key=lambda c: (c.protein_id, c.aa_start, c.aa_end, c.accession))
    return calls


def call_to_row(call: KsCall) -> dict:
    row = asdict(call)
    row["i_evalue"] = f"{call.i_evalue:.3e}"
    row["c_evalue"] = f"{call.c_evalue:.3e}"
    row["dom_bitscore"] = f"{call.dom_bitscore:.2f}"
    row["ga_seq_threshold"] = f"{call.ga_seq_threshold:.2f}"
    row["ga_dom_threshold"] = f"{call.ga_dom_threshold:.2f}"
    return row


def emit_units(
    outdir: Path, units: list[KsUnit], proteins: dict[str, str], *, unit_fields: list[str],
    extra_rows: Optional[dict[str, dict]] = None,
) -> dict[str, Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    unit_rows: list[dict] = []
    fasta_records: list[tuple[str, str]] = []
    evidence: dict[str, dict] = {}
    for unit in units:
        seq = unit.sequence(proteins[unit.protein_id])
        row = {
            "unit_id": unit.unit_id, "protein_id": unit.protein_id,
            "aa_start": unit.aa_start, "aa_end": unit.aa_end, "length_aa": len(seq),
            "models": unit.models, "n_calls": len(unit.calls),
            "member_call_ids": ";".join(c.call_id for c in unit.calls),
            "sequence_sha256": sha256_text(seq),
        }
        if extra_rows is not None:
            row.update(extra_rows[unit.unit_id])
        unit_rows.append(row)
        fasta_records.append((unit.unit_id, seq))
        evidence[unit.unit_id] = {
            "protein_id": unit.protein_id,
            "aa_start": unit.aa_start, "aa_end": unit.aa_end,
            "calls": [asdict(c) for c in unit.calls],
        }
    units_tsv = outdir / "ks_units.tsv"
    units_faa = outdir / "ks_units.faa"
    write_tsv(units_tsv, unit_fields, unit_rows)
    write_fasta(units_faa, fasta_records)
    write_json(outdir / "evidence_map.json", {"format": "hapto_ks_evidence_map_v1", "units": evidence})
    return {"units_tsv": units_tsv, "units_faa": units_faa}


def crosscheck_truth_beds(units: list[KsUnit], truth_dir: Path, protein_ids: Iterable[str]) -> list[dict]:
    rows: list[dict] = []
    for pid in protein_ids:
        bed_path = truth_dir / f"{pid}_PKS_domains.bed"
        if not bed_path.exists():
            continue
        truth_ks: list[tuple[int, int]] = []
        for line in bed_path.read_text(encoding="utf-8").splitlines():
            cols = line.split("\t")
            s, e, label = int(cols[1]), int(cols[2]), cols[3]
            if s == e:
                continue
            if label.startswith("KS"):
                truth_ks.append((s, e))
        pid_units = [u for u in units if u.protein_id == pid]
        recalled = sum(
            1 for ts, te in truth_ks
            if any(u.aa_start < te and ts < u.aa_end for u in pid_units)
        )
        rows.append({
            "protein_id": pid,
            "coordinate_space": "protein_relative_aa",
            "truth_ks_domains": len(truth_ks),
            "truth_ks_recalled": recalled,
            "extracted_ks_units": len(pid_units),
            "truth_ks_recall": round(recalled / len(truth_ks), 6) if truth_ks else "",
        })
    return rows


def cmd_extract(args: argparse.Namespace) -> int:
    proteins = {r.id: str(r.seq) for r in SeqIO.parse(str(args.proteins), "fasta")}
    if not proteins:
        raise ValueError(f"No proteins in {args.proteins}")
    ks_hmms, ga_cutoffs, _ = load_ks_hmms(args.hmm, args.pfam_list)
    calls = scan_proteins_to_calls(proteins, ks_hmms, ga_cutoffs, cpus=args.cpus)
    units = group_ks_calls(calls)
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.outdir / "ks_raw_calls.tsv", RAW_CALL_FIELDS, (call_to_row(c) for c in calls))
    paths = emit_units(args.outdir, units, proteins, unit_fields=UNIT_FIELDS)
    truth_rows: list[dict] = []
    if args.truth_bed_dir is not None:
        truth_rows = crosscheck_truth_beds(units, args.truth_bed_dir, sorted(proteins))
        write_tsv(args.outdir / "truth_ks_crosscheck.tsv",
                  ["protein_id", "coordinate_space", "truth_ks_domains", "truth_ks_recalled",
                   "extracted_ks_units", "truth_ks_recall"], truth_rows)
    write_json(args.outdir / "extraction_metadata.json", {
        "format": "hapto_ks_extraction_v1",
        "script": "workflow/scripts/prepare_ks_references.py",
        "versions": {"python": platform.python_version(), "pyhmmer": pyhmmer.__version__,
                     "biopython": Bio.__version__},
        "parameters": {"ks_accessions": sorted(det.KS_ACCESSIONS), "threshold_mode": "gathering",
                       "grouping_rule": "connected components of strict envelope overlap per protein",
                       "cpus": args.cpus},
        "inputs": {"proteins": det.file_metadata(args.proteins), "hmm": det.file_metadata(args.hmm),
                   "pfam_list": det.file_metadata(args.pfam_list)},
        "summary": {"proteins": len(proteins), "raw_ks_calls": len(calls), "ks_units": len(units),
                    "proteins_with_ks": len({u.protein_id for u in units}),
                    "truth_crosscheck": truth_rows},
        "outputs": {k: det.file_metadata(v) for k, v in paths.items()},
    })
    print(f"KS extraction PASS: proteins={len(proteins)} raw_calls={len(calls)} units={len(units)} outdir={args.outdir}")
    return 0


def cmd_extract_track_a(args: argparse.Namespace) -> int:
    hits = det.read_domains_tsv(args.domains_tsv)
    ks_hits = [h for h in hits if h.accession in det.KS_ACCESSIONS]
    orf_map: dict[str, det.OrfRecord] = {}
    needed = {h.orf_id for h in ks_hits}
    orf_iter, _ = det.iter_fasta_orfs(args.fasta, min_orf_aa=args.min_orf_aa)
    for orf in orf_iter:
        if orf.orf_id in needed:
            orf_map[orf.orf_id] = orf
    missing = needed - set(orf_map)
    if missing:
        raise ValueError(f"{len(missing)} ORFs from domains.tsv not reproduced from FASTA: {sorted(missing)[:5]}")
    calls: list[KsCall] = []
    proteins: dict[str, str] = {}
    orf_by_id: dict[str, det.OrfRecord] = {}
    for h in ks_hits:
        orf = orf_map[h.orf_id]
        if (orf.g_start, orf.g_end, orf.len_aa) != (h.orf_g_start, h.orf_g_end, h.orf_len_aa):
            raise ValueError(f"ORF coordinate mismatch for {h.orf_id}")
        if not (0 <= h.aa_start < h.aa_end <= orf.len_aa):
            raise ValueError(f"AA bounds exceed ORF for {h.orf_id}: [{h.aa_start},{h.aa_end})")
        proteins[orf.orf_id] = orf.aa_seq
        orf_by_id[orf.orf_id] = orf
        calls.append(KsCall(
            call_id=f"{h.orf_id}:{h.accession}:{h.aa_start}-{h.aa_end}",
            protein_id=h.orf_id, accession=h.accession, model_name=h.model_name,
            aa_start=h.aa_start, aa_end=h.aa_end, env_start=h.env_start, env_end=h.env_end,
            i_evalue=h.i_evalue, c_evalue=h.c_evalue, dom_bitscore=h.dom_bitscore,
            ga_seq_threshold=h.ga_seq_threshold, ga_dom_threshold=h.ga_dom_threshold,
            threshold_mode=h.threshold_mode,
        ))
    units = group_ks_calls(calls)
    extra: dict[str, dict] = {}
    for unit in units:
        orf = orf_by_id[unit.protein_id]
        g_start, g_end = det.aa_interval_to_genomic(orf.g_start, orf.g_end, orf.strand, unit.aa_start, unit.aa_end)
        extra[unit.unit_id] = {
            "orf_id": orf.orf_id, "contig": orf.contig, "strand": orf.strand,
            "frame": orf.frame, "g_start": g_start, "g_end": g_end,
        }
    args.outdir.mkdir(parents=True, exist_ok=True)
    write_tsv(args.outdir / "ks_raw_calls.tsv", RAW_CALL_FIELDS, (call_to_row(c) for c in calls))
    paths = emit_units(args.outdir, units, proteins, unit_fields=QUERY_UNIT_FIELDS, extra_rows=extra)
    write_json(args.outdir / "extraction_metadata.json", {
        "format": "hapto_ks_query_extraction_v1",
        "script": "workflow/scripts/prepare_ks_references.py",
        "parameters": {"min_orf_aa": args.min_orf_aa, "source": "frozen Track A domains.tsv KS rows",
                       "grouping_rule": "connected components of strict envelope overlap per ORF"},
        "inputs": {"domains_tsv": det.file_metadata(args.domains_tsv),
                   "fasta": det.file_metadata(args.fasta)},
        "summary": {"ks_rows": len(ks_hits), "ks_units": len(units), "orfs": len(proteins)},
        "outputs": {k: det.file_metadata(v) for k, v in paths.items()},
    })
    print(f"Track A KS query extraction PASS: ks_rows={len(ks_hits)} units={len(units)} outdir={args.outdir}")
    return 0


# ---------------------------------------------------------------------------
# dedup
# ---------------------------------------------------------------------------

def exact_dedup(unit_rows: list[dict]) -> tuple[list[str], list[dict]]:
    by_sha: dict[str, list[str]] = defaultdict(list)
    for row in unit_rows:
        by_sha[row["sequence_sha256"]].append(row["unit_id"])
    representatives: list[str] = []
    aliases: list[dict] = []
    for sha in sorted(by_sha):
        ids = sorted(by_sha[sha])
        rep = ids[0]
        representatives.append(rep)
        for alias in ids[1:]:
            aliases.append({"alias_unit_id": alias, "representative_unit_id": rep,
                            "kind": "exact", "sequence_sha256": sha})
    return sorted(representatives), aliases


def run_mmseqs_cluster(
    reps_faa: Path, outdir: Path, *, min_seq_id: float, coverage: float, threads: int,
    tmpdir: Optional[Path] = None,
) -> tuple[list[tuple[str, str]], str]:
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = outdir / "ni"
    # mmseqs needs symlinks in its tmp folder; CIFS results mounts reject them,
    # so the workflow points --tmpdir at workspace-local ext4 (tmp/mmseqs_tmp).
    tmpdir = tmpdir if tmpdir is not None else outdir / "mmseqs_tmp"
    tmpdir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env.get("PATH", "")
    # easy-cluster needs symlinks, which this environment (sandbox + CIFS results)
    # does not support; run the identical criteria via createdb/cluster/createtsv.
    # .absolute() keeps workspace paths (.resolve() would escape to /mnt/share).
    seqdb = (outdir / "seqdb").absolute()
    cludb = (outdir / "cludb").absolute()
    prefdb = (outdir / "prefdb").absolute()
    alndb = (outdir / "alndb").absolute()
    cluster_tsv = Path(str(prefix.absolute()) + "_cluster.tsv")
    # mmseqs v20 routes `cluster` to align2clust, which rejects --cluster-mode 1;
    # call the classic prefilter/align/clust modules with identical criteria.
    cmds = [
        ["mmseqs", "createdb", str(reps_faa.absolute()), str(seqdb)],
        ["mmseqs", "prefilter", str(seqdb), str(seqdb), str(prefdb),
         "-c", str(coverage), "--cov-mode", "0", "--threads", str(threads)],
        ["mmseqs", "align", str(seqdb), str(seqdb), str(prefdb), str(alndb),
         "--min-seq-id", str(min_seq_id), "-c", str(coverage),
         "--cov-mode", "0", "--threads", str(threads)],
        ["mmseqs", "clust", str(seqdb), str(alndb), str(cludb),
         "--cluster-mode", "1", "--threads", str(threads)],
        ["mmseqs", "createtsv", str(seqdb), str(seqdb), str(cludb),
         str(cluster_tsv), "--threads", str(threads)],
    ]
    stdout_parts: list[str] = []
    stderr_parts: list[str] = []
    failed: Optional[int] = None
    for cmd in cmds:
        proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
        stdout_parts.append(f"$ {' '.join(cmd)}\n{proc.stdout}")
        stderr_parts.append(f"$ {' '.join(cmd)}\n{proc.stderr}")
        if proc.returncode != 0:
            failed = proc.returncode
            break
    (outdir / "mmseqs_stdout.log").write_text("\n".join(stdout_parts), encoding="utf-8")
    (outdir / "mmseqs_stderr.log").write_text("\n".join(stderr_parts), encoding="utf-8")
    if failed is not None:
        raise RuntimeError(f"mmseqs clustering failed ({failed}); see {outdir}/mmseqs_stderr.log")
    version_proc = subprocess.run(["mmseqs", "version"], capture_output=True, text=True, env=env)
    version = (version_proc.stdout or version_proc.stderr).strip().splitlines()[0] if (version_proc.stdout or version_proc.stderr) else "unknown"
    pairs: list[tuple[str, str]] = []
    with cluster_tsv.open(encoding="utf-8") as handle:
        for line in handle:
            rep, member = line.rstrip("\n").split("\t")
            pairs.append((rep, member))
    return pairs, version


def cmd_dedup(args: argparse.Namespace) -> int:
    unit_rows = read_tsv(args.units_tsv)
    seqs = {r.id: str(r.seq) for r in SeqIO.parse(str(args.units_faa), "fasta")}
    if {r["unit_id"] for r in unit_rows} != set(seqs):
        raise ValueError("units.tsv and units.faa identifiers disagree")
    exact_reps, aliases = exact_dedup(unit_rows)
    args.outdir.mkdir(parents=True, exist_ok=True)
    reps_faa = args.outdir / "exact_representatives.faa"
    write_fasta(reps_faa, ((uid, seqs[uid]) for uid in exact_reps))
    pairs, mmseqs_version = run_mmseqs_cluster(
        reps_faa, args.outdir, min_seq_id=args.min_seq_id, coverage=args.coverage,
        threads=args.threads, tmpdir=args.tmpdir,
    )
    clusters: dict[str, list[str]] = defaultdict(list)
    for rep, member in pairs:
        clusters[rep].append(member)
    ni_aliases: list[dict] = []
    cluster_rows: list[dict] = []
    final_reps: list[str] = []
    for rep in sorted(clusters):
        members = sorted(clusters[rep])
        final_reps.append(rep)
        cluster_rows.append({"cluster_id": rep, "n_members": len(members), "members": ";".join(members)})
        for member in members:
            if member != rep:
                ni_aliases.append({"alias_unit_id": member, "representative_unit_id": rep,
                                   "kind": "near_identity", "sequence_sha256": ""})
    all_aliases = aliases + ni_aliases
    write_tsv(args.outdir / "alias_map.tsv",
              ["alias_unit_id", "representative_unit_id", "kind", "sequence_sha256"], all_aliases)
    write_tsv(args.outdir / "near_identity_clusters.tsv",
              ["cluster_id", "n_members", "members"], cluster_rows)
    write_fasta(args.outdir / "representatives.faa", ((uid, seqs[uid]) for uid in final_reps))
    label_conflicts: list[dict] = []
    if args.manifest is not None:
        labels = {r["ref_protein_id"]: r["label"] for r in read_tsv(args.manifest)}
        unit_label = {r["unit_id"]: labels.get(r["protein_id"], "unknown") for r in unit_rows}
        alias_to_rep = {a["alias_unit_id"]: a["representative_unit_id"] for a in all_aliases}

        def root(uid: str) -> str:
            seen = set()
            while uid in alias_to_rep and uid not in seen:
                seen.add(uid)
                uid = alias_to_rep[uid]
            return uid

        by_root: dict[str, set[str]] = defaultdict(set)
        for uid, label in unit_label.items():
            by_root[root(uid)].add(label)
        label_conflicts = [
            {"representative_unit_id": rep, "labels": ";".join(sorted(ls))}
            for rep, ls in sorted(by_root.items()) if len(ls) > 1
        ]
    write_json(args.outdir / "dedup_metadata.json", {
        "format": "hapto_ks_dedup_v1",
        "parameters": {"exact": "sha256 of unit amino-acid sequence",
                       "mmseqs_min_seq_id": args.min_seq_id, "mmseqs_coverage": args.coverage,
                       "mmseqs_cov_mode": 0, "mmseqs_cluster_mode": 1, "threads": args.threads},
        "versions": {"mmseqs": mmseqs_version},
        "inputs": {"units_tsv": det.file_metadata(args.units_tsv),
                   "units_faa": det.file_metadata(args.units_faa)},
        "summary": {"units": len(unit_rows), "exact_representatives": len(exact_reps),
                    "exact_aliases": len(aliases), "near_identity_clusters": len(cluster_rows),
                    "near_identity_aliases": len(ni_aliases),
                    "final_representatives": len(final_reps),
                    "cross_label_clusters": label_conflicts},
    })
    print(
        f"KS dedup PASS: units={len(unit_rows)} exact_reps={len(exact_reps)} "
        f"ni_clusters={len(cluster_rows)} final_reps={len(final_reps)} "
        f"cross_label_conflicts={len(label_conflicts)} outdir={args.outdir}"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    cur = sub.add_parser("curate", help="Curate traceable KS reference proteins.")
    cur.add_argument("--mibig-json-dir", type=Path, required=True)
    cur.add_argument("--mibig-fasta", type=Path, required=True)
    cur.add_argument("--seeds-manifest", type=Path, required=True)
    cur.add_argument("--pkzilla-faa", type=Path, required=True)
    cur.add_argument("--pufa-faa", type=Path, required=True)
    cur.add_argument("--taxonomy-cache-dir", type=Path, required=True)
    cur.add_argument("--outdir", type=Path, required=True)
    cur.add_argument("--offline", action="store_true", help="Use only cached taxonomy responses.")
    cur.add_argument("--require-high-quality", action="store_true",
                     help="Original (unsatisfiable on local MIBiG 4.0) active+high rule.")

    ext = sub.add_parser("extract", help="Extract KS units from full-length proteins.")
    ext.add_argument("--proteins", type=Path, required=True)
    ext.add_argument("--hmm", type=Path, required=True)
    ext.add_argument("--pfam-list", type=Path, required=True)
    ext.add_argument("--outdir", type=Path, required=True)
    ext.add_argument("--truth-bed-dir", type=Path, default=None)
    ext.add_argument("--cpus", type=int, default=4)

    qext = sub.add_parser("extract-track-a", help="Extract query KS units from frozen Track A output.")
    qext.add_argument("--domains-tsv", type=Path, required=True)
    qext.add_argument("--fasta", type=Path, required=True)
    qext.add_argument("--outdir", type=Path, required=True)
    qext.add_argument("--min-orf-aa", type=int, default=150)

    dd = sub.add_parser("dedup", help="Exact and near-identity deduplication of KS units.")
    dd.add_argument("--units-tsv", type=Path, required=True)
    dd.add_argument("--units-faa", type=Path, required=True)
    dd.add_argument("--manifest", type=Path, default=None)
    dd.add_argument("--outdir", type=Path, required=True)
    dd.add_argument("--min-seq-id", type=float, default=0.95)
    dd.add_argument("--coverage", type=float, default=0.9)
    dd.add_argument("--threads", type=int, default=8)
    dd.add_argument("--tmpdir", type=Path, default=None,
                    help="mmseqs tmp folder; must support symlinks (default: outdir/mmseqs_tmp)")
    return parser


def main() -> int:
    args = build_parser().parse_args()
    handlers = {"curate": cmd_curate, "extract": cmd_extract,
                "extract-track-a": cmd_extract_track_a, "dedup": cmd_dedup}
    return handlers[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())