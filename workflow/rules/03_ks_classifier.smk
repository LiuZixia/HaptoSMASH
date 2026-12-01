# P4: KS-domain reference classifier and non-destructive Track A sidecar annotation.
# All new derived outputs live under resources/ks_classifier/ and results/ks_classifier/;
# frozen P0-P3 outputs are inputs only. The 12B1 benchmark recheck writes to a NEW directory.

KS_CFG = config["ks_classifier"]
KS_REF_DIR = KS_CFG["reference_dir"]
KS_RES_DIR = KS_CFG["results_dir"]
KS_TARGETS = {(t["track"], t["sample_id"]) for t in KS_CFG["annotation_targets"]}
KS_TRACKS = "|".join(sorted({t for t, _ in KS_TARGETS}))
KS_SAMPLES = "|".join(sorted({s for _, s in KS_TARGETS}))


def _ks_target_fasta(wc):
    if (wc.track, wc.sample_id) not in KS_TARGETS:
        raise ValueError(f"Not a configured KS annotation target: {wc.track}/{wc.sample_id}")
    if wc.track == "track_a_decontam":
        return f"results/decontam/{wc.sample_id}/filtered.fasta"
    return SAMPLE_FASTAS[wc.sample_id]


rule ks_curate_references:
    input:
        mibig_json_dir=config["databases"]["mibig_json_dir"],
        mibig_fasta=config["databases"]["mibig_prot"],
        seeds_manifest="resources/seeds/manifest.tsv",
        pkzilla_faa="resources/seeds/pkzilla_seeds.faa",
        pufa_faa="resources/seeds/pufa_neg_controls.faa",
        script="workflow/scripts/prepare_ks_references.py",
    output:
        proteins=f"{KS_REF_DIR}/ks_reference_proteins.faa",
        manifest=f"{KS_REF_DIR}/ks_reference_manifest.tsv",
        rejected=f"{KS_REF_DIR}/rejected_mappings.tsv",
        candidates=f"{KS_REF_DIR}/candidate_bgcs.tsv",
        taxonomy_log=f"{KS_REF_DIR}/taxonomy_fetch_log.json",
        metadata=f"{KS_REF_DIR}/prepare_metadata.json",
    params:
        outdir=KS_REF_DIR,
        taxonomy_cache=f"{KS_REF_DIR}/taxonomy_cache",
    threads: 2
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} curate \
            --mibig-json-dir {input.mibig_json_dir} \
            --mibig-fasta {input.mibig_fasta} \
            --seeds-manifest {input.seeds_manifest} \
            --pkzilla-faa {input.pkzilla_faa} \
            --pufa-faa {input.pufa_faa} \
            --taxonomy-cache-dir {params.taxonomy_cache} \
            --outdir {params.outdir}
        """


rule ks_extract_references:
    input:
        proteins=rules.ks_curate_references.output.proteins,
        hmm=CUSTOM_HMM,
        manifest=CUSTOM_HMM_MANIFEST,
        pfam_list=PFAM_LIST,
        truth_bed_dir=config["benchmarks"]["pkzilla_domains_dir"],
        script="workflow/scripts/prepare_ks_references.py",
    output:
        calls=f"{KS_RES_DIR}/references/ks_raw_calls.tsv",
        units=f"{KS_RES_DIR}/references/ks_units.tsv",
        units_faa=f"{KS_RES_DIR}/references/ks_units.faa",
        evidence=f"{KS_RES_DIR}/references/evidence_map.json",
        crosscheck=f"{KS_RES_DIR}/references/truth_ks_crosscheck.tsv",
        metadata=f"{KS_RES_DIR}/references/extraction_metadata.json",
    params:
        outdir=f"{KS_RES_DIR}/references",
    threads: config.get("threads", 16)
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} extract \
            --proteins {input.proteins} \
            --hmm {input.hmm} \
            --pfam-list {input.pfam_list} \
            --truth-bed-dir {input.truth_bed_dir} \
            --outdir {params.outdir} \
            --cpus {threads}
        """


rule ks_dedup_references:
    input:
        units=rules.ks_extract_references.output.units,
        units_faa=rules.ks_extract_references.output.units_faa,
        manifest=rules.ks_curate_references.output.manifest,
        script="workflow/scripts/prepare_ks_references.py",
    output:
        alias_map=f"{KS_RES_DIR}/dedup/alias_map.tsv",
        clusters=f"{KS_RES_DIR}/dedup/near_identity_clusters.tsv",
        representatives=f"{KS_RES_DIR}/dedup/representatives.faa",
        exact_representatives=f"{KS_RES_DIR}/dedup/exact_representatives.faa",
        metadata=f"{KS_RES_DIR}/dedup/dedup_metadata.json",
    params:
        outdir=f"{KS_RES_DIR}/dedup",
        min_seq_id=KS_CFG["dedup_min_seq_id"],
        coverage=KS_CFG["dedup_coverage"],
        tmpdir="tmp/mmseqs_tmp",
    threads: 8
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} dedup \
            --units-tsv {input.units} \
            --units-faa {input.units_faa} \
            --manifest {input.manifest} \
            --outdir {params.outdir} \
            --min-seq-id {params.min_seq_id} \
            --coverage {params.coverage} \
            --tmpdir {params.tmpdir} \
            --threads {threads}
        """


rule ks_align_references:
    input:
        representatives=rules.ks_dedup_references.output.representatives,
        script="workflow/scripts/classify_ks_domains.py",
    output:
        alignment=f"{KS_RES_DIR}/alignment/reference_alignment.fasta",
        trimmed_raw=temp(f"{KS_RES_DIR}/alignment/reference_alignment.trimmed.raw.fasta"),
        trimmed=f"{KS_RES_DIR}/alignment/reference_alignment.trimmed.fasta",
    params:
        mafft_mode=KS_CFG["mafft_mode"],
        trimal_mode=KS_CFG["trimal_mode"],
    threads: 8
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        mafft {params.mafft_mode} --thread {threads} {input.representatives} > {output.alignment}
        trimal -in {output.alignment} -out {output.trimmed_raw} {params.trimal_mode}
        python {input.script} reheader \
            --source {output.alignment} --trimmed {output.trimmed_raw} --out {output.trimmed}
        """


rule ks_reference_identity:
    input:
        alignment=rules.ks_align_references.output.trimmed,
        script="workflow/scripts/classify_ks_domains.py",
    output:
        identity=f"{KS_RES_DIR}/validation/ref_identity.npz",
        metadata=f"{KS_RES_DIR}/validation/ref_identity.metadata.json",
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} distances \
            --alignment {input.alignment} \
            --out {output.identity}
        """


rule ks_reference_tree:
    input:
        alignment=rules.ks_align_references.output.trimmed,
    output:
        treefile=f"{KS_RES_DIR}/tree/ref.treefile",
        report=f"{KS_RES_DIR}/tree/ref.iqtree",
        log=f"{KS_RES_DIR}/tree/ref.log",
    params:
        prefix=f"{KS_RES_DIR}/tree/ref",
        model=KS_CFG["tree_model"],
        ufboot=KS_CFG["tree_ufboot"],
        seed=KS_CFG["seed"],
    threads: 8
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        iqtree -s {input.alignment} -m {params.model} -B {params.ufboot} \
            -T {threads} --seed {params.seed} --prefix {params.prefix} -redo
        """


rule ks_freeze_design:
    input:
        units=rules.ks_extract_references.output.units,
        manifest=rules.ks_curate_references.output.manifest,
        alias_map=rules.ks_dedup_references.output.alias_map,
        script="workflow/scripts/benchmark_ks_classifier.py",
    output:
        design=f"{KS_RES_DIR}/validation/design.json",
    params:
        seed=KS_CFG["seed"],
        outer_folds=KS_CFG["outer_folds"],
        inner_folds=KS_CFG["inner_folds"],
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} freeze \
            --units-tsv {input.units} \
            --manifest {input.manifest} \
            --alias-map {input.alias_map} \
            --seed {params.seed} \
            --outer-folds {params.outer_folds} \
            --inner-folds {params.inner_folds} \
            --out {output.design}
        """


rule ks_evaluate:
    input:
        design=rules.ks_freeze_design.output.design,
        units=rules.ks_extract_references.output.units,
        manifest=rules.ks_curate_references.output.manifest,
        alias_map=rules.ks_dedup_references.output.alias_map,
        identity=rules.ks_reference_identity.output.identity,
        script="workflow/scripts/benchmark_ks_classifier.py",
    output:
        summary=f"{KS_RES_DIR}/validation/validation_summary.json",
        calibration=f"{KS_RES_DIR}/validation/calibration.json",
        per_domain=f"{KS_RES_DIR}/validation/per_domain_predictions.tsv",
        per_group=f"{KS_RES_DIR}/validation/per_group_metrics.tsv",
        fold_thresholds=f"{KS_RES_DIR}/validation/fold_thresholds.tsv",
        confusion=f"{KS_RES_DIR}/validation/confusion_matrix.tsv",
    params:
        outdir=f"{KS_RES_DIR}/validation",
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} evaluate \
            --design {input.design} \
            --units-tsv {input.units} \
            --manifest {input.manifest} \
            --alias-map {input.alias_map} \
            --identity {input.identity} \
            --outdir {params.outdir}
        """


rule ks_refit_thresholds:
    input:
        design=rules.ks_freeze_design.output.design,
        units=rules.ks_extract_references.output.units,
        manifest=rules.ks_curate_references.output.manifest,
        alias_map=rules.ks_dedup_references.output.alias_map,
        identity=rules.ks_reference_identity.output.identity,
        script="workflow/scripts/benchmark_ks_classifier.py",
    output:
        thresholds=f"{KS_RES_DIR}/validation/final_thresholds.json",
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} refit \
            --design {input.design} \
            --units-tsv {input.units} \
            --manifest {input.manifest} \
            --alias-map {input.alias_map} \
            --identity {input.identity} \
            --out {output.thresholds}
        """


rule ks_tree_evidence:
    input:
        treefile=rules.ks_reference_tree.output.treefile,
        design=rules.ks_freeze_design.output.design,
        units=rules.ks_extract_references.output.units,
        manifest=rules.ks_curate_references.output.manifest,
        identity=rules.ks_reference_identity.output.identity,
        script="workflow/scripts/benchmark_ks_classifier.py",
    output:
        evidence=f"{KS_RES_DIR}/validation/tree_evidence.json",
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} tree-evidence \
            --treefile {input.treefile} \
            --design {input.design} \
            --units-tsv {input.units} \
            --manifest {input.manifest} \
            --identity {input.identity} \
            --out {output.evidence}
        """


rule ks_extract_query_units:
    input:
        domains="results/{track}/{sample_id}/domains.tsv",
        fasta=_ks_target_fasta,
        script="workflow/scripts/prepare_ks_references.py",
    output:
        units=f"{KS_RES_DIR}/query_units/{{track}}/{{sample_id}}/ks_units.tsv",
        units_faa=f"{KS_RES_DIR}/query_units/{{track}}/{{sample_id}}/ks_units.faa",
        calls=f"{KS_RES_DIR}/query_units/{{track}}/{{sample_id}}/ks_raw_calls.tsv",
        evidence=f"{KS_RES_DIR}/query_units/{{track}}/{{sample_id}}/evidence_map.json",
        metadata=f"{KS_RES_DIR}/query_units/{{track}}/{{sample_id}}/extraction_metadata.json",
    wildcard_constraints:
        track=KS_TRACKS,
        sample_id=KS_SAMPLES,
    params:
        outdir=lambda wc: f"{KS_RES_DIR}/query_units/{wc.track}/{wc.sample_id}",
        min_orf_aa=150,
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} extract-track-a \
            --domains-tsv {input.domains} \
            --fasta {input.fasta} \
            --outdir {params.outdir} \
            --min-orf-aa {params.min_orf_aa}
        """


rule ks_align_combined:
    input:
        representatives=rules.ks_dedup_references.output.representatives,
        query_faa=f"{KS_RES_DIR}/query_units/{{track}}/{{sample_id}}/ks_units.faa",
        script="workflow/scripts/classify_ks_domains.py",
    output:
        combined=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/combined.faa",
        aln=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/combined.aln.fasta",
        trimmed_raw=temp(f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/combined.trimmed.raw.fasta"),
        trimmed=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/combined.trimmed.fasta",
    wildcard_constraints:
        track=KS_TRACKS,
        sample_id=KS_SAMPLES,
    params:
        mafft_mode=KS_CFG["mafft_mode"],
        trimal_mode=KS_CFG["trimal_mode"],
    threads: 8
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        cat {input.representatives} {input.query_faa} > {output.combined}
        mafft {params.mafft_mode} --thread {threads} {output.combined} > {output.aln}
        trimal -in {output.aln} -out {output.trimmed_raw} {params.trimal_mode}
        python {input.script} reheader \
            --source {output.aln} --trimmed {output.trimmed_raw} --out {output.trimmed}
        """


rule ks_combined_identity:
    input:
        alignment=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/combined.trimmed.fasta",
        script="workflow/scripts/classify_ks_domains.py",
    output:
        identity=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/combined_identity.npz",
        metadata=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/combined_identity.metadata.json",
    wildcard_constraints:
        track=KS_TRACKS,
        sample_id=KS_SAMPLES,
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} distances \
            --alignment {input.alignment} \
            --out {output.identity}
        """


rule ks_classify_query_units:
    input:
        units=f"{KS_RES_DIR}/query_units/{{track}}/{{sample_id}}/ks_units.tsv",
        reference_units=rules.ks_extract_references.output.units,
        manifest=rules.ks_curate_references.output.manifest,
        identity=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/combined_identity.npz",
        thresholds=rules.ks_refit_thresholds.output.thresholds,
        calibration=rules.ks_evaluate.output.calibration,
        tree_evidence=rules.ks_tree_evidence.output.evidence,
        script="workflow/scripts/classify_ks_domains.py",
    output:
        classes=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/query_ks_classes.tsv",
    wildcard_constraints:
        track=KS_TRACKS,
        sample_id=KS_SAMPLES,
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} classify \
            --units-tsv {input.units} \
            --reference-units-tsv {input.reference_units} \
            --manifest {input.manifest} \
            --identity {input.identity} \
            --thresholds {input.thresholds} \
            --calibration {input.calibration} \
            --tree-evidence {input.tree_evidence} \
            --out {output.classes}
        """


rule ks_annotate_track_a:
    input:
        query_units=f"{KS_RES_DIR}/query_units/{{track}}/{{sample_id}}/ks_units.tsv",
        classes=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/query_ks_classes.tsv",
        hotspots="results/{track}/{sample_id}/hotspots.tsv",
        script="workflow/scripts/classify_ks_domains.py",
    output:
        domain_classes=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/ks_domain_classes.tsv",
        hotspot_summary=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/hotspot_ks_summary.tsv",
        metadata=f"{KS_RES_DIR}/annotation/{{track}}/{{sample_id}}/annotation_metadata.json",
    wildcard_constraints:
        track=KS_TRACKS,
        sample_id=KS_SAMPLES,
    params:
        outdir=lambda wc: f"{KS_RES_DIR}/annotation/{wc.track}/{wc.sample_id}",
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} annotate \
            --query-units-tsv {input.query_units} \
            --classes-tsv {input.classes} \
            --hotspots-tsv {input.hotspots} \
            --outdir {params.outdir}
        """


rule ks_benchmark_12b1_recheck:
    input:
        hotspots="results/track_a/pparvum_12B1_v1_1/hotspots.tsv",
        truth_bed=config["benchmarks"]["pkzilla_hotspots_bed"],
        truth_tsv="data/benchmarks/pkzilla_truth/zenodo_10309063_hotspot_liftover/2023-12-08_Hotspot_liftover/v1.1_liftover_PKS_hotspots_5000.merge.tsv",
        seeds_manifest="resources/seeds/manifest.tsv",
        pufa_faa="resources/seeds/pufa_neg_controls.faa",
        pkzilla_faa="resources/seeds/pkzilla_seeds.faa",
        pkzilla_domains_dir=config["benchmarks"]["pkzilla_domains_dir"],
        hmm=CUSTOM_HMM,
        pfam_list=PFAM_LIST,
        ehuxleyi_fasta=SAMPLE_FASTAS["ehuxleyi_CCMP1516"],
        script="workflow/scripts/benchmark_gigasynthase.py",
    output:
        summary="results/benchmarks/track_a_12B1_p4recheck/benchmark_summary.json",
        loci="results/benchmarks/track_a_12B1_p4recheck/locus_metrics.tsv",
        merged="results/benchmarks/track_a_12B1_p4recheck/merged_bed_metrics.tsv",
        controls="results/benchmarks/track_a_12B1_p4recheck/control_eval.tsv",
        protein_check="results/benchmarks/track_a_12B1_p4recheck/protein_domain_recall.tsv",
    params:
        outdir="results/benchmarks/track_a_12B1_p4recheck",
    threads: 2
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} evaluate \
            --hotspots-tsv {input.hotspots} \
            --truth-bed {input.truth_bed} \
            --truth-tsv {input.truth_tsv} \
            --seeds-manifest {input.seeds_manifest} \
            --pufa-faa {input.pufa_faa} \
            --pkzilla-faa {input.pkzilla_faa} \
            --pkzilla-domains-dir {input.pkzilla_domains_dir} \
            --hmm {input.hmm} \
            --pfam-list {input.pfam_list} \
            --ehuxleyi-fasta {input.ehuxleyi_fasta} \
            --outdir {params.outdir} \
            --cpus {threads}
        """


rule ks_p4_gate:
    input:
        summary=rules.ks_evaluate.output.summary,
        design=rules.ks_freeze_design.output.design,
        per_domain=rules.ks_evaluate.output.per_domain,
        per_group=rules.ks_evaluate.output.per_group,
        frozen_summary="results/benchmarks/track_a_12B1/benchmark_summary.json",
        frozen_loci="results/benchmarks/track_a_12B1/locus_metrics.tsv",
        recheck_summary=rules.ks_benchmark_12b1_recheck.output.summary,
        recheck_loci=rules.ks_benchmark_12b1_recheck.output.loci,
        annotations=[
            f"{KS_RES_DIR}/annotation/{track}/{sample_id}/hotspot_ks_summary.tsv"
            for track, sample_id in sorted(KS_TARGETS)
        ],
        script="workflow/scripts/benchmark_ks_classifier.py",
    output:
        report=f"{KS_RES_DIR}/p4_gate.json",
    params:
        frozen_dir="results/benchmarks/track_a_12B1",
        recheck_dir="results/benchmarks/track_a_12B1_p4recheck",
    conda:
        "../../envs/core.yaml"
    shell:
        r"""
        python {input.script} gate \
            --validation-summary {input.summary} \
            --design {input.design} \
            --per-domain-predictions {input.per_domain} \
            --per-group-metrics {input.per_group} \
            --frozen-dir {params.frozen_dir} \
            --recheck-dir {params.recheck_dir} \
            --out {output.report}
        """