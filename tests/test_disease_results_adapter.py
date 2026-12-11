"""The DISEASES handoff must not relabel provider evidence or rarity."""

from __future__ import annotations

import csv
import hashlib
from pathlib import Path

from src.input_adapters.disease_harmonizer.results import (
    DiseaseGeneSupportAdapter,
    DiseaseResultsAdapter,
)
from src.models.datasource_version_info import DatasourceVersionInfo


class Release:
    snapshot_id = "ifx_harmonizers:diseases:test"

    def __init__(self, root: Path):
        self.root = root
        self.manifest = {"files": []}
        for name in ("disease_ids.tsv", "app_graph/disease_gene_associations.tsv"):
            path = root / name
            self.manifest["files"].append({
                "path": name,
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            })

    def file(self, name):
        return self.root / name

    def version_info(self):
        return DatasourceVersionInfo(version="test")


def _write(path, row):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), delimiter="\t")
        writer.writeheader()
        writer.writerow(row)


def test_results_keep_derived_fields_separate_from_source_evidence(tmp_path):
    _write(tmp_path / "disease_ids.tsv", {
        "ncats_disease_id": "IFXDisease:ONE", "primary_xref": "MONDO:1",
        "MONDO_xref": "MONDO:1", "GARD_xref": "GARD:1", "non_exact_xrefs": "",
        "harmonized_name": "Selected name", "is_rare": "true", "rare_basis": "GARD:1",
        "definition": "Copied source definition", "harmonized_name_source": "mondo_preferred_label",
        "synonyms": "Alternate A|Alternate B", "orphanet_Synonyms": "Source-only term",
        "overall_quality": "3.2", "confidence_tier": "multi_source_supported",
        "confidence_tier_original": "needs_review", "confidence_tier_triaged": "multi_source_supported",
        "needs_review_auto_cleared": "true", "needs_review_triage_bucket": "auto_clear_umls_proxy",
        "needs_review_triage_action": "set_confidence_tier_multi_source_supported",
        "authority_consensus": "mondo:agree", "primary_conflict_count_after_triage": "0",
        "cardinality_issue_count_after_triage": "0", "nodenorm_concordance": "concordant",
    })
    _write(tmp_path / "app_graph/disease_gene_associations.tsv", {
        "ncats_disease_id": "IFXDisease:ONE", "ncats_gene_id": "IFXGene:ONE",
        "support_tier": "supported", "support_score_raw": "4.0",
        "n_supporting_sources": "2", "n_independent_origins": "2",
        "curated_support_count": "1", "association_ids": "IFXDA:source-row",
        "evidence_origins": "Orphanet|ClinGen",
        "publications": "12345[PMID]", "source_disease_ids": "Orphanet:1",
    })
    release = Release(tmp_path)

    node = list(DiseaseResultsAdapter(release).get_all())[0][0]
    edge = list(DiseaseGeneSupportAdapter(release).get_all())[0][0]

    assert node.name == "Selected name"
    assert node.synonyms == ["Alternate A", "Alternate B"]
    assert node.rare_disease is None
    assert node.disease_harmonizer_payload is None
    assert "definition" not in node.disease_harmonizer_assessment
    assert "rare_basis" not in node.disease_harmonizer_assessment
    assert node.disease_harmonizer_assessment["confidence_tier"] == "multi_source_supported"
    assert edge.details == []
    assert edge.gene_assessments == [{
        "curated_support_count": "1", "gene_id": "IFXGene:ONE",
        "n_independent_origins": "2", "n_supporting_sources": "2",
        "origins": ["Orphanet", "ClinGen"], "score": "4.0", "tier": "supported",
    }]
