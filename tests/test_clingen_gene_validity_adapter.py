"""ClinGen row polarity and evidence stay attached to source-ID edges."""

from __future__ import annotations

import csv
from pathlib import Path

from src.input_adapters.clingen.gene_validity import (
    HEADER,
    ClinGenGeneDiseaseAdapter,
)
from src.models.datasource_version_info import DatasourceVersionInfo
from src.output_adapters.sql_converters.tcrd import TCRDOutputConverter


class Source:
    def __init__(self, root: Path):
        self.root = root

    def file(self, member):
        return self.root / member

    def version_info(self):
        return DatasourceVersionInfo(version="test")


def _write_source(path):
    rows = [
        ["GENE1", "HGNC:1", "Disease one", "MONDO:0000001", "AD", "SOP10",
         "Definitive", "https://example.org/report/1", "2024-01-01T00:00:00.000Z", "Panel A"],
        ["GENE1", "HGNC:1", "Disease one", "MONDO:0000001", "AD", "SOP11",
         "Disputed", "https://example.org/report/2", "2025-01-01T00:00:00.000Z", "Panel B"],
        ["GENE2", "HGNC:2", "Disease two", "MONDO:0000002", "AR", "SOP9",
         "No Known Disease Relationship", "https://example.org/report/3",
         "2023-01-01T00:00:00.000Z", "Panel C"],
    ]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["CLINGEN GENE DISEASE VALIDITY CURATIONS"] + [""] * 9)
        writer.writerow(["FILE CREATED: 2026-10-22"] + [""] * 9)
        writer.writerow(["WEBPAGE: https://example.org"] + [""] * 9)
        writer.writerow(["+++++++++++" for _ in HEADER])
        writer.writerow(HEADER)
        writer.writerow(["+++++++++++" for _ in HEADER])
        writer.writerows(rows)


def test_clingen_keeps_curations_and_marks_contrary_rows(tmp_path):
    _write_source(tmp_path / "clingen_gene_validity.csv")
    (edges,) = list(ClinGenGeneDiseaseAdapter(Source(tmp_path)).get_all())

    assert len(edges) == 2
    first = next(edge for edge in edges if edge.start_node.id == "HGNC:1")
    assert first.end_node.id == "MONDO:0000001"
    assert [d.evidence_label for d in first.details] == ["Definitive", "Disputed"]
    assert [d.negated for d in first.details] == [False, True]
    assert [d.source_row_number for d in first.details] == [7, 8]
    assert first.details[0].url == "https://example.org/report/1"
    assert first.details[0].source_moi == "AD"
    assert first.details[0].source_sop == "SOP10"
    assert first.details[0].source_gcep == "Panel A"
    assert first.details[0].source_disease_name == "Disease one"
    second = next(edge for edge in edges if edge.start_node.id == "HGNC:2")
    assert second.details[0].negated is True
    mysql_details = TCRDOutputConverter._iter_disease_details(
        None, {"details": [detail.to_dict() for edge in edges for detail in edge.details]}
    )
    assert [detail["evidence_label"] for detail in mysql_details] == ["Definitive"]
