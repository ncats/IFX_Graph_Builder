"""Source endpoint and row-evidence checks for direct disease associations."""

from __future__ import annotations

from pathlib import Path

from src.input_adapters.orphanet.product6 import OrphanetGeneDiseaseAdapter
from src.models.datasource_version_info import DatasourceVersionInfo


class Source:
    def __init__(self, root: Path):
        self.root = root

    def file(self, member):
        return self.root / member

    def version_info(self):
        return DatasourceVersionInfo(version="test")


def test_orphanet_prefers_source_ensembl_then_symbol_and_keeps_each_row(tmp_path):
    xml = """<JDBOR date="2026-06-23"><DisorderList count="1"><Disorder id="D1">
      <OrphaCode>123</OrphaCode><Name>Source disease name</Name>
      <DisorderType><Name>Clinical subtype</Name></DisorderType>
      <DisorderGeneAssociationList>
        <DisorderGeneAssociation><Gene id="G1"><Symbol>GENE1</Symbol><Name>Gene One</Name>
          <ExternalReferenceList>
            <ExternalReference id="R1"><Source>HGNC</Source><Reference>7</Reference></ExternalReference>
            <ExternalReference><Source>Ensembl</Source><Reference>ENSG00000000001</Reference></ExternalReference>
            <ExternalReference><Source>SwissProt</Source><Reference>P12345</Reference></ExternalReference>
          </ExternalReferenceList></Gene>
          <DisorderGeneAssociationType id="T1"><Name>Candidate gene tested in</Name></DisorderGeneAssociationType>
          <SourceOfValidation>12345[PMID]_67890[PMID]</SourceOfValidation>
        </DisorderGeneAssociation>
        <DisorderGeneAssociation><Gene><Symbol>GENE1</Symbol>
          <ExternalReferenceList><ExternalReference><Source>Ensembl</Source>
            <Reference>ENSG00000000001</Reference></ExternalReference></ExternalReferenceList></Gene>
          <DisorderGeneAssociationType><Name>Role in the phenotype of</Name></DisorderGeneAssociationType>
        </DisorderGeneAssociation>
        <DisorderGeneAssociation><Gene><Symbol>GENE2</Symbol></Gene>
          <DisorderGeneAssociationType><Name>Biomarker tested in</Name></DisorderGeneAssociationType>
        </DisorderGeneAssociation>
      </DisorderGeneAssociationList></Disorder></DisorderList></JDBOR>"""
    (tmp_path / "orphanet_gene_associations.xml").write_text(xml, encoding="utf-8")

    (edges,) = list(OrphanetGeneDiseaseAdapter(Source(tmp_path)).get_all())
    assert len(edges) == 2
    ensembl = next(edge for edge in edges if edge.start_node.id.startswith("ENSEMBL:"))
    symbol = next(edge for edge in edges if edge.start_node.id.startswith("Symbol:"))
    assert symbol.start_node.id == "Symbol:GENE2"
    assert [d.evidence_terms for d in ensembl.details] == [
        ["Candidate gene tested in"], ["Role in the phenotype of"],
    ]
    assert ensembl.details[0].publications_raw == "12345[PMID]_67890[PMID]"
    assert ensembl.details[0].source_disorder_type == "Clinical subtype"
    assert ensembl.details[0].source_disease_name == "Source disease name"
    assert ensembl.details[0].source_disorder_record_id == "D1"
    assert ensembl.details[0].source_gene_record_id == "G1"
    assert ensembl.details[0].source_association_type_id == "T1"
    assert ensembl.details[0].source_gene_references == [
        {"source": "HGNC", "id": "7", "record_id": "R1"},
        {"source": "Ensembl", "id": "ENSG00000000001", "record_id": ""},
        {"source": "SwissProt", "id": "P12345", "record_id": ""},
    ]
    assert [d.source_row_number for d in ensembl.details] == [1, 2]
