"""Orphanet Product 6 gene–disease associations from a pinned source snapshot."""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET

from src.constants import DataSourceName
from src.interfaces.input_adapter import InputAdapter
from src.models.disease import Disease, DiseaseAssociationDetail, GeneDiseaseEdge
from src.models.gene import Gene


MEMBER = "orphanet_gene_associations.xml"
ENSEMBL_GENE = re.compile(r"ENSG\d{11}\Z")


class OrphanetGeneDiseaseAdapter(InputAdapter):
    """Keep each Product 6 assertion while resolvers identify its endpoints."""

    def __init__(self, data_source):
        self.path = data_source.file(MEMBER)
        self.version_info = data_source.version_info()

    def get_datasource_name(self):
        return DataSourceName.Orphanet

    def get_version(self):
        return self.version_info

    def get_all(self):
        root = ET.parse(self.path).getroot()
        if root.tag != "JDBOR":
            raise ValueError(f"{self.path} is not an Orphanet Product 6 XML document")
        disorder_list = root.find("DisorderList")
        if disorder_list is None:
            raise ValueError(f"{self.path} has no DisorderList")

        seen_disorders = set()
        edges = {}
        row_number = 0
        for disorder in disorder_list.findall("Disorder"):
            code = (disorder.findtext("OrphaCode") or "").strip()
            name = (disorder.findtext("Name") or "").strip()
            if not code.isdigit() or not name:
                raise ValueError(f"{self.path} has a disorder without OrphaCode/name")
            disease_id = f"Orphanet:{code}"
            if disease_id in seen_disorders:
                raise ValueError(f"{self.path} repeats disorder {disease_id}")
            seen_disorders.add(disease_id)
            disorder_type = (disorder.findtext("DisorderType/Name") or "").strip() or None
            disorder_record_id = disorder.get("id")
            associations = disorder.findall("DisorderGeneAssociationList/DisorderGeneAssociation")
            if not associations:
                continue
            for association in associations:
                row_number += 1
                gene = association.find("Gene")
                if gene is None:
                    raise ValueError(f"{self.path} association {row_number} has no Gene")
                symbol = (gene.findtext("Symbol") or "").strip()
                gene_name = (gene.findtext("Name") or "").strip() or None
                association_type = (
                    association.findtext("DisorderGeneAssociationType/Name") or ""
                ).strip()
                association_type_element = association.find("DisorderGeneAssociationType")
                if not symbol or not association_type:
                    raise ValueError(f"{self.path} association {row_number} lacks symbol/type")

                references = []
                ensembl_ids = []
                for ref in gene.findall("ExternalReferenceList/ExternalReference"):
                    ref_source = (ref.findtext("Source") or "").strip()
                    ref_id = (ref.findtext("Reference") or "").strip()
                    if not ref_source or not ref_id:
                        raise ValueError(f"{self.path} association {row_number} has an empty gene reference")
                    references.append({
                        "source": ref_source, "id": ref_id,
                        "record_id": ref.get("id") or "",
                    })
                    if ref_source == "Ensembl":
                        if not ENSEMBL_GENE.fullmatch(ref_id):
                            raise ValueError(
                                f"{self.path} association {row_number} has invalid Ensembl gene ID {ref_id!r}"
                            )
                        ensembl_ids.append(ref_id)
                if len(set(ensembl_ids)) > 1:
                    raise ValueError(f"{self.path} association {row_number} has multiple Ensembl gene IDs")
                gene_id = f"ENSEMBL:{ensembl_ids[0]}" if ensembl_ids else f"Symbol:{symbol}"
                pair = (gene_id, disease_id)
                if pair not in edges:
                    edges[pair] = GeneDiseaseEdge(
                        start_node=Gene(id=gene_id),
                        end_node=Disease(id=disease_id),
                    )
                edges[pair].details.append(DiseaseAssociationDetail(
                    source="Orphanet",
                    source_object_id=disease_id,
                    source_subject_id=gene_id,
                    subject_type="gene",
                    predicate="biolink:gene_associated_with_condition",
                    evidence_type="orphanet_product6",
                    evidence_label=association_type,
                    evidence_terms=[association_type],
                    publications_raw=(association.findtext("SourceOfValidation") or "").strip() or None,
                    source_gene_symbol=symbol,
                    source_gene_name=gene_name,
                    source_disorder_type=disorder_type,
                    source_disease_name=name,
                    source_gene_references=references,
                    source_row_number=row_number,
                    source_disorder_record_id=disorder_record_id,
                    source_gene_record_id=gene.get("id"),
                    source_association_type_id=(
                        association_type_element.get("id") if association_type_element is not None else None
                    ),
                ))

        if not row_number:
            raise ValueError(f"{self.path} has no gene–disease associations")
        ordered_edges = list(edges.values())
        for offset in range(0, len(ordered_edges), self.batch_size):
            yield ordered_edges[offset:offset + self.batch_size]
