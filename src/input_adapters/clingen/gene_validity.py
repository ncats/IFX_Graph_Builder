"""ClinGen gene–disease validity curations from a pinned CSV snapshot."""

from __future__ import annotations

import csv
import re

from src.constants import DataSourceName
from src.interfaces.input_adapter import InputAdapter
from src.models.disease import Disease, DiseaseAssociationDetail, GeneDiseaseEdge
from src.models.gene import Gene


MEMBER = "clingen_gene_validity.csv"
HEADER = [
    "GENE SYMBOL", "GENE ID (HGNC)", "DISEASE LABEL", "DISEASE ID (MONDO)",
    "MOI", "SOP", "CLASSIFICATION", "ONLINE REPORT", "CLASSIFICATION DATE", "GCEP",
]
CLASSIFICATIONS = {
    "Definitive", "Strong", "Moderate", "Limited", "Disputed", "Refuted",
    "No Known Disease Relationship",
}
CONTRARY = {"Disputed", "Refuted", "No Known Disease Relationship"}
HGNC_ID = re.compile(r"HGNC:\d+\Z")
MONDO_ID = re.compile(r"MONDO:\d+\Z")


class ClinGenGeneDiseaseAdapter(InputAdapter):
    """Emit source-ID edges with one detail per ClinGen curation report."""

    def __init__(self, data_source):
        self.path = data_source.file(MEMBER)
        self.version_info = data_source.version_info()

    def get_datasource_name(self):
        return DataSourceName.ClinGen

    def get_version(self):
        return self.version_info

    def get_all(self):
        edges = {}
        seen_reports = set()
        with self.path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.reader(handle)
            try:
                preamble = [next(reader) for _ in range(4)]
                header = next(reader)
                separator = next(reader)
            except StopIteration as exc:
                raise ValueError(f"{self.path} has an incomplete ClinGen header") from exc
            if (
                not preamble[0] or not preamble[1]
                or not preamble[0][0] or not preamble[1][0]
                or not preamble[0][0].startswith("CLINGEN GENE DISEASE VALIDITY CURATIONS")
                or not preamble[1][0].startswith("FILE CREATED:")
                or header != HEADER
                or len(separator) != len(HEADER)
                or not all(re.fullmatch(r"\++", value or "") for value in separator)
            ):
                raise ValueError(f"{self.path} has an unexpected ClinGen header/preamble")

            for row_number, values in enumerate(reader, start=7):
                if len(values) != len(HEADER):
                    raise ValueError(f"{self.path}:{row_number} has {len(values)} columns")
                row = dict(zip(HEADER, (value.strip() for value in values)))
                gene_id = row["GENE ID (HGNC)"]
                disease_id = row["DISEASE ID (MONDO)"]
                classification = row["CLASSIFICATION"]
                report = row["ONLINE REPORT"]
                if not HGNC_ID.fullmatch(gene_id) or not MONDO_ID.fullmatch(disease_id):
                    raise ValueError(f"{self.path}:{row_number} has invalid HGNC/MONDO IDs")
                if classification not in CLASSIFICATIONS:
                    raise ValueError(f"{self.path}:{row_number} has unknown classification {classification!r}")
                if not all(row.values()):
                    raise ValueError(f"{self.path}:{row_number} has an empty curation field")
                if report in seen_reports:
                    raise ValueError(f"{self.path}:{row_number} repeats report {report}")
                seen_reports.add(report)

                pair = (gene_id, disease_id)
                if pair not in edges:
                    edges[pair] = GeneDiseaseEdge(
                        start_node=Gene(id=gene_id),
                        end_node=Disease(id=disease_id),
                    )
                edges[pair].details.append(DiseaseAssociationDetail(
                    source="ClinGen",
                    source_object_id=disease_id,
                    source_subject_id=gene_id,
                    subject_type="gene",
                    predicate="biolink:gene_associated_with_condition",
                    evidence_type="gene_disease_validity",
                    evidence_label=classification,
                    evidence_terms=[classification],
                    negated=classification in CONTRARY,
                    url=report,
                    source_gene_symbol=row["GENE SYMBOL"],
                    source_disease_name=row["DISEASE LABEL"],
                    source_moi=row["MOI"],
                    source_sop=row["SOP"],
                    source_classification_date=row["CLASSIFICATION DATE"],
                    source_gcep=row["GCEP"],
                    source_row_number=row_number,
                ))

        if not seen_reports:
            raise ValueError(f"{self.path} has no ClinGen curations")
        ordered_edges = list(edges.values())
        for offset in range(0, len(ordered_edges), self.batch_size):
            yield ordered_edges[offset:offset + self.batch_size]
