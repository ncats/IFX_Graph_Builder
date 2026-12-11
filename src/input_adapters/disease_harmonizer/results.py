"""DISEASES-owned decisions and scores from the pinned consumer release."""

from __future__ import annotations

import csv

from src.constants import DataSourceName
from src.interfaces.input_adapter import InputAdapter
from src.models.disease import Disease, GeneDiseaseEdge
from src.models.gene import Gene
from src.shared.disease_consumer_contract import disease_ids_file, iter_disease_rows, validated_disease_snapshot_file


ASSESSMENT_COLUMNS = (
    "harmonized_name_source", "overall_quality", "confidence_tier",
    "confidence_tier_original", "confidence_tier_triaged",
    "needs_review_auto_cleared", "needs_review_triage_bucket",
    "needs_review_triage_action", "authority_consensus",
    "primary_conflict_count_after_triage", "cardinality_issue_count_after_triage",
    "nodenorm_concordance",
)
SUPPORT_MEMBER = "app_graph/disease_gene_associations.tsv"
SUPPORT_COLUMNS = {
    "ncats_disease_id", "ncats_gene_id", "support_tier", "support_score_raw",
    "n_supporting_sources", "n_independent_origins", "curated_support_count",
    "evidence_origins",
}


class DiseaseResultsAdapter(InputAdapter):
    """Publish the selected label and DISEASES assessment, never copied source fields."""

    def __init__(self, data_source):
        self.path, _ = disease_ids_file(data_source)
        self.version_info = data_source.version_info()

    def get_datasource_name(self):
        return DataSourceName.DiseaseHarmonizer

    def get_version(self):
        return self.version_info

    def get_all(self):
        batch = []
        seen = set()
        for row_number, row, _aliases in iter_disease_rows(self.path):
            missing = {*ASSESSMENT_COLUMNS, "synonyms"} - row.keys()
            if missing:
                raise ValueError(f"{self.path} lacks DISEASES assessment columns {sorted(missing)}")
            identifier = row["ncats_disease_id"].strip()
            if identifier in seen:
                raise ValueError(f"{self.path}:{row_number} duplicates {identifier}")
            seen.add(identifier)
            batch.append(Disease(
                id=identifier,
                name=row["harmonized_name"].strip() or None,
                synonyms=[value.strip() for value in row["synonyms"].split("|") if value.strip()],
                disease_harmonizer_assessment={key: row[key] for key in ASSESSMENT_COLUMNS},
            ))
            if len(batch) >= self.batch_size:
                yield batch
                batch = []
        if not seen:
            raise ValueError(f"{self.path} has no DISEASES rows")
        if batch:
            yield batch


class DiseaseGeneSupportAdapter(InputAdapter):
    """Publish derived gene-pair support without republishing provider assertions."""

    def __init__(self, data_source):
        self.path, _ = validated_disease_snapshot_file(data_source, SUPPORT_MEMBER)
        self.version_info = data_source.version_info()

    def get_datasource_name(self):
        return DataSourceName.DiseaseHarmonizer

    def get_version(self):
        return self.version_info

    def get_all(self):
        seen = set()
        batch = []
        with self.path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            columns = reader.fieldnames or []
            missing = SUPPORT_COLUMNS - set(columns)
            if missing or len(columns) != len(set(columns)):
                raise ValueError(f"{self.path} invalid support columns: missing={sorted(missing)}")
            for row_number, row in enumerate(reader, start=2):
                if None in row or any(value is None for value in row.values()):
                    raise ValueError(f"{self.path}:{row_number} has malformed TSV fields")
                gene_id = row["ncats_gene_id"].strip()
                disease_id = row["ncats_disease_id"].strip()
                pair = (gene_id, disease_id)
                if not gene_id.startswith("IFXGene:") or not disease_id.startswith("IFXDisease:"):
                    raise ValueError(f"{self.path}:{row_number} has invalid support endpoint {pair}")
                if pair in seen:
                    raise ValueError(f"{self.path}:{row_number} repeats support pair {pair}")
                seen.add(pair)
                assessment = {
                    "gene_id": gene_id,
                    "tier": row["support_tier"],
                    "score": row["support_score_raw"],
                    "origins": [value for value in row["evidence_origins"].split("|") if value],
                    "n_supporting_sources": row["n_supporting_sources"],
                    "n_independent_origins": row["n_independent_origins"],
                    "curated_support_count": row["curated_support_count"],
                }
                batch.append(GeneDiseaseEdge(
                    start_node=Gene(id=gene_id),
                    end_node=Disease(id=disease_id),
                    gene_assessments=[assessment],
                ))
                if len(batch) >= self.batch_size:
                    yield batch
                    batch = []
        if not seen:
            raise ValueError(f"{self.path} has no DISEASES support pairs")
        if batch:
            yield batch
