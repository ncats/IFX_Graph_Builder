"""Rare disease assertions from the pinned NCATS RDIP GARD release."""

from __future__ import annotations

import csv
import re

from src.constants import DataSourceName
from src.interfaces.input_adapter import InputAdapter
from src.models.disease import Disease


MEMBER = "GARD_diseases_all.csv"
REQUIRED_COLUMNS = {"id", "deprecated", "type", "name"}
GARD_ID = re.compile(r"GARD:\d{7}\Z")


class RDIPRareDiseaseAdapter(InputAdapter):
    """Emit active RDIP records; DISEASES maps their GARD IDs to disease identity."""

    def __init__(self, data_source):
        self.path = data_source.file(MEMBER)
        self.version_info = data_source.version_info()

    def get_datasource_name(self):
        return DataSourceName.RDAS

    def get_version(self):
        return self.version_info

    def get_all(self):
        batch = []
        seen = set()
        active = 0
        with self.path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle)
            columns = reader.fieldnames or []
            missing = REQUIRED_COLUMNS - set(columns)
            if missing or len(columns) != len(set(columns)):
                raise ValueError(f"{self.path} invalid RDIP columns: missing={sorted(missing)}")
            for row_number, row in enumerate(reader, start=2):
                if None in row or any(value is None for value in row.values()):
                    raise ValueError(f"{self.path}:{row_number} has malformed CSV fields")
                gard_id = row["id"].strip()
                status = row["deprecated"].strip().lower()
                if not GARD_ID.fullmatch(gard_id):
                    raise ValueError(f"{self.path}:{row_number} has invalid GARD ID {gard_id!r}")
                if gard_id in seen:
                    raise ValueError(f"{self.path}:{row_number} duplicates {gard_id}")
                seen.add(gard_id)
                if status not in {"true", "false"}:
                    raise ValueError(f"{self.path}:{row_number} has invalid deprecated flag {status!r}")
                if status == "true":
                    continue
                name = row["name"].strip()
                gard_type = row["type"].strip()
                if not name or not gard_type:
                    raise ValueError(f"{self.path}:{row_number} has blank active GARD name/type")
                active += 1
                batch.append(Disease(
                    id=gard_id,
                    name=name,
                    rare_disease=True,
                    gard_type=gard_type,
                ))
                if len(batch) >= self.batch_size:
                    yield batch
                    batch = []
        if not seen or not active:
            raise ValueError(f"{self.path} has no active RDIP GARD records")
        if batch:
            yield batch
