import csv
from datetime import date

import pytest

from src.constants import DataSourceName
from src.input_adapters.rdas.rdip_release import RDIPRareDiseaseAdapter
from tests.registry_fakes import registry_dataset


HEADER = (
    "id", "deprecated", "type", "equivalent_mondo", "equivalent_umls",
    "equivalent_medgen", "name", "deprecated_replaced_by", "deprecated_date",
)


def _source(tmp_path, rows):
    path = tmp_path / "GARD_diseases_all.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=HEADER)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    return registry_dataset(
        tmp_path, path.name, source="ncats", dataset="gard_rdip_release",
        version="v2026-03-26", version_date=date(2026, 3, 26),
    )


def test_rdip_emits_active_raw_gard_ids_without_mapping_xrefs(tmp_path):
    source = _source(tmp_path, [
        {"id": "GARD:0000001", "deprecated": "false", "type": "Rare Disease Entity",
         "equivalent_mondo": "MONDO:0011308", "name": "GRACILE syndrome"},
        {"id": "GARD:0000003", "deprecated": "false", "type": "Rare Disease Grouping",
         "name": "Example grouping"},
        {"id": "GARD:0000004", "deprecated": "true", "type": "Deprecated Record",
         "name": "Old record", "deprecated_replaced_by": "GARD:0000001"},
    ])
    adapter = RDIPRareDiseaseAdapter(source)
    nodes = [node for batch in adapter.get_all() for node in batch]

    assert adapter.get_datasource_name() == DataSourceName.RDAS
    assert adapter.get_version().version == "v2026-03-26"
    assert adapter.get_version().version_date == date(2026, 3, 26)
    assert [(n.id, n.name, n.rare_disease, n.gard_type) for n in nodes] == [
        ("GARD:0000001", "GRACILE syndrome", True, "Rare Disease Entity"),
        ("GARD:0000003", "Example grouping", True, "Rare Disease Grouping"),
    ]
    assert all(not n.xref for n in nodes)


@pytest.mark.parametrize("row, message", [
    ({"id": "OMIM:1", "deprecated": "false", "type": "Rare Disease Entity", "name": "Wrong"}, "invalid GARD ID"),
    ({"id": "GARD:0000001", "deprecated": "maybe", "type": "Rare Disease Entity", "name": "Wrong"}, "invalid deprecated flag"),
    ({"id": "GARD:0000001", "deprecated": "false", "type": "Rare Disease Entity", "name": ""}, "blank active GARD name/type"),
])
def test_rdip_fails_on_invalid_required_data(tmp_path, row, message):
    adapter = RDIPRareDiseaseAdapter(_source(tmp_path, [row]))
    with pytest.raises(ValueError, match=message):
        list(adapter.get_all())


def test_rdip_rejects_duplicate_ids(tmp_path):
    row = {"id": "GARD:0000001", "deprecated": "false", "type": "Rare Disease Entity", "name": "One"}
    adapter = RDIPRareDiseaseAdapter(_source(tmp_path, [row, row]))
    with pytest.raises(ValueError, match="duplicates GARD:0000001"):
        list(adapter.get_all())
