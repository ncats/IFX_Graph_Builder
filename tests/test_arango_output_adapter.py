import json
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from types import SimpleNamespace
from typing import List, Optional

import pytest
from requests.exceptions import ChunkedEncodingError

from src.core.curations import (
    CHEBI_RECORD_PROPERTIES,
    METABOLITE_EQUIVALENCE_EDGES,
    METABOLITE_RECORD_PROPERTIES,
    record_property_decisions_from_operation,
)
from src.core.decorators import facets, indexed
from src.models.protein import Protein
from src.models.pathway import ProteinPathwayEdge
from src.models.test_models import TestEdge, TestNode
from src.interfaces.resolver_metadata import resolver_fingerprints_by_type
from src.output_adapters.arango_output_adapter import ArangoOutputAdapter
from arango.exceptions import DocumentUpdateError
from src.shared.record_merger import FieldConflictBehavior
from src.models.registry_dataset import RegistryDataset, RegistryDatasetKind


class FakeDocumentUpdateError(DocumentUpdateError):
    def __init__(self):
        Exception.__init__(self, "fake 413")


class FakeCollection:
    def __init__(self):
        self.insert_calls = []
        self.update_calls = []

    def insert_many(self, docs, overwrite=False):
        self.insert_calls.append({
            "docs": docs,
            "overwrite": overwrite,
        })
        return []

    def update_many(self, docs, merge=True, keep_none=False, check_rev=False):
        self.update_calls.append({
            "docs": docs,
            "merge": merge,
            "keep_none": keep_none,
            "check_rev": check_rev,
        })
        return []


class FailingUpdateCollection(FakeCollection):
    def update_many(self, docs, merge=True, keep_none=False, check_rev=False):
        self.update_calls.append({
            "docs": docs,
            "merge": merge,
            "keep_none": keep_none,
            "check_rev": check_rev,
        })
        if len(docs) > 1:
            raise FakeDocumentUpdateError()
        return []


class FakeGraph:
    def __init__(self, edge_collection=None):
        self.edge_collection = edge_collection or FakeCollection()

    def has_edge_collection(self, label):
        return False

    def create_edge_definition(self, label, from_vertex_collections, to_vertex_collections):
        return self.edge_collection


class FakeCursor(list):
    pass


class FakeAql:
    def execute(self, query):
        if "RETURN COUNT" in query:
            return FakeCursor([4])
        if "COLLECT value = item" in query:
            return FakeCursor([
                {"value": "hmdb\t5.0\t2026-01-01\t2026-01-02", "count": 2},
                {"value": "", "count": 1},
            ])
        if "COLLECT combo = key" in query:
            return FakeCursor([
                {"combination": "hmdb\t5.0\t2026-01-01\t2026-01-02", "count": 2},
                {"combination": "", "count": 1},
            ])
        return FakeCursor([])


class FakeMetadataDb:
    aql = FakeAql()

    def collections(self):
        return [
            {"system": False, "name": "TestCollection"},
            {"system": False, "name": "MetaboliteHarmonizationClique"},
        ]


class FakeMalformedAql:
    def execute(self, query):
        if "RETURN COUNT" in query:
            return FakeCursor([1])
        if "COLLECT value = item" in query:
            return FakeCursor([{"value": "bad-source-fragment", "count": 1}])
        return FakeCursor([])


class FakeMalformedMetadataDb:
    aql = FakeMalformedAql()

    def collections(self):
        return [{"system": False, "name": "TestCollection"}]


def make_protein(protein_id: str, name: str, entity_resolution: str, provenance: str) -> Protein:
    protein = Protein(id=protein_id, name=name)
    protein.entity_resolution = entity_resolution
    protein.provenance = provenance
    return protein


def build_adapter(existing_nodes, collection):
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter._collection_schemas = {}
    adapter._graph_views = []
    adapter._graph_view_source_yaml = None
    adapter.object_storage = None
    adapter.database_name = "test_db"
    adapter._handle_dataset_nodes = lambda objects: None
    adapter._handle_pounce_workbook_nodes = lambda objects: None
    adapter.get_db = lambda: object()
    adapter.get_graph = lambda: FakeGraph()
    adapter.create_indexes = lambda obj_cls, coll: None
    adapter.get_existing_nodes = lambda db, label, obj_list, skip_merge=False: (collection, existing_nodes)
    return adapter


def test_get_existing_nodes_uses_independent_bounded_queries():
    collection = FakeCollection()
    calls = []

    def execute(query, *, bind_vars, batch_size, max_runtime):
        calls.append((bind_vars, batch_size))
        assert len(bind_vars["keys"]) < batch_size
        return [
            {"_key": key, "id": key}
            for key in bind_vars["keys"]
            if key.endswith("0")
        ]

    db = SimpleNamespace(
        has_collection=lambda label: True,
        collection=lambda label: collection,
        aql=SimpleNamespace(execute=execute),
    )
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    objects = [{"id": f"P{i}", "name": "protein"} for i in range(2001)]

    returned_collection, existing = adapter.get_existing_nodes(db, "Protein", objects)

    assert returned_collection is collection
    assert [len(call[0]["keys"]) for call in calls] == [1000, 1000, 1]
    assert len(existing) == 201
    assert all(call[0]["fields"] == calls[0][0]["fields"] for call in calls)


def test_arango_output_adapter_etl_metadata_includes_readable_resolver_metadata():
    data_source = RegistryDataset(
        kind=RegistryDatasetKind.SOURCE,
        source="target_graph",
        dataset="disease_ids",
        version="deps-test",
        version_date=None,
        download_date=date(2026, 6, 12),
        snapshot_id="target_graph:disease_ids:deps-test",
        manifest_uri="s3://ifx-registry/sources/target_graph/disease_ids/deps-test/manifest.yaml",
        manifest={"kind": "source_snapshot", "files": []},
        local_dir=Path("/tmp/ifx-registry-cache/target_graph/disease_ids/deps-test"),
    )
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    resolver_metadata = resolver_fingerprints_by_type([{
        "label": "disease_ids",
        "import": "./src/id_resolvers/disease_resolver.py",
        "class": "DiseaseIdResolver",
        "kwargs": {
            "data_source": data_source,
            "types": ["Disease"],
            "multi_match_behavior": "All",
        },
    }])
    adapter.set_resolver_metadata(
        resolver_fingerprints_by_type=resolver_metadata,
        source_yaml="./src/use_cases/pharos/pharos.yaml",
    )

    metadata = adapter.get_etl_metadata()

    disease_metadata = metadata["resolver_metadata"]["by_type"]["Disease"]
    assert metadata["resolver_metadata"]["source_yaml"] == "./src/use_cases/pharos/pharos.yaml"
    assert disease_metadata["class"] == "DiseaseIdResolver"
    assert disease_metadata["dataset_inputs"][0]["snapshot_id"] == "target_graph:disease_ids:deps-test"
    assert disease_metadata["kwargs"]["data_source"]["snapshot_id"] == "target_graph:disease_ids:deps-test"
    assert "local_dir" not in disease_metadata["kwargs"]["data_source"]
    assert disease_metadata["fingerprint"]


def test_arango_output_adapter_get_metadata_skips_empty_source_combinations_and_qa_artifacts():
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.metadata_store_label = "metadata_store"
    adapter.get_db = lambda: FakeMetadataDb()

    metadata = adapter.get_metadata()

    collection = metadata.collections[0]
    assert collection.name == "TestCollection"
    assert collection.total_count == 4
    assert [source.name for source in collection.sources] == ["hmdb"]
    assert collection.marginal_source_counts == {"hmdb": 2}
    assert collection.joint_source_counts == {"hmdb": 2}
    assert [collection.name for collection in metadata.collections] == ["TestCollection"]


def test_arango_output_adapter_get_metadata_keeps_source_name_without_optional_metadata():
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.metadata_store_label = "metadata_store"
    adapter.get_db = lambda: FakeMalformedMetadataDb()

    metadata = adapter.get_metadata()

    source = metadata.collections[0].sources[0]
    assert source.name == "bad-source-fragment"
    assert source.version is None


def test_arango_output_adapter_resolver_metadata_serializes_registry_dataset(tmp_path):
    data_source = RegistryDataset(
        kind=RegistryDatasetKind.SOURCE,
        source="cure",
        dataset="cure_id_labels",
        version="deps-test",
        version_date=None,
        download_date=date(2026, 6, 12),
        snapshot_id="cure:cure_id_labels:deps-test",
        manifest_uri="s3://ifx-registry/sources/cure/cure_id_labels/deps-test/manifest.yaml",
        manifest={"kind": "source_snapshot", "files": []},
        local_dir=tmp_path,
    )
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    resolver_metadata = resolver_fingerprints_by_type([{
        "label": "cure_id_labels",
        "import": "./src/id_resolvers/cure_id_label_resolver.py",
        "class": "CureIdLabelResolver",
        "kwargs": {
            "data_source": data_source,
            "types": ["Gene"],
        },
    }])
    adapter.set_resolver_metadata(
        resolver_fingerprints_by_type=resolver_metadata,
        source_yaml="./src/use_cases/cure/cure_rasopathies.yaml",
    )

    metadata = adapter.get_etl_metadata()

    json.dumps(metadata)
    snapshot_metadata = metadata["resolver_metadata"]["by_type"]["Gene"]["dataset_inputs"][0]
    assert snapshot_metadata["snapshot_id"] == "cure:cure_id_labels:deps-test"
    assert snapshot_metadata["kind"] == "source_snapshot"


def test_arango_output_adapter_etl_metadata_includes_registry_datasets():
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.set_registry_dataset_metadata([{
        "source": "cure",
        "dataset": "case_reports",
        "version": "reports_20260612T182139Z",
        "snapshot_id": "cure:case_reports:reports_20260612T182139Z",
        "usages": ["adapter:CUREAdapter"],
    }])

    metadata = adapter.get_etl_metadata()

    assert metadata["registry_datasets"] == [{
        "source": "cure",
        "dataset": "case_reports",
        "version": "reports_20260612T182139Z",
        "snapshot_id": "cure:case_reports:reports_20260612T182139Z",
        "usages": ["adapter:CUREAdapter"],
    }]


def test_arango_output_adapter_merges_existing_resolver_metadata_for_post_processing():
    existing = resolver_fingerprints_by_type([{
        "label": "disease_ids",
        "import": "./src/id_resolvers/disease_resolver.py",
        "class": "DiseaseIdResolver",
        "kwargs": {
            "file_path": "./input_files/manual/target_graph/disease_ids.tsv",
            "multi_match_behavior": "All",
            "types": ["Disease"],
        },
    }])
    current = resolver_fingerprints_by_type([{
        "label": "tcrd_targets",
        "import": "./src/id_resolvers/target_graph_resolver.py",
        "class": "TCRDTargetResolver",
        "kwargs": {
            "canonical_type": "Protein",
            "collapse_to_canonical": True,
            "types": ["Protein", "Gene", "Transcript"],
        },
    }])

    merged = ArangoOutputAdapter._merge_resolver_metadata(
        {
            "source_yaml": "./src/use_cases/pharos/pharos.yaml",
            "by_type": existing,
        },
        {
            "source_yaml": "legacy_post.yaml",
            "by_type": current,
        },
    )

    assert sorted(merged["by_type"]) == ["Disease", "Gene", "Protein", "Transcript"]
    assert merged["source_yamls"] == [
        "./src/use_cases/pharos/pharos.yaml",
        "legacy_post.yaml",
    ]
    assert merged["summary"]["Disease"]["class"] == "DiseaseIdResolver"
    assert merged["summary"]["Protein"]["class"] == "TCRDTargetResolver"


def test_arango_output_adapter_merges_existing_registry_datasets_for_post_processing():
    merged = ArangoOutputAdapter._merge_registry_datasets(
        [{
            "source": "cure",
            "dataset": "case_reports",
            "version": "reports_20260612T182139Z",
            "snapshot_id": "cure:case_reports:reports_20260612T182139Z",
            "usages": ["adapter:CUREAdapter"],
        }],
        [{
            "source": "cure",
            "dataset": "case_reports",
            "version": "reports_20260612T182139Z",
            "snapshot_id": "cure:case_reports:reports_20260612T182139Z",
            "manifest_uri": "s3://ifx-registry/sources/cure/case_reports/reports_20260612T182139Z/manifest.yaml",
            "usages": ["adapter:RasopathiesAdapter"],
        }, {
            "source": "cure",
            "dataset": "curated_concepts",
            "version": "2026-05-14",
            "snapshot_id": "cure:curated_concepts:2026-05-14",
            "usages": ["resolver:cure_id_labels"],
        }],
    )

    assert [dataset["snapshot_id"] for dataset in merged] == [
        "cure:case_reports:reports_20260612T182139Z",
        "cure:curated_concepts:2026-05-14",
    ]
    assert merged[0]["manifest_uri"] == "s3://ifx-registry/sources/cure/case_reports/reports_20260612T182139Z/manifest.yaml"
    assert merged[0]["usages"] == ["adapter:CUREAdapter", "adapter:RasopathiesAdapter"]


def test_arango_output_adapter_keeps_same_snapshot_id_in_separate_kinds():
    snapshot_id = "example:records:1"

    merged = ArangoOutputAdapter._merge_registry_datasets(
        [{"kind": "source_snapshot", "snapshot_id": snapshot_id}],
        [{"kind": "derived_snapshot", "snapshot_id": snapshot_id}],
    )

    assert [(entry["kind"], entry["snapshot_id"]) for entry in merged] == [
        ("derived_snapshot", snapshot_id),
        ("source_snapshot", snapshot_id),
    ]


def test_get_node_merge_fetch_fields_keeps_only_merge_relevant_fields():
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    obj_list = [{
        "id": "IFXProtein:P1",
        "name": "Alpha",
        "pm_score": [1.0],
        "entity_resolution": "resolver-1",
        "provenance": "source-1",
        "_internal": "ignored",
    }]

    fields = adapter.get_node_merge_fetch_fields(obj_list)

    assert fields == [
        "_key",
        "creation",
        "id",
        "name",
        "pm_score",
        "resolved_ids",
        "updates",
    ]


def test_document_handle_uses_same_safe_key_as_node_writes():
    assert (
        ArangoOutputAdapter.document_handle("MetaboliteIdentifier", "CAS:100-09-4")
        == "MetaboliteIdentifier/CAS:100_minus_09_minus_4"
    )


def test_store_writes_edge_handles_with_safe_document_keys():
    collection = FakeCollection()
    adapter = build_adapter([], collection)
    adapter.get_graph = lambda: FakeGraph(collection)
    edge = TestEdge(
        start_node=TestNode(id="CAS:100-09-4"),
        end_node=TestNode(id="PUBCHEM.COMPOUND:62698"),
        provenance="test-source",
    )
    edge.entity_resolution = "test-resolver"

    adapter.store([edge], single_source=True)

    edge_doc = collection.insert_calls[0]["docs"][0]
    assert edge_doc["_from"] == "TestNode/CAS:100_minus_09_minus_4"
    assert edge_doc["_to"] == "TestNode/PUBCHEM.COMPOUND:62698"
    assert edge_doc["start_id"] == "CAS:100-09-4"
    assert edge_doc["end_id"] == "PUBCHEM.COMPOUND:62698"


def test_store_reads_existing_edges_in_bounded_batches():
    class BoundedEdgeCollection(FakeCollection):
        def __init__(self):
            super().__init__()
            self.get_many_sizes = []

        def get_many(self, keys):
            self.get_many_sizes.append(len(keys))
            return []

    collection = BoundedEdgeCollection()
    adapter = build_adapter([], collection)
    adapter.get_graph = lambda: FakeGraph(collection)
    edges = [
        TestEdge(
            start_node=TestNode(id=f"source:{i}"),
            end_node=TestNode(id="target:1"),
            provenance="test-source",
        )
        for i in range(2001)
    ]
    for edge in edges:
        edge.entity_resolution = "test-resolver"

    adapter.store(edges, single_source=False)

    assert collection.get_many_sizes == [1000, 1000, 1]


def test_store_uses_update_many_for_existing_nodes_and_insert_many_for_new_nodes():
    existing_nodes = [{
        "_key": "IFXProtein:P1",
        "id": "IFXProtein:P1",
        "name": "Old name",
        "creation": "creation-source",
        "updates": ["existing-update"],
        "resolved_ids": ["resolver-old"],
    }]
    collection = FakeCollection()
    adapter = build_adapter(existing_nodes, collection)

    existing = make_protein("IFXProtein:P1", "New name", "resolver-new", "source-new")
    new = make_protein("IFXProtein:P2", "Brand new", "resolver-brand-new", "source-brand-new")

    adapter.store([existing, new], single_source=False)

    assert len(collection.update_calls) == 1
    assert len(collection.insert_calls) == 1

    updated_docs = collection.update_calls[0]["docs"]
    inserted_docs = collection.insert_calls[0]["docs"]

    assert len(updated_docs) == 1
    assert updated_docs[0]["_key"] == "IFXProtein:P1"
    assert updated_docs[0]["creation"] == "creation-source"
    assert sorted(updated_docs[0]["resolved_ids"]) == ["resolver-new", "resolver-old"]
    assert "existing-update" in updated_docs[0]["updates"]
    assert any("name\tOld name\tNew name\tsource-new\tKeepFirst" == update for update in updated_docs[0]["updates"])
    assert updated_docs[0]["name"] == "Old name"

    assert len(inserted_docs) == 1
    assert inserted_docs[0]["_key"] == "IFXProtein:P2"
    assert inserted_docs[0]["creation"] == "source-brand-new"
    assert inserted_docs[0]["resolved_ids"] == ["resolver-brand-new"]
    assert collection.insert_calls[0]["overwrite"] is False
    assert collection.update_calls[0]["merge"] is True
    assert collection.update_calls[0]["keep_none"] is False
    assert collection.update_calls[0]["check_rev"] is False


def test_store_uses_requested_field_conflict_behavior_for_existing_nodes():
    existing_nodes = [{
        "_key": "IFXProtein:P1",
        "id": "IFXProtein:P1",
        "name": "Old name",
        "creation": "creation-source",
        "updates": [],
        "resolved_ids": ["resolver-old"],
    }]
    collection = FakeCollection()
    adapter = build_adapter(existing_nodes, collection)

    incoming = make_protein("IFXProtein:P1", "New name", "resolver-new", "source-new")

    adapter.store(
        [incoming],
        single_source=False,
        field_conflict_behavior=FieldConflictBehavior.KeepLast,
    )

    updated_docs = collection.update_calls[0]["docs"]

    assert updated_docs[0]["name"] == "New name"
    assert any("name\tOld name\tNew name\tsource-new\tKeepLast" == update for update in updated_docs[0]["updates"])


def test_update_many_with_backoff_splits_on_document_update_error():
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    collection = FailingUpdateCollection()
    records = [
        {"_key": "a", "id": "a"},
        {"_key": "b", "id": "b"},
        {"_key": "c", "id": "c"},
        {"_key": "d", "id": "d"},
    ]

    adapter.update_many_with_backoff(collection, records, label="Protein", kind="node")

    assert [len(call["docs"]) for call in collection.update_calls] == [4, 2, 1, 1, 2, 1, 1]


def test_insert_many_retries_interrupted_overwrite_response_in_smaller_batches():
    class InterruptedCollection(FakeCollection):
        def __init__(self):
            super().__init__()
            self.documents = {}

        def insert_many(self, docs, overwrite=False):
            self.insert_calls.append({"docs": docs, "overwrite": overwrite})
            for doc in docs:
                self.documents[doc["_key"]] = doc
            if len(docs) > 2:
                raise ChunkedEncodingError("response cut off after server commit")
            return []

    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    collection = InterruptedCollection()
    records = [{"_key": str(i), "value": i} for i in range(4)]

    adapter.insert_many_with_backoff(collection, records, overwrite=True, label="MetabolitePathwayEdge", kind="edge")

    assert [len(call["docs"]) for call in collection.insert_calls] == [4, 2, 2]
    assert all(call["overwrite"] for call in collection.insert_calls)
    assert collection.documents == {doc["_key"]: doc for doc in records}


def test_insert_many_does_not_replay_ambiguous_non_overwrite_batch():
    class InterruptedCollection(FakeCollection):
        def insert_many(self, docs, overwrite=False):
            self.insert_calls.append({"docs": docs, "overwrite": overwrite})
            raise ChunkedEncodingError("response cut off")

    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    collection = InterruptedCollection()

    with pytest.raises(ChunkedEncodingError, match="response cut off"):
        adapter.insert_many_with_backoff(collection, [{"_key": "a"}, {"_key": "b"}], overwrite=False)

    assert len(collection.insert_calls) == 1


class CurationAql:
    def __init__(self, lookup_rows, edge_rows=None, fail_on_update_number=None):
        self.lookup_rows = lookup_rows
        self.edge_rows = ["edge-1"] if edge_rows is None else edge_rows
        self.fail_on_update_number = fail_on_update_number
        self.update_count = 0
        self.calls = []

    def execute(self, query, bind_vars=None, **kwargs):
        self.calls.append({"query": query, "bind_vars": bind_vars or {}})
        if "FILTER d.id" in query:
            return FakeCursor(self.lookup_rows)
        if "RETURN e._key" in query:
            return FakeCursor(self.edge_rows)
        if "UPDATE @target_key" in query or "REPLACE @target_key" in query:
            self.update_count += 1
            if self.update_count == self.fail_on_update_number:
                raise RuntimeError("simulated mutation failure")
        return FakeCursor(["updated"])


class CurationCollection:
    def __init__(self):
        self.deleted = []

    def delete_many(self, keys):
        self.deleted.append(keys)


class CurationDb:
    def __init__(self, lookup_rows, edge_rows=None, fail_on_update_number=None):
        self.aql = CurationAql(
            lookup_rows,
            edge_rows=edge_rows,
            fail_on_update_number=fail_on_update_number,
        )
        self.edge_collection = CurationCollection()
        self.committed = False
        self.aborted = False

    def has_collection(self, _name):
        return True

    def collection(self, _name):
        return self.edge_collection

    def begin_transaction(self, write):
        self.transaction_collections = write
        return self

    def commit_transaction(self):
        self.committed = True

    def abort_transaction(self):
        self.aborted = True


def curation_snapshot(curation_type, operation):
    resolved = SimpleNamespace(operation=operation, batch_id="batch-1")
    record_property_decisions = record_property_decisions_from_operation(
        curation_type,
        operation,
        batch_id="batch-1",
        published_at="2026-09-24T12:00:00Z",
        published_by={"id": "keith"},
    )
    return SimpleNamespace(
        active_operations=[] if record_property_decisions else [resolved],
        active_record_property_decisions=list(record_property_decisions),
        metadata=lambda: {"curation_type": curation_type, "manifest_revision": 1},
    )


def test_apply_generic_record_property_curation_writes_effective_and_original_values():
    db = CurationDb([{
        "_key": "REFMET:1",
        "id": "REFMET:1",
        "formula": "C6H1005",
        "sources": ["RefMet"],
    }])
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.database_name = "metabolite_harmonization"
    adapter._collection_schemas = {
        "MetaboliteIdentifier": {"fields": {"formula": "str"}},
    }
    adapter.get_db = lambda: db
    operation = {
        "action": "set_properties",
        "target": {
            "kind": "node",
            "curation_set": "metabolite_harmonization",
            "model_type": "MetaboliteIdentifier",
            "id": "REFMET:1",
        },
        "decisions": [{
            "path": ["formula"], "mode": "set",
            "value": "C6H10O5", "observed_value": "C6H1005",
        }],
        "note": "Correct a source typo",
    }

    result = adapter.apply_curation_snapshots({
        METABOLITE_RECORD_PROPERTIES: curation_snapshot(
            METABOLITE_RECORD_PROPERTIES, operation
        ),
    })

    patch = db.aql.calls[1]["bind_vars"]["patch"]
    assert "REPLACE @target_key" in db.aql.calls[1]["query"]
    assert patch["formula"] == "C6H10O5"
    assert patch["_curation_original"] == {"formula": "C6H1005"}
    assert patch["sources"][-1].startswith("Manual Curation\tbatch-1")
    assert result["applied"] == 1


def test_apply_chebi_record_curation_is_portable_and_recalculates_structure(monkeypatch):
    db = CurationDb([{
        "_key": "CHEBI:137735",
        "id": "CHEBI:137735",
        "smiles": "bad-smiles",
        "mass": "336.40",
        "calculated_mw": "336.40",
        "structure_components": [{"mw": "336.40"}],
    }])
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.database_name = "standalone_chebi_graph"
    adapter._collection_schemas = {
        "ChemicalEntity": {"fields": {"smiles": "str", "mass": "str"}},
    }
    adapter.get_db = lambda: db
    monkeypatch.setattr(
        "src.core.record_property_curations.calculate_smiles_chemistry",
        lambda smiles, input_field: {
            "calculated_mw": "284.31",
            "calculated_monoisotopic_mass": "284.265337",
            "structure_components": [],
            "structure_calculation_input_field": input_field,
        },
    )
    operation = {
        "action": "set_properties",
        "target": {
            "kind": "node",
            "curation_set": "chebi",
            "model_type": "ChemicalEntity",
            "id": "CHEBI:137735",
        },
        "decisions": [
            {
                "path": ["smiles"],
                "mode": "set",
                "value": "corrected-smiles",
                "observed_value": "bad-smiles",
            },
            {
                "path": ["mass"],
                "mode": "set",
                "value": "284.31",
                "observed_value": "336.40",
            },
        ],
        "note": "Correct deuterium atoms misread as methyl groups",
    }

    adapter.apply_curation_snapshots({
        CHEBI_RECORD_PROPERTIES: curation_snapshot(
            CHEBI_RECORD_PROPERTIES, operation
        ),
    })

    patch = db.aql.calls[1]["bind_vars"]["patch"]
    assert patch["smiles"] == "corrected-smiles"
    assert patch["calculated_mw"] == "284.31"
    assert patch["calculated_monoisotopic_mass"] == "284.265337"
    assert patch["structure_components"] == []


def test_apply_metabolite_structure_curation_recalculates_selected_chem_props():
    corrected_smiles = "[2H]O[2H]"
    db = CurationDb([{
        "_key": "CHEBI:139244",
        "id": "CHEBI:139244",
        "chem_props": [
            {
                "source": "ChEBI",
                "source_id": "CHEBI:139244",
                "iso_smiles": "CC",
                "calculated_mw": "30.07",
                "calculated_monoisotopic_mass": "30.046950192",
                "derived_inchi_key": "OTMSDBZUPAUEDD-UHFFFAOYSA-N",
                "structure_components": [{"smiles": "CC", "mw": "30.07"}],
            },
            {
                "source": "HMDB",
                "source_id": "HMDB0000001",
                "iso_smiles": "C",
                "calculated_mw": "16.043",
            },
        ],
    }])
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.database_name = "metabolite_harmonization"
    adapter._collection_schemas = {
        "MetaboliteIdentifier": {"fields": {"chem_props": {
            "type": "list",
            "item_type": "object",
            "fields": {
                "source": "str",
                "source_id": "str",
                "iso_smiles": "str",
                "calculated_mw": "str",
                "calculated_monoisotopic_mass": "str",
                "derived_inchi_key": "str",
                "structure_components": {"type": "list", "item_type": "object"},
            },
        }}},
    }
    adapter.get_db = lambda: db
    operation = {
        "action": "set_properties",
        "target": {
            "kind": "node",
            "curation_set": "metabolite_harmonization",
            "model_type": "MetaboliteIdentifier",
            "id": "CHEBI:139244",
        },
        "decisions": [{
            "path": [
                "chem_props",
                {"match": {"source": "ChEBI", "source_id": "CHEBI:139244"}},
                "iso_smiles",
            ],
            "mode": "set",
            "value": corrected_smiles,
            "observed_value": "CC",
        }],
        "note": "Restore deuterium atoms",
    }

    adapter.apply_curation_snapshots({
        METABOLITE_RECORD_PROPERTIES: curation_snapshot(
            METABOLITE_RECORD_PROPERTIES, operation
        ),
    })

    patch = db.aql.calls[1]["bind_vars"]["patch"]
    chebi = patch["chem_props"][0]
    assert chebi["iso_smiles"] == corrected_smiles
    assert chebi["calculated_mw"] == "20.027203556"
    assert chebi["calculated_monoisotopic_mass"] == "20.023118176"
    assert chebi["derived_inchi_key"] == "XLYOFNOQVPJJNP-ZSJDYOACSA-N"
    assert chebi["structure_components"][0]["molecular_formula"] == "D2O"
    assert patch["chem_props"][1]["calculated_mw"] == "16.043"


def test_record_property_restore_replaces_persisted_document_without_override_fields():
    db = CurationDb([{
        "_key": "node-1",
        "id": "REFMET:1",
        "formula": "C6H10O5",
        "_curation_original": {"formula": "C6H1005"},
    }])
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.database_name = "metabolite_harmonization"
    adapter._collection_schemas = {
        "MetaboliteIdentifier": {"fields": {"formula": "str"}},
    }
    adapter.get_db = lambda: db
    operation = {
        "action": "set_properties",
        "target": {
            "kind": "node",
            "curation_set": "metabolite_harmonization",
            "model_type": "MetaboliteIdentifier",
            "id": "REFMET:1",
        },
        "decisions": [{"path": ["formula"], "mode": "remove_override"}],
        "note": "Restore the loaded formula",
    }

    adapter.apply_curation_snapshots({
        METABOLITE_RECORD_PROPERTIES: curation_snapshot(
            METABOLITE_RECORD_PROPERTIES, operation
        ),
    })

    mutation = db.aql.calls[1]
    assert "REPLACE @target_key" in mutation["query"]
    assert mutation["bind_vars"]["patch"]["formula"] == "C6H1005"
    assert "_curation_original" not in mutation["bind_vars"]["patch"]


def test_apply_edge_removal_deletes_the_resolved_edge_key():
    db = CurationDb([])
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.get_db = lambda: db
    operation = {
        "action": "remove_edge",
        "edge_type": "MetaboliteIdentifierMappingEdge",
        "start_id": "CHEBI:1",
        "end_id": "HMDB:1",
        "symmetric": True,
    }

    adapter.apply_curation_snapshots({
        METABOLITE_EQUIVALENCE_EDGES: curation_snapshot(
            METABOLITE_EQUIVALENCE_EDGES,
            operation,
        ),
    })

    assert db.edge_collection.deleted == [["edge-1"]]


def test_apply_curations_preflights_all_targets_before_any_mutation():
    db = CurationDb(
        [{"_key": "node-1", "id": "KEGG.COMPOUND:C00001"}],
        edge_rows=[],
    )
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.database_name = "metabolite_harmonization"
    adapter._collection_schemas = {
        "MetaboliteIdentifier": {"fields": {"is_generic_structure": "bool"}},
    }
    adapter.get_db = lambda: db
    property_operation = {
        "action": "set_properties",
        "target": {
            "kind": "node",
            "curation_set": "metabolite_harmonization",
            "model_type": "MetaboliteIdentifier",
            "id": "KEGG.COMPOUND:C00001",
        },
        "decisions": [{
            "path": ["is_generic_structure"], "mode": "set", "value": True,
            "observed_value": None, "observed_exists": False,
        }],
        "note": "Classify generic structure",
    }
    edge_operation = {
        "action": "remove_edge",
        "edge_type": "MetaboliteIdentifierMappingEdge",
        "start_id": "CHEBI:1",
        "end_id": "HMDB:1",
        "symmetric": True,
    }

    with pytest.raises(RuntimeError, match="is missing"):
        adapter.apply_curation_snapshots({
            METABOLITE_RECORD_PROPERTIES: curation_snapshot(
                METABOLITE_RECORD_PROPERTIES, property_operation
            ),
            METABOLITE_EQUIVALENCE_EDGES: curation_snapshot(
                METABOLITE_EQUIVALENCE_EDGES, edge_operation
            ),
        })

    assert not any("REPLACE @target_key" in call["query"] for call in db.aql.calls)
    assert db.edge_collection.deleted == []


def test_apply_curations_aborts_transaction_when_a_later_mutation_fails():
    db = CurationDb(
        [{"_key": "node-1", "id": "KEGG.COMPOUND:C00001"}],
        fail_on_update_number=2,
    )
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.database_name = "metabolite_harmonization"
    adapter._collection_schemas = {
        "MetaboliteIdentifier": {"fields": {"is_generic_structure": "bool"}},
    }
    adapter.get_db = lambda: db
    operations = [
        {
                "action": "set_properties",
                "target": {
                    "kind": "node",
                    "curation_set": "metabolite_harmonization",
                    "model_type": "MetaboliteIdentifier",
                    "id": identifier,
                },
                "decisions": [{
                    "path": ["is_generic_structure"], "mode": "set", "value": value,
                    "observed_value": None, "observed_exists": False,
                }],
                "note": "Classify generic structure",
            }
        for identifier, value in [
            ("KEGG.COMPOUND:C00001", True),
            ("KEGG.COMPOUND:C00002", False),
        ]
    ]
    snapshot = SimpleNamespace(
        active_operations=[],
        active_record_property_decisions=[
            record_property_decisions_from_operation(
                METABOLITE_RECORD_PROPERTIES,
                operation,
                batch_id="batch-1",
                published_at="2026-09-24T12:00:00Z",
                published_by=None,
            )[0]
            for operation in operations
        ],
        metadata=lambda: {"curation_type": METABOLITE_RECORD_PROPERTIES},
    )

    with pytest.raises(RuntimeError, match="simulated mutation failure"):
        adapter.apply_curation_snapshots({METABOLITE_RECORD_PROPERTIES: snapshot})

    assert db.aborted is True
    assert db.committed is False


def test_node_xrefs_use_array_member_index():
    class Collection:
        def __init__(self):
            self.created = []

        def indexes(self):
            return [{"fields": ["xref"]}]

        def add_hash_index(self, **kwargs):
            self.created.append(("hash", kwargs))

        def add_persistent_index(self, **kwargs):
            self.created.append(("persistent", kwargs))

    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    collection = Collection()

    adapter.create_indexes(Protein, collection)

    assert ("persistent", {"fields": ["xref[*]"], "sparse": True}) in collection.created
    assert ("persistent", {"fields": ["sources[*]"], "sparse": True}) in collection.created
    assert not any(kind == "hash" and call["fields"] == ["xref[*]"] for kind, call in collection.created)


def test_edge_index_creation_ignores_unresolved_endpoint_annotation():
    class Collection:
        def __init__(self):
            self.created = []

        def indexes(self):
            return []

        def add_persistent_index(self, *, fields, sparse):
            self.created.append((tuple(fields), sparse))

    collection = Collection()
    ArangoOutputAdapter.__new__(ArangoOutputAdapter).create_indexes(
        ProteinPathwayEdge, collection
    )
    assert (("sources[*]",), True) in collection.created


def test_marked_list_fields_expand_once_and_existing_array_index_is_reused():
    @dataclass
    @indexed(fields=["tags", "label"])
    @facets(category_fields=["tags"], numeric_fields=["scores"])
    class IndexedSample:
        tags: List[str] = field(default_factory=list)
        scores: Optional[List[int]] = field(default_factory=list)
        label: str = ""

    class Collection:
        def __init__(self):
            self.created = []

        def indexes(self):
            return [{"fields": ["tags[*]"]}]

        def add_hash_index(self, **kwargs):
            self.created.append(("hash", kwargs))

        def add_persistent_index(self, **kwargs):
            self.created.append(("persistent", kwargs))

    collection = Collection()
    ArangoOutputAdapter.__new__(ArangoOutputAdapter).create_indexes(IndexedSample, collection)

    assert collection.created == [
        ("hash", {"fields": ["label"], "sparse": True}),
        ("persistent", {"fields": ["scores[*]"], "sparse": True}),
    ]


def test_unmatched_diagnostics_keep_raw_id_and_role(monkeypatch):
    calls = []
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter._build_diagnostics_collection = lambda: None
    adapter.get_db = lambda: SimpleNamespace(aql=SimpleNamespace(
        execute=lambda query, **kwargs: calls.append((query, kwargs))
    ))

    adapter.record_unmatched_ids(
        "pharos.yaml", "input:ExampleAdapter", "input",
        [{"node_type": "Protein", "source_id": "UniProtKB:P12345", "endpoint_role": "start", "occurrences": 3,
          "resolver_outcome": "allowed"}],
    )

    record = calls[0][1]["bind_vars"]["issues"][0]
    assert record["source_id"] == "UniProtKB:P12345"
    assert record["endpoint_role"] == "start"
    assert record["occurrences"] == 3
    assert record["adapter"] == "input:ExampleAdapter"
    assert record["resolver_outcome"] == "allowed"
    assert "OLD.occurrences + issue.occurrences" in calls[0][0]


def test_id_coverage_records_canonical_targets_and_checks_their_presence():
    calls = []
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter._build_diagnostics_collection = lambda: None

    issues = [
        {"_key": "mapped", "targets": [{"node_type": "Gene", "id": "IFXGene:1",
                                         "handle": "Gene/IFXGene:1"}]},
        {"_key": "skipped", "targets": []},
    ]

    class Aql:
        def execute(self, query, bind_vars=None, **kwargs):
            calls.append((query, bind_vars))
            if "RETURN KEEP(d" in query:
                return issues
            if "DOCUMENT(handle)" in query:
                return [{"handle": handle, "present": True} for handle in bind_vars["handles"]]
            return []

    adapter.get_db = lambda: SimpleNamespace(aql=Aql(), has_collection=lambda name: name == "Gene")
    adapter.record_id_coverage("run.yaml", "input:NCBI", "input", [
        {"node_type": "Gene", "endpoint_role": "node", "source_id": "NCBIGene:1",
         "occurrences": 2, "resolver_outcome": "matched", "targets": [("Gene", "IFXGene:1")]},
    ])
    stored = calls[0][1]["issues"][0]
    assert stored["id_prefix"] == "NCBIGene"
    assert stored["targets"] == [{"node_type": "Gene", "id": "IFXGene:1",
                                  "handle": "Gene/IFXGene:1"}]

    adapter._reconcile_id_coverage_presence("run.yaml")
    assert calls[-1][1]["updates"] == [
        {"_key": "mapped", "final_node_present": True},
        {"_key": "skipped", "final_node_present": False},
    ]


def test_legacy_resume_does_not_claim_complete_id_coverage():
    documents = {"build_diagnostics__run.yaml": {
        "_key": "build_diagnostics__run.yaml", "status": "partial",
    }}

    class Store:
        def get(self, key):
            return documents.get(key)

        def insert(self, doc, overwrite=False):
            documents[doc["_key"]] = doc

        def delete(self, key):
            documents.pop(key, None)

    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter._build_diagnostics_collection = lambda: None
    adapter.get_metadata_store = lambda truncate=False: Store()
    adapter.get_db = lambda: SimpleNamespace(
        has_collection=lambda name: False,
        aql=SimpleNamespace(execute=lambda *args, **kwargs: []),
    )

    adapter.set_build_run_id("run.yaml")
    assert "coverage_schema_version" not in documents["build_diagnostics__run.yaml"]

    documents.pop("build_diagnostics__run.yaml")
    documents["etl_checkpoint__run.yaml"] = {"_key": "etl_checkpoint__run.yaml"}
    adapter.set_build_run_id("run.yaml")
    assert "coverage_schema_version" not in documents["build_diagnostics__run.yaml"]

    adapter.reset_run_state("run.yaml")
    assert documents["build_diagnostics__run.yaml"]["coverage_schema_version"] == 1


def test_unmatched_final_node_presence_checks_graph_after_cleanup():
    updates = []
    issues = [
        {"_key": "one", "node_type": "Protein", "source_id": "UniProtKB:P12345"},
        {"_key": "two", "node_type": "Protein", "source_id": "UniProtKB:ABSENT"},
        {"_key": "three", "node_type": "MissingType", "source_id": "X:1"},
    ]

    class Aql:
        def execute(self, query, bind_vars=None, **kwargs):
            if "RETURN KEEP(d" in query:
                return issues
            if "DOCUMENT(handle)" in query:
                return [
                    {"handle": handle, "present": handle == "Protein/UniProtKB:P12345"}
                    for handle in bind_vars["handles"]
                ]
            updates.extend(bind_vars["updates"])
            return []

    db = SimpleNamespace(aql=Aql(), has_collection=lambda name: name == "Protein")
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.get_db = lambda: db

    adapter._reconcile_unmatched_node_presence("run.yaml")

    assert updates == [
        {"_key": "one", "final_node_present": True},
        {"_key": "two", "final_node_present": False},
        {"_key": "three", "final_node_present": False},
    ]


def test_cleanup_records_deleted_edge_only_after_successful_remove():
    events = []
    edge = {"_key": "edge-1", "_from": "Protein/missing", "_to": "Disease/missing"}

    class Aql:
        def __init__(self):
            self.read_count = 0

        def execute(self, query, **kwargs):
            if "SORT e._key" in query:
                self.read_count += 1
                return [edge] if self.read_count == 1 else []
            if "REMOVE key" in query:
                events.append("remove")
            return []

    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter._build_run_id = "pharos.yaml"
    adapter.get_db = lambda: SimpleNamespace(aql=Aql())
    db = adapter.get_db()
    adapter.get_db = lambda: db
    adapter.get_graph = lambda: SimpleNamespace(edge_definitions=lambda: [{"edge_collection": "ProteinDiseaseEdge"}])
    adapter._get_document_existence_map = lambda db, ids, check_batch_size: {value: False for value in ids}
    adapter._record_dangling_edges = lambda run_id, collection, edges, status: events.append((status, edges))

    adapter.clean_up_dangling_edges(batch_size=10)

    assert events[0][0] == "observed"
    assert events[0][1][0]["missing_from"] is True
    assert events[0][1][0]["missing_to"] is True
    assert events[1] == "remove"
    assert events[2][0] == "deleted"


def test_run_attempts_survive_adapter_checkpoint_updates(monkeypatch):
    documents = {}

    class Store:
        def get(self, key):
            return documents.get(key)

        def insert(self, doc, overwrite=False):
            documents[doc["_key"]] = doc

    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.get_metadata_store = lambda truncate=False: Store()
    adapter._build_diagnostics_collection = lambda: None
    adapter.get_db = lambda: SimpleNamespace(aql=SimpleNamespace(execute=lambda *args, **kwargs: []))
    revisions = iter([
        {"git_commit": "first", "git_dirty": True, "git_changed_files": ["src/a.py"]},
        {"git_commit": "second", "git_dirty": False, "git_changed_files": []},
    ])
    monkeypatch.setattr(
        "src.output_adapters.arango_output_adapter.get_git_metadata",
        lambda: next(revisions),
    )

    adapter.begin_run_attempt("run.yaml", False, "first")
    adapter.mark_adapter_running("run.yaml", "input:Example", 1, 1)
    adapter.mark_adapter_completed("run.yaml", "input:Example", 10, 1, 1)
    adapter.finish_run_attempt("run.yaml", "first", "failed", 5.0, "test failure")
    adapter.begin_run_attempt("run.yaml", True, "second")
    adapter.finish_run_attempt("run.yaml", "second", "completed", 7.0)

    checkpoint = adapter._read_checkpoint_doc("run.yaml")
    assert checkpoint["adapters"]["input:Example"]["status"] == "completed"
    assert [(item["id"], item["status"]) for item in checkpoint["attempts"]] == [
        ("first", "failed"), ("second", "completed"),
    ]
    assert [item["git_info"]["git_commit"] for item in checkpoint["attempts"]] == [
        "first", "second",
    ]
    assert checkpoint["attempts"][0]["git_info"]["git_changed_files"] == ["src/a.py"]
    assert sum(item["elapsed_seconds"] for item in checkpoint["attempts"]) == 12.0


def test_post_stage_preserves_primary_revision_and_records_its_own_checkout():
    primary_revision = {
        "run_id": "primary.yaml", "attempt_id": "primary", "source_yaml": "primary.yaml",
        "started_at": "2026-12-11T10:00:00Z", "resume": False,
        "git_info": {"git_commit": "primary-commit", "git_dirty": False, "git_changed_files": []},
    }
    documents = {
        "etl_metadata": {"value": {
            "git_info": primary_revision["git_info"],
            "code_revisions": [primary_revision],
        }},
        "etl_checkpoint__post.yaml": {"attempts": [{
            "id": "post", "started_at": "2026-12-11T11:00:00Z", "resume": False,
            "git_info": {"git_commit": "post-commit", "git_dirty": True,
                         "git_changed_files": ["src/post.py"]},
        }]},
    }

    class Store:
        def get(self, key):
            return documents.get(key)

        def insert(self, doc, overwrite=False):
            documents[doc["_key"]] = doc

    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter._build_run_id = "post.yaml"
    adapter._resolver_source_yaml = "post.yaml"
    adapter._collection_schemas = {}
    adapter.get_metadata_store = lambda truncate=False: Store()
    adapter.get_metadata = lambda: SimpleNamespace(to_dict=lambda: [])
    adapter.get_etl_metadata = lambda: {
        "git_info": {"git_commit": "post-commit"},
        "resolver_metadata": {}, "registry_datasets": [],
    }
    adapter.get_graph_views_metadata = lambda existing=None: {}

    adapter.do_post_processing(clean_edges=False)

    result = documents["etl_metadata"]["value"]
    assert result["git_info"] == primary_revision["git_info"]
    assert [(entry["run_id"], entry["git_info"]["git_commit"])
            for entry in result["code_revisions"]] == [
        ("primary.yaml", "primary-commit"), ("post.yaml", "post-commit"),
    ]


def test_resume_rejects_live_attempt_and_recovers_stopped_attempt(monkeypatch):
    documents = {}
    class Store:
        def get(self, key):
            return documents.get(key)
        def insert(self, doc, overwrite=False):
            documents[doc["_key"]] = doc

    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.get_metadata_store = lambda truncate=False: Store()
    adapter.begin_run_attempt("run.yaml", False, "first")
    with pytest.raises(RuntimeError, match="still owned by process"):
        adapter.begin_run_attempt("run.yaml", True, "second")
    monkeypatch.setattr("src.output_adapters.arango_output_adapter.os.kill", lambda pid, signal: (_ for _ in ()).throw(ProcessLookupError()))
    adapter.begin_run_attempt("run.yaml", True, "second")
    assert [item["status"] for item in adapter._read_checkpoint_doc("run.yaml")["attempts"]] == [
        "interrupted", "running",
    ]


def test_observed_deleted_edge_is_reconciled_after_failed_status_write():
    calls = []
    issue = {"_key": "issue-1", "edge_collection": "ProteinEdge", "edge_key": "edge-1"}
    class AQL:
        def execute(self, query, **kwargs):
            calls.append((query, kwargs))
            return [issue] if "status == 'observed'" in query else []
    class DB:
        aql = AQL()
        def has_collection(self, name):
            return True
        def collection(self, name):
            return SimpleNamespace(get=lambda key: None)
    adapter = ArangoOutputAdapter.__new__(ArangoOutputAdapter)
    adapter.get_db = lambda: DB()
    adapter._reconcile_observed_dangling_edges("run.yaml")
    assert calls[-1][1]["bind_vars"]["keys"] == ["issue-1"]
    assert "status: 'deleted'" in calls[-1][0]
