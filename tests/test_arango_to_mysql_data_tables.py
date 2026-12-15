from io import BytesIO
from types import SimpleNamespace

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from sqlalchemy import Column, MetaData, String, Table, create_engine, event, func, select
from sqlalchemy.dialects import mysql

from src.use_cases.arango_to_mysql import ArangoToMySqlConverter


def test_measured_gene_remains_analyte_when_experiment_also_links_to_it():
    schemas = {
        name: {"type": "document", "fields": fields}
        for name, fields in {
            "Dataset": {"file_reference": "str"},
            "StatsResult": {"file_reference": "str"},
            "Experiment": {},
            "Biosample": {},
            "Project": {},
            "MeasuredGene": {},
            "RunBiosample": {},
            "Person": {},
        }.items()
    }

    def edge(name, source, target):
        schemas[name] = {
            "type": "edge",
            "from_collections": [source],
            "to_collections": [target],
        }

    edge("ExperimentMeasuredGeneEdge", "Experiment", "MeasuredGene")
    edge("BiosampleRunBiosampleEdge", "Biosample", "RunBiosample")
    edge("DatasetGeneEdge", "Dataset", "MeasuredGene")
    edge("DatasetRunBiosampleEdge", "Dataset", "RunBiosample")
    edge("StatsResultGeneEdge", "StatsResult", "MeasuredGene")
    edge("ProjectPersonEdge", "Project", "Person")
    edge("ExperimentPersonEdge", "Experiment", "Person")
    edge("StatsResultPersonEdge", "StatsResult", "Person")

    converter = object.__new__(ArangoToMySqlConverter)
    implicit_edges, configs = converter._plan_data_tables(schemas)
    configs_by_name = {config["table_name"]: config for config in configs}

    assert set(configs_by_name) == {
        "measured_gene_dataset__data",
        "measured_gene_stats_result__data",
    }
    assert configs_by_name["measured_gene_dataset__data"]["sample"]["table"] == "run_biosample"
    assert configs_by_name["measured_gene_stats_result__data"]["sample"] is None
    assert implicit_edges == {
        "DatasetGeneEdge", "DatasetRunBiosampleEdge", "StatsResultGeneEdge"
    }

    converter.sa_metadata = MetaData()
    for name in ("dataset", "stats_result", "measured_gene", "run_biosample"):
        Table(name, converter.sa_metadata, Column("id", String(255), primary_key=True))
    dataset_table = converter._create_data_table(configs_by_name["measured_gene_dataset__data"])
    stats_table = converter._create_data_table(configs_by_name["measured_gene_stats_result__data"])
    assert {"dataset_id", "measured_gene_id", "run_biosample_id", "value"} == set(dataset_table.c.keys())
    assert {"stats_result_id", "measured_gene_id", "column_name", "value"} == set(stats_table.c.keys())
    assert dataset_table.c.value.type.compile(dialect=mysql.dialect()) == "DOUBLE"


def _matrix_converter_and_table(*, has_edges=True, parquet_error=None, rows=2):
    converter = object.__new__(ArangoToMySqlConverter)
    converter.sa_metadata = MetaData()
    for name in ("dataset", "measured_gene", "run_biosample"):
        Table(name, converter.sa_metadata, Column("id", String(255), primary_key=True))
    config = {
        "table_name": "measured_gene_dataset__data",
        "parent_collection": "Dataset", "parent_table": "dataset",
        "analyte": {"table": "measured_gene", "edge": "DatasetGeneEdge"},
        "sample": {"table": "run_biosample"},
    }
    table = converter._create_data_table(config)

    class FakeDb:
        def has_collection(self, name):
            return True

        class Aql:
            def execute(self, query):
                if "RETURN DISTINCT e.start_id" in query:
                    return ["D1"] if has_edges else []
                return [{"id": "D1", "file_reference": "s3://bucket/matrix.parquet"}]

        aql = Aql()

    converter.get_db = lambda: FakeDb()
    if parquet_error:
        def fail_fetch(file_ref):
            raise parquet_error
        converter._get_parquet_buffer = fail_fetch
    else:
        frame = pd.DataFrame(
            {"S1": [1.123456789123456] * rows, "S2": [None] * rows},
            index=pd.Index([f"G{i}" for i in range(rows)], name="gene_id"),
        )
        buf = BytesIO()
        pq.write_table(pa.Table.from_pandas(frame), buf)
        converter._get_parquet_buffer = lambda file_ref: BytesIO(buf.getvalue())
    return converter, table, config


def test_matrix_conversion_uses_bounded_inserts_and_preserves_double_values(capsys):
    converter, table, config = _matrix_converter_and_table(rows=10001)
    engine = create_engine("sqlite:///:memory:")
    converter.sa_metadata.create_all(engine)
    batch_sizes = []

    @event.listens_for(engine, "before_cursor_execute")
    def record_batch(conn, cursor, statement, parameters, context, executemany):
        if statement.startswith("INSERT INTO measured_gene_dataset__data"):
            batch_sizes.append(len(parameters) if executemany else 1)

    converter._melt_parquet_data(engine, {table.name: (table, config)})

    with engine.connect() as conn:
        assert conn.scalar(select(func.count()).select_from(table)) == 20002
        value = conn.scalar(select(table.c.value).where(table.c.measured_gene_id == "G0", table.c.run_biosample_id == "S1"))
        missing = conn.scalar(select(table.c.value).where(table.c.measured_gene_id == "G0", table.c.run_biosample_id == "S2"))
    assert value == 1.123456789123456
    assert missing is None
    assert max(batch_sizes) <= 10000
    output = capsys.readouterr().out
    assert "loading Dataset D1 (10001 rows x 2 columns, 20002 values)" in output
    assert "committing 20002 values from D1" in output
    assert "committed 20002 values from D1" in output


def test_matrix_conversion_identifies_commit_failure_without_hiding_cause(capsys):
    converter, table, config = _matrix_converter_and_table()
    engine = create_engine("sqlite:///:memory:")
    converter.sa_metadata.create_all(engine)

    @event.listens_for(engine, "commit")
    def fail_commit(_conn):
        raise RuntimeError("connection lost during commit")

    with pytest.raises(RuntimeError, match="connection lost during commit"):
        converter._melt_parquet_data(engine, {table.name: (table, config)})

    output = capsys.readouterr().out
    assert "committing 4 values from D1" in output
    assert "failed while committing D1 after 4/4 values" in output
    assert "commit outcome unknown" in output
    assert "committed 4 values from D1" not in output


def test_matrix_conversion_fails_when_analyte_edges_are_missing():
    converter, table, config = _matrix_converter_and_table(has_edges=False)
    with pytest.raises(ValueError, match="no analyte edges"):
        converter._melt_parquet_data(create_engine("sqlite:///:memory:"), {table.name: (table, config)})


def test_matrix_conversion_fails_when_required_parquet_is_unavailable():
    converter, table, config = _matrix_converter_and_table(parquet_error=FileNotFoundError("missing"))
    with pytest.raises(RuntimeError, match="Could not fetch required parquet") as exc:
        converter._melt_parquet_data(create_engine("sqlite:///:memory:"), {table.name: (table, config)})
    assert isinstance(exc.value.__cause__, FileNotFoundError)


def test_conversion_preflights_before_recreating_mysql():
    converter = object.__new__(ArangoToMySqlConverter)
    converter.sa_metadata = MetaData()
    converter._read_schemas = lambda: {"Dataset": {"type": "document", "fields": {"id": "str"}}}
    converter._plan_data_tables = lambda schemas: (set(), [])
    def fail_preflight(schemas, configs):
        raise RuntimeError("required object is unavailable")
    converter._preflight_required_objects = fail_preflight
    recreate_calls = []
    converter.mysql = SimpleNamespace(recreate_mysql_db=lambda name: recreate_calls.append(name))
    converter.mysql_db_name = "omicsdb_dev2"

    with pytest.raises(RuntimeError, match="required object is unavailable"):
        converter.convert()
    assert recreate_calls == []
