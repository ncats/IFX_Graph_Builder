from sqlalchemy import Column, MetaData, String, Table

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
