from typing import Generator, List, Union

from src.constants import DataSourceName
from src.interfaces.input_adapter import InputAdapter
from src.models.datasource_version_info import DatasourceVersionInfo
from src.models.keyword import ProteinKeywordEdge
from src.models.node import Node, Relationship
from src.models.pathway import ProteinPathwayEdge
from src.models.protein import Protein
from src.shared.uniprot_file_reader import UniProtFileReader
from src.shared.uniprot_parser import UniProtParser
from src.models.disease import Disease, ProteinDiseaseEdge


class ProteinAdapter(InputAdapter, UniProtFileReader):
    version_info: DatasourceVersionInfo

    def get_datasource_name(self) -> DataSourceName:
        return DataSourceName.UniProt

    def get_version(self) -> DatasourceVersionInfo:
        return self.version_info

    def __init__(self, data_source, file_name: str = "uniprot-human.json.gz"):
        file_path = str(data_source.file(file_name))
        UniProtFileReader.__init__(self, file_path=file_path)
        self.version_info = data_source.version_info()

    def get_all(self) -> Generator[List[Union[Node, Relationship]], None, None]:
        self.read_uniprot_file()
        proteins = []
        keywords_by_id = {}
        keyword_edges = []
        pathways_by_id = {}
        pathway_edges = []
        for row in self.raw_entries:
            protein = Protein(id=UniProtParser.get_primary_accession(row),
                              uniprot_id=UniProtParser.get_uniprot_id(row),
                              uniprot_entryType=UniProtParser.get_uniprot_entry_type(row),
                              uniprot_reviewed=UniProtParser.get_uniprot_reviewed(row),
                              uniprot_annotationScore=UniProtParser.get_uniprot_annotation_score(row),
                              description=UniProtParser.get_description(row),
                              uniprot_function=UniProtParser.get_description(row),
                              similarity=UniProtParser.get_similarity(row),
                              sequence=UniProtParser.get_sequence(row),
                              secondary_uniprot_ids=UniProtParser.get_secondary_accessions(row),
                              gene_name=UniProtParser.get_gene_name(row),
                              symbol=UniProtParser.get_primary_symbol(row),
                              name=UniProtParser.get_full_name(row)
                              )
            proteins.append(protein)

            protein_keywords = UniProtParser.get_keywords(row)
            if protein_keywords is not None:
                for keyword_id, keyword in protein_keywords.items():
                    if keyword_id not in keywords_by_id:
                        keywords_by_id[keyword_id] = keyword
                    keyword_edges.append(ProteinKeywordEdge(start_node=protein, end_node=keyword))

            protein_pathways = UniProtParser.get_pathways(row)
            if protein_pathways is not None:
                for pathway_id, pathway in protein_pathways.items():
                    if pathway_id not in pathways_by_id:
                        pathways_by_id[pathway_id] = pathway
                    pathway_edges.append(ProteinPathwayEdge(start_node=protein, end_node=pathway, source='UniProt'))
        yield proteins
        yield list(keywords_by_id.values())
        yield keyword_edges

        yield list(pathways_by_id.values())
        yield pathway_edges

class ProteinDiseaseEdgeAdapter(InputAdapter, UniProtFileReader):
    version_info: DatasourceVersionInfo

    def get_datasource_name(self) -> DataSourceName:
        return DataSourceName.UniProt

    def get_version(self) -> DatasourceVersionInfo:
        return self.version_info

    def __init__(self, data_source, file_name: str = "uniprot-human.json.gz"):
        file_path = str(data_source.file(file_name))
        UniProtFileReader.__init__(self, file_path=file_path)
        self.version_info = data_source.version_info()

    def get_all(self) -> Generator[List[Union[Node, Relationship]], None, None]:
        self.read_uniprot_file()
        diseases_by_id = {}
        protein_disease_edges = []

        for row in self.raw_entries:
            accession = UniProtParser.get_primary_accession(row)
            protein = Protein(id=accession)
            protein_diseases = UniProtParser.get_diseases(row)
            if protein_diseases is None:
                continue

            for disease_id, disease_payload in protein_diseases.items():
                if disease_id not in diseases_by_id:
                    diseases_by_id[disease_id] = disease_payload['disease']
                detail = disease_payload['detail']
                detail.source_subject_id = accession
                detail.subject_type = "protein"
                detail.source_disease_name = disease_payload['disease'].name
                protein_disease_edges.append(
                    ProteinDiseaseEdge(
                        start_node=protein,
                        end_node=Disease(id=disease_id),
                        details=[detail]
                    )
                )

        yield list(diseases_by_id.values())
        yield protein_disease_edges
