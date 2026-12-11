from dataclasses import dataclass, field, asdict
from typing import List, Optional

from src.models.gene import Gene
from src.models.protein import Protein
from src.models.node import Node, Relationship
from src.core.decorators import facets, indexed, search

@dataclass
@facets(category_fields=['rare_disease', 'subsets'], numeric_fields=['novelty'])
@search(text_fields=['name', 'synonyms', 'mondo_description', 'uniprot_description', 'do_description'])
class Disease(Node):
    name: str = None
    type: Optional[str] = None
    novelty: Optional[List[float]] = None
    mondo_description: Optional[str] = None
    do_description: Optional[str] = None
    uniprot_description: Optional[str] = None
    subsets: Optional[List[str]] = None
    synonyms: Optional[List[str]] = None
    comments: Optional[List[str]] = None
    rare_disease: Optional[bool] = None
    gard_type: Optional[str] = None
    disease_harmonizer_payload: Optional[dict[str, str]] = None
    disease_harmonizer_assessment: Optional[dict[str, str]] = None


@dataclass
class DiseaseParentEdge(Relationship):
    start_node: Disease = None
    end_node: Disease = None
    source: str = None
    hierarchy_payload: Optional[dict[str, str]] = None


@dataclass
class MondoDiseaseParentEdge(Relationship):
    start_node: Disease = None
    end_node: Disease = None
    source: str = None


@dataclass
class DODiseaseParentEdge(Relationship):
    start_node: Disease = None
    end_node: Disease = None
    source: str = None

@dataclass
class GeneDiseaseEdge(Relationship):
    start_node: Gene = None
    end_node: Disease = None
    details: List["DiseaseAssociationDetail"] = field(default_factory=list)
    disease_harmonizer_support: Optional[dict[str, str]] = None
    gene_assessments: List[dict] = field(default_factory=list)


@dataclass
class DiseaseAssociationDetail:
    source: str
    source_object_id: Optional[str] = None
    importance: List[float] = field(default_factory=list)
    original_sources: List[str] = field(default_factory=list)
    evidence_terms: List[str] = field(default_factory=list)
    pmids: List[str] = field(default_factory=list)
    evidence_codes: List[str] = field(default_factory=list)
    confidence: Optional[float] = None
    zscore: Optional[float] = None
    url: Optional[str] = None
    drug_name: Optional[str] = None
    via_drug_id: Optional[str] = None
    snomed_id: Optional[str] = None
    doid: Optional[str] = None
    predicate: Optional[str] = None
    negated: Optional[bool] = None
    source_subject_id: Optional[str] = None
    subject_type: Optional[str] = None
    source_protein_id: Optional[str] = None
    disease_mapping_basis: Optional[str] = None
    evidence_type: Optional[str] = None
    evidence_label: Optional[str] = None
    evidence_score: Optional[str] = None
    publications_raw: Optional[str] = None
    assertion_payload: Optional[dict[str, str]] = None
    source_gene_symbol: Optional[str] = None
    source_gene_name: Optional[str] = None
    source_disorder_type: Optional[str] = None
    source_disease_name: Optional[str] = None
    source_gene_references: List[dict[str, str]] = field(default_factory=list)
    source_row_number: Optional[int] = None
    source_disorder_record_id: Optional[str] = None
    source_gene_record_id: Optional[str] = None
    source_association_type_id: Optional[str] = None
    source_moi: Optional[str] = None
    source_sop: Optional[str] = None
    source_classification_date: Optional[str] = None
    source_gcep: Optional[str] = None

    def to_dict(self):
        return asdict(self)

    @classmethod
    def from_dict(cls, data: dict):
        data = dict(data)
        if 'source_id' in data:
            legacy_id = data.pop('source_id')
            if 'source_object_id' in data and data['source_object_id'] != legacy_id:
                raise ValueError('Conflicting source_id and source_object_id in disease association detail')
            data['source_object_id'] = legacy_id
        return cls(**{k: v for k, v in data.items() if k in cls.__dataclass_fields__})


@dataclass
class ProteinDiseaseEdge(Relationship):
    start_node: Protein = None
    end_node: Disease = None
    details: List[DiseaseAssociationDetail] = field(default_factory=list)
    disease_harmonizer_support: Optional[dict[str, str]] = None
    gene_assessments: List[dict] = field(default_factory=list)


@dataclass
class TINXImportanceEdge(Relationship):
    start_node: Protein = None
    end_node: Disease = None
    details: List[DiseaseAssociationDetail] = field(default_factory=list)
