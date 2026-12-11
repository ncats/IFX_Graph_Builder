from src.shared.uniprot_parser import UniProtParser
from src.input_adapters.file_uniprot.protein_adapter import ProteinDiseaseEdgeAdapter


def test_get_full_name_prefers_recommended_name():
    row = {
        "proteinDescription": {
            "recommendedName": {
                "fullName": {"value": "Recommended Name"}
            },
            "submissionNames": [
                {"fullName": {"value": "Submission Name"}}
            ],
        }
    }

    assert UniProtParser.get_full_name(row) == "Recommended Name"


def test_get_full_name_falls_back_to_submission_name():
    row = {
        "proteinDescription": {
            "submissionNames": [
                {"fullName": {"value": "Submission Name"}}
            ]
        }
    }

    assert UniProtParser.get_full_name(row) == "Submission Name"


def test_get_full_name_falls_back_to_alternative_name():
    row = {
        "proteinDescription": {
            "alternativeNames": [
                {"fullName": {"value": "Alternative Name"}}
            ]
        }
    }

    assert UniProtParser.get_full_name(row) == "Alternative Name"


def test_get_full_name_returns_none_when_no_name_fields_present():
    row = {"proteinDescription": {}}

    assert UniProtParser.get_full_name(row) is None


def test_parse_aliases_handles_missing_recommended_name():
    row = {
        "primaryAccession": "P12345",
        "uniProtkbId": "ABC_HUMAN",
        "proteinDescription": {
            "submissionNames": [
                {"fullName": {"value": "Submission Name"}}
            ]
        },
    }

    aliases = UniProtParser.parse_aliases(row)
    alias_pairs = {(a.type, a.term) for a in aliases}

    assert ("full name", "Submission Name") in alias_pairs


def test_get_keywords_keeps_uniprot_keyword_accession():
    row = {
        "keywords": [
            {"id": "KW-1185", "category": "Technical term", "name": "Reference proteome"},
            {"id": "KW-0963", "category": "Cellular component", "name": "Cytoplasm"},
        ]
    }

    keywords = UniProtParser.get_keywords(row)

    assert keywords is not None
    reference_proteome = keywords["keyword:uniprot:technical term:reference proteome"]
    assert reference_proteome.source_id == "KW-1185"
    assert reference_proteome.value == "Reference proteome"
    assert reference_proteome.category == "Technical term"


def test_protein_disease_detail_keeps_source_endpoints_and_name():
    adapter = object.__new__(ProteinDiseaseEdgeAdapter)
    adapter.raw_entries = [{
        "primaryAccession": "P12345",
        "comments": [{
            "commentType": "DISEASE",
            "disease": {
                "diseaseCrossReference": {"database": "MIM", "id": "123456"},
                "diseaseId": "Source disease name",
                "description": "Source description",
                "evidences": [{"evidenceCode": "ECO:0000269", "source": "PubMed", "id": "12345"}],
            },
        }],
    }]
    adapter.read_uniprot_file = lambda: None

    diseases, edges = list(adapter.get_all())
    assert diseases[0].id == "OMIM:123456"
    assert diseases[0].uniprot_description == "Source description"
    detail = edges[0].details[0]
    assert detail.source_object_id == "OMIM:123456"
    assert detail.source_disease_name == "Source disease name"
    assert detail.source_subject_id == "UniProtKB:P12345"
    assert detail.subject_type == "protein"
    assert detail.pmids == ["12345"]
