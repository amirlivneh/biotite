import pytest
import requests
import biotite.database.uniprot as uniprot
import biotite.sequence.io.fasta as fasta
from biotite.database import RequestError
from tests.util import cannot_connect_to

UNIPROT_URL = "https://www.uniprot.org/"


@pytest.mark.skipif(cannot_connect_to(UNIPROT_URL), reason="UniProt is not available")
@pytest.mark.parametrize("as_file_like", [False, True])
def test_fetch(as_file_like, tmp_path):
    path = None if as_file_like else tmp_path

    # UniProtKB
    file = uniprot.fetch("P12345", "fasta", path, overwrite=True)
    fasta_file = fasta.FastaFile.read(file)
    prot_seq = fasta.get_sequence(fasta_file)
    assert len(prot_seq) == 430

    # UniRef
    file = uniprot.fetch("UniRef90_P99999", "fasta", path, overwrite=True)
    fasta_file = fasta.FastaFile.read(file)
    prot_seq = fasta.get_sequence(fasta_file)
    assert len(prot_seq) == 105

    # UniParc
    file = uniprot.fetch("UPI000000001F", "fasta", path, overwrite=True)
    fasta_file = fasta.FastaFile.read(file)
    prot_seq = fasta.get_sequence(fasta_file)
    assert len(prot_seq) == 551


@pytest.mark.skipif(cannot_connect_to(UNIPROT_URL), reason="UniProt is not available")
@pytest.mark.parametrize("format", ["fasta", "gff", "txt", "xml", "rdf", "tab"])
def test_fetch_invalid(format, tmp_path):
    with pytest.raises(RequestError):
        uniprot.fetch("xxxx", format, tmp_path, overwrite=True)


def test_fetch_error_status(monkeypatch):
    response = requests.Response()
    response.status_code = 429
    response._content = b"Error messages"
    monkeypatch.setattr(requests.Session, "get", lambda *args: response)
    with pytest.raises(RequestError, match="429"):
        uniprot.fetch("P12345", "fasta")


@pytest.mark.skipif(cannot_connect_to(UNIPROT_URL), reason="UniProt is not available")
def test_search_simple():
    query = uniprot.SimpleQuery("accession", "P12345")
    assert uniprot.search(query) == ["P12345"]


@pytest.mark.skipif(cannot_connect_to(UNIPROT_URL), reason="UniProt is not available")
def test_search_composite():
    query = uniprot.SimpleQuery("accession", "P12345") & uniprot.SimpleQuery(
        "reviewed", "true"
    )
    assert uniprot.search(query) == ["P12345"]
