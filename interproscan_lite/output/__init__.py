from .gff3writer import write_gff3
from .jsonwriter import write_json, write_jsonl


# format name -> (file extension, writer)
FORMATS = {
    "GFF3": ("gff3", write_gff3),
    "JSON": ("json", write_json),
    "JSONL": ("jsonl", write_jsonl),
}
