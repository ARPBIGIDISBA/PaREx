"""Generador de JSON de BLAST (outfmt 15) sintéticos para los tests."""
import json


def hsp(qseq, hseq, midline, bit_score=500.0, query_from=1, gaps=None):
    align_len = len(qseq)
    identity = sum(1 for q, h in zip(qseq, hseq) if q == h)
    if gaps is None:
        gaps = qseq.count("-") + hseq.count("-")
    return {"bit_score": bit_score, "score": int(bit_score * 2), "identity": identity, "align_len": align_len,
            "gaps": gaps, "query_from": query_from, "query_to": query_from + align_len - 1,
            "qseq": qseq, "hseq": hseq, "midline": midline}


def blast_json(path, query_len, hits, program="blastn"):
    """hits: lista de listas de hsps (un elemento por contig)."""
    report = {"program": program, "version": "2.12.0+", "params": {"expect": 10},
              "results": {"bl2seq": [{"query_title": "ref", "query_len": query_len,
                                      "hits": [{"num": i + 1, "hsps": h} for i, h in enumerate(hits)],
                                      "stat": {"eff_space": 0}}]}}
    path.write_text(json.dumps({"BlastOutput2": [{"report": report}]}))
    return str(path)
