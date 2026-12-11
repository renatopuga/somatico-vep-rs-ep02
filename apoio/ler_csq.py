"""Uma linha por alelo e consequência. Ordem dos campos lida do cabeçalho VCF."""
from pathlib import Path
from urllib.parse import unquote

import pandas as pd


def ler_csq(arquivo):
    linhas = []
    with Path(arquivo).open() as vcf:
        for linha in vcf:
            if linha.startswith("##INFO=<ID=CSQ,"):
                campos = linha.split("Format: ", 1)[1].split('"', 1)[0].split("|")
            if linha.startswith("#"):
                continue
            crom, pos, _, ref, alt, _, filtro, info, *_ = linha.rstrip().split("\t")
            csq = next((x[4:] for x in info.split(";") if x.startswith("CSQ=")), "")
            for efeito in filter(None, csq.split(",")):
                valores = dict(zip(campos, map(unquote, efeito.split("|"))))
                numero = int(valores["ALLELE_NUM"])
                valores["ALLELE_NUM"] = numero
                linhas.append(dict(valores, CHROM=crom, POS=int(pos), REF=ref,
                                   ALT=alt.split(",")[numero - 1], FILTER=filtro))
    return pd.DataFrame(linhas)
