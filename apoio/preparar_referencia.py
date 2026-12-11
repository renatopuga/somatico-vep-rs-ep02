"""Uso: python preparar_referencia.py hg38.fa.gz Homo_sapiens.GRCh38.116.gtf.gz referencia
Requer pysam. Mantém coordenadas hg38 e apenas as sequências dos genes da aula (+500 pb).
"""
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path
import pysam

genoma, modelo, destino = sys.argv[1:]
pasta = Path(destino)
pasta.mkdir(exist_ok=True, parents=True)
genes = {"CALR", "ASXL1", "SRSF2", "JAK2", "TET2", "KIT", "NRAS", "MDM4"}
intervalos = defaultdict(list)
vistos = set()
with gzip.open(modelo, "rt") as origem, (pasta / "genes.gtf").open("w") as saida:
    for linha in origem:
        if linha.startswith("#"):
            saida.write(linha)
            continue
        campos = linha.rstrip().split("\t")
        nome = re.search(r'gene_name "([^"]+)"', campos[8])
        if not nome or nome[1] not in genes or not campos[0].isdigit():
            continue
        campos[0] = "chr" + campos[0]
        saida.write("\t".join(campos) + "\n")
        if campos[2] == "gene":
            vistos.add(nome[1])
            intervalos[campos[0]].append((max(0, int(campos[3])-501), int(campos[4])+500))
if vistos != genes:
    raise ValueError(f"Genes ausentes no GTF: {genes - vistos}")

# Uma sequência por cromossomo. N marca posições fora das janelas didáticas.
from itertools import groupby
fasta = pasta / "aula.fa.gz"
with gzip.open(genoma, "rb") as origem, pysam.BGZFile(str(fasta), "wb") as saida:
    grupos = groupby(origem, lambda linha: linha.startswith(b">"))
    for cabecalho, linhas in grupos:
        if not cabecalho:
            continue
        crom = next(linhas)[1:].split()[0].decode()
        _, bases = next(grupos)
        if crom not in intervalos:
            continue
        sequencia = bytearray()
        for linha in bases:
            sequencia.extend(linha.strip())
        janelas = sorted(intervalos[crom])
        fim = max(b for a, b in janelas)
        recorte = bytearray(b"N") * fim
        for a, b in janelas:
            recorte[a:b] = sequencia[a:b]
        saida.write(f">{crom}\n".encode())
        for i in range(0, fim, 4096):
            saida.write(bytes(recorte[i:i+4096]) + b"\n")
pysam.faidx(str(fasta))
