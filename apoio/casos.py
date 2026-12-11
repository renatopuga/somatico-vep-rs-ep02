"""Baixa VCFs públicos, recorta alelos da aula e lê o FORMAT do par."""
from pathlib import Path
import gzip
from urllib.request import urlretrieve

import pandas as pd

COMMIT = "b514d68a953787d595e5b9b672c090bd08349fb5"
BASE = f"https://raw.githubusercontent.com/renatopuga/lmabrasil-hg38/{COMMIT}/"


def baixar_vcf(caso, caminho):
    destino = Path("trabalho/fontes") / caso / Path(caminho).name
    destino.parent.mkdir(parents=True, exist_ok=True)
    if not destino.exists():
        temporario = destino.with_name(destino.name + ".part")
        urlretrieve(BASE + caminho, temporario)
        temporario.replace(destino)
    return destino


def recortar_vcf(arquivo, alvos, tumor, normal):
    """Usa correspondência inteira de CHROM, POS, REF e ALT, sem alterar o FORMAT."""
    chaves = set(alvos[["CHROM", "POS", "REF", "ALT"]].itertuples(index=False, name=None))
    abrir = gzip.open if arquivo.suffix == ".gz" else open
    definicoes, registros = [], []
    cabecalho = None
    with abrir(arquivo, "rt") as vcf:
        for linha in vcf:
            if linha.startswith(("##FORMAT=", "##FILTER=")):
                definicoes.append(linha)
            if linha.startswith("#CHROM"):
                cabecalho = linha
                continue
            if linha.startswith("#"):
                continue
            colunas = linha.rstrip("\n").split("\t")
            chave = (colunas[0], int(colunas[1]), colunas[3], colunas[4])
            if chave in chaves:
                colunas[7] = "."  # Reset do INFO, inclusive do CSQ anterior de WP048.
                registros.append(colunas)
    if cabecalho is None:
        raise ValueError("VCF sem cabeçalho #CHROM")
    if set(cabecalho.rstrip().split("\t")[9:]) != {tumor, normal}:
        raise ValueError(f"Par esperado: {tumor}/{normal}")
    confirmadas = {(r[0], int(r[1]), r[3], r[4]) for r in registros}
    if confirmadas != chaves or len(registros) != len(chaves):
        raise ValueError(f"Confira os alvos de {tumor}: {chaves - confirmadas}")
    destino = Path(f"trabalho/{tumor}.vcf")
    destino.parent.mkdir(parents=True, exist_ok=True)
    cromossomos = list(dict.fromkeys(r[0] for r in registros))
    with destino.open("w") as saida:
        saida.write(
            f"##fileformat=VCFv4.2\n##reference=GRCh38\n"
            f"##tumor_sample={tumor}\n##normal_sample={normal}\n"
        )
        for cromossomo in cromossomos:
            saida.write(f"##contig=<ID={cromossomo}>\n")
        saida.writelines(definicoes)
        saida.write(cabecalho)
        for registro in registros:
            saida.write("\t".join(registro) + "\n")
    return destino


def tabela_leituras(arquivo, tumor, normal):
    linhas = []
    with arquivo.open() as vcf:
        for linha in vcf:
            if linha.startswith("#CHROM"):
                nomes = linha.rstrip().split("\t")
            if linha.startswith("#"):
                continue
            c = linha.rstrip().split("\t")
            formato = c[8].split(":")
            campos_tumor = dict(zip(formato, c[nomes.index(tumor)].split(":")))
            campos_normal = dict(zip(formato, c[nomes.index(normal)].split(":")))
            for i, alt in enumerate(c[4].split(","), start=1):
                registro = dict(tumor=tumor, normal=normal, CHROM=c[0], POS=int(c[1]),
                                REF=c[3], ALT=alt, ALLELE_NUM=i, filtro=c[6])
                for sufixo, campos in [("tumor", campos_tumor), ("normal", campos_normal)]:
                    for campo in ["GT", "DP", "AD", "AF"]:
                        registro[f"{campo}_{sufixo}"] = campos.get(campo, ".")
                    ad = campos.get("AD", ".").split(",")
                    if len(ad) > i and all(n.isdigit() for n in ad):
                        valores = list(map(int, ad))
                        if sum(valores):
                            registro[f"VAF_{sufixo}_pct"] = round(100 * valores[i] / sum(valores), 1)
                linhas.append(registro)
    return pd.DataFrame(linhas)
