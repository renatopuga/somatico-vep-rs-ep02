# Anotação somática · EP02

Aula prática de VEP-rs e CIViC. O dado de partida é o VCF público de um par tumor–normal do [LMA Brasil hg38](https://github.com/renatopuga/lmabrasil-hg38/tree/b514d68a953787d595e5b9b672c090bd08349fb5). A pergunta que guia a aula é: quais dados sustentam um achado e em que contexto a evidência publicada ajuda a interpretá-lo?

## Agenda de 8 horas

| **Em sala**                                              |
|---|
| Pergunta biológica, hipótese e desenho tumor–normal      |
| Colab, arquivo de origem, cabeçalho, recorte e contagens |
| Pausa                                                    |
| VEP-rs, referência, CSQ, transcritos e VAF               |
| Intervalo                                                |
| CIViC, busca, leitura de EIDs e discussão de KIT         |
| Pausa                                                    |
| Estações em paralelo, duas rodadas de 20 min e discussão |
| Colab final, revisão por outra dupla e fechamento        |

## 1. Abrir no Google Colab

Escolha CPU. Você pode abrir o notebook [Aula_EP02.ipynb](Aula_EP02.ipynb) ou copiar estas células para um notebook novo.

```python
!git clone https://github.com/renatopuga/somatico-vep-rs-ep02.git
%cd /content/somatico-vep-rs-ep02
import sys
from pathlib import Path
sys.path.insert(0, str(Path.cwd()))
```

| Parâmetro | O que faz |
|---|---|
| `zip_aula` | Caminho do ZIP. Troque se você salvou em outro lugar. |
| `unzip -nq` | Extrai, preserva arquivos já presentes e reduz a saída. |
| `-d` | Define a pasta de destino. |
| `%cd` | Mantém a pasta para as próximas células. |
| `sys.path.insert` | Inclui a pasta da aula na busca dos módulos Python em `apoio/`. |

Se salvou o ZIP no Drive, rode a célula opcional abaixo e ajuste `zip_aula`, por exemplo para `/content/drive/MyDrive/somatico-vep-rs-ep02.zip`.

```python
from google.colab import drive
drive.mount("/content/drive")
```

| Parâmetro | O que faz |
|---|---|
| `"/content/drive"` | Ponto de montagem. A pasta Meu Drive aparece em `MyDrive`. |

## 2. Da amostra pública ao VCF da aula

| Tumor / normal | Arquivo de origem | Loci para investigar |
|---|---|---|
| WP017 / WP018 | VCF após liftOver para GRCh38 | CALR, ASXL1 e MDM4 multialélico |
| WP019 / WP020 | VCF após liftOver para GRCh38 | JAK2 e SRSF2 |
| WP048 / WP049 | VCF filtrado publicado em `vep_output/` | NRAS e JAK2 |
| WP058 / WP059 | VCF após liftOver para GRCh38 | CALR e ASXL1 |
| WP068 / WP069 | VCF após liftOver para GRCh38 | KIT e TET2 |

Os nomes designam as colunas tumor e normal do mesmo VCF. O código do arquivo serve para rastrear a análise. As doenças propostas nos exercícios são hipóteses didáticas. **LiftOver** é a conversão de coordenadas entre montagens. O VCF de WP048 já passou pelo filtro do repositório de origem. Conte os registros somente dentro do recorte que você abriu.

### Ler a lista e escolher um caso

```python
import pandas as pd
from IPython.display import display
from apoio.casos import BASE, baixar_vcf, recortar_vcf, tabela_leituras

casos = pd.read_csv("dados/casos.tsv", sep="\t").set_index("tumor")
alvos = pd.read_csv("dados/alvos.tsv", sep="\t")
caso = "WP017"
display(casos.loc[[caso]])
```

| Elemento | O que faz |
|---|---|
| `sep="\t"` | Indica uma tabela separada por tabulações. |
| `set_index("tumor")` / `loc[[caso]]` | Usa o código do tumor para encontrar a linha do par. |
| `alvos.tsv` | Lista os registros de aula por tumor, cromossomo, posição e alelos. `ALT` com vírgula guarda a lista original inteira. |

```python
normal, caminho = casos.loc[caso, ["normal", "arquivo"]]
fonte = baixar_vcf(caso, caminho)
print(BASE + caminho)
```

| Elemento | O que faz |
|---|---|
| `normal` | Código da amostra pareada que será conferida no cabeçalho. |
| `caminho` | Caminho relativo ao repositório público. |
| `baixar_vcf(caso, caminho)` | Faz download do GitHub no commit fixado em `BASE` para `trabalho/fontes/`. A URL aparece como saída. |

### Conferir as colunas do VCF de origem

```python
import gzip

abrir = gzip.open if fonte.suffix == ".gz" else open
with abrir(fonte, "rt") as vcf:
    print(next(linha.strip() for linha in vcf if linha.startswith("#CHROM")))
```

| Elemento | O que faz |
|---|---|
| `gzip.open` / `open` | Seleciona a leitura de arquivo compactado ou texto. |
| `"rt"` | Abre para leitura em modo texto. |
| `#CHROM` | Linha com os nomes das colunas, inclusive as amostras depois de FORMAT. |

| Campo do VCF | Dicionário |
|---|---|
| `CHROM`, `POS` | Cromossomo e posição (base 1) na montagem GRCh38. |
| `ID`, `QUAL` | Identificador do registro e qualidade global registrada pelo caller, quando disponíveis. |
| `REF`, `ALT` | Sequência de referência e alternativa. Uma vírgula separa diferentes ALT. |
| `FILTER` | Estado do filtro. `PASS` indica que passou pelos filtros aplicados. `map_qual` pede revisão da qualidade de mapeamento. |
| `INFO` | Atributos do registro. A aula limpa esse campo no recorte e volta a preenchê-lo com a nova anotação. |
| `FORMAT` | Ordem dos campos por amostra, por exemplo `GT:AD:AF:DP`. |
| `GT`, `AD` | Genótipo codificado por índices de alelo e contagens de leituras por alelo. A ordem do AD é REF, ALT1, ALT2 etc. |
| `AF`, `DP` | Fração estimada pelo caller e profundidade registrada. A soma de AD pode diferir de DP. |
| `.` | Valor ausente. Preserve a diferença entre ausente e zero. |

### Recortar os loci sem filtrar por VAF

```python
alvos_do_caso = alvos.loc[alvos["tumor"] == caso]
recorte = recortar_vcf(fonte, alvos_do_caso, caso, normal)
print(recorte)
```

| Elemento | O que faz |
|---|---|
| `alvos_do_caso` | Seleciona as linhas de `alvos.tsv` do caso escolhido. |
| `recortar_vcf` | Lê o VCF público, exige correspondência de `CHROM/POS/REF/ALT` e verifica que cada alvo ocorre uma vez e que o cabeçalho tem o par esperado. |
| `trabalho/{caso}.vcf` | O recorte mantém os alelos, as colunas de amostra, o FORMAT, os filtros e as definições pertinentes. Reconstrói o cabeçalho didático em GRCh38 e limpa INFO, inclusive o CSQ antigo presente no caso WP048. |

O código está em [apoio/casos.py](apoio/casos.py). No recorte, a função copia cada registro da origem e apenas substitui a coluna INFO por `.`. O VCF de origem permanece em `trabalho/fontes/`. A anotação nova vai para outro arquivo.

```python
!grep -F "#CHROM" {recorte}
leituras = tabela_leituras(recorte, caso, normal)
display(leituras[["CHROM", "POS", "ALT", "filtro", "AD_tumor", "AD_normal"]])
```

| Elemento | O que faz |
|---|---|
| `grep -F` | Procura texto literal. Aqui mostra o cabeçalho do recorte. |
| `tabela_leituras` | Localiza tumor e normal pelo nome, interpreta o FORMAT pelo registro e cria uma linha por ALT. |
| `VAF_*_pct` | Calcula 100 × AD do ALT ÷ soma de AD para o par. Em multialélicos, todos os alelos entram no denominador. AD ausente ou soma zero ficam sem VAF calculada. |

## 3. Anotar e abrir o CSQ

### Instalar e preparar o cache

```bash
%%bash
bash apoio/instalar.sh
```

| Elemento | O que faz |
|---|---|
| `%%bash` | Executa toda a célula no Bash. |
| `instalar.sh` | Baixa VEP-rs 1.0.0 para Linux x86_64 do release oficial, verifica SHA-256 e extrai os binários em `trabalho/`. |

A referência curta do pacote preserva as coordenadas GRCh38 e contém as janelas dos genes da aula. O apêndice descreve como reproduzir a referência a partir do FASTA e do GTF públicos.

```bash
%%bash
trabalho/vep-1.0.0-x86_64-unknown-linux-gnu-v2/vep-cache-builder \
  --species homo_sapiens --assembly GRCh38 --release 116 \
  --gtf referencia/genes.gtf --genome-fasta referencia/aula.fa.gz \
  --output-dir trabalho/cache
```

| Parâmetro | O que faz |
|---|---|
| `--species`, `--assembly`, `--release` | Humano, GRCh38 e Ensembl 116. |
| `--gtf` | Arquivo de modelos de genes, transcritos e éxons. |
| `--genome-fasta` | Arquivo com as bases de referência. |
| `--output-dir` | Pasta do cache reutilizável. |

### Anotar o par

```python
import subprocess
subprocess.run(["bash", "apoio/anotar.sh", caso], check=True)
```

| Parâmetro | O que faz |
|---|---|
| `caso` | Define o recorte de entrada e a saída correspondente. |
| `check=True` | Interrompe a célula se o comando falhar. |

O comando em [apoio/anotar.sh](apoio/anotar.sh) está resumido abaixo. O script escreve primeiro em arquivo temporário e, com sucesso, publica a saída em `resultados/{caso}.vep.vcf`.

| Opção do VEP-rs | O que faz |
|---|---|
| `--input_file`, `--output_file` | Lê o recorte e escreve a saída anotada. |
| `--format vcf`, `--vcf` | Entrada e saída em VCF. As consequências aparecem em CSQ. |
| `--offline`, `--json_cache` | Anota com o cache local da aula. |
| `--species`, `--assembly`, `--fasta` | Seleciona espécie, montagem e sequência de referência. |
| `--symbol`, `--hgvs`, `--numbers` | Pede símbolos, descrições HGVS e números de éxon/íntron. |
| `--allele_number` | Identifica o ALT anotado, começando em 1. |
| `--no_stats`, `--force_overwrite` | Dispensa o relatório de estatísticas e permite repetir a gravação temporária. |

### Transformar CSQ em tabela e conferir MANE

```python
from apoio.ler_csq import ler_csq

mane = pd.read_csv("dados/mane.tsv", sep="\t")
csq = ler_csq(f"resultados/{caso}.vep.vcf")
display(csq[["SYMBOL", "ALT", "ALLELE_NUM", "HGVSc", "HGVSp"]].head())
```

| Elemento | O que faz |
|---|---|
| `CSQ` | Campo com consequências por ALT e transcrito. A ordem dos campos vem no próprio cabeçalho. |
| `SYMBOL`, `ALLELE_NUM` | Símbolo do gene e número do ALT. |
| `HGVSc`, `HGVSp` | Descrição na sequência codificante e mudança prevista na proteína. Guarde o identificador de referência com versão. |
| `Consequence`, `EXON` | Termo do efeito e posição do éxon no transcrito. |
| `MANE Select` | Correspondência entre um transcrito Ensembl e um RefSeq equivalentes para o gene. |
| `ler_csq`, `head()` | Abre as consequências em tabela e exibe as primeiras cinco linhas. |

```python
def selecionar_mane(tabela):
    tabela = tabela.assign(Ensembl_nuc=tabela["HGVSc"].str.split(":").str[0])
    anotadas = tabela.merge(mane, on="Ensembl_nuc", how="left")
    return anotadas.loc[anotadas["MANE_status"] == "MANE Select"]

def ver_vep(caso):
    select = selecionar_mane(ler_csq(f"resultados/{caso}.vep.vcf"))
    display(select[["SYMBOL", "POS", "ALT", "FILTER", "RefSeq_nuc", "EXON",
                    "HGVSc", "HGVSp", "Consequence"]])

ver_vep(caso)
```

| Elemento | O que faz |
|---|---|
| `str.split(":").str[0]` | Obtém o transcrito versionado antes dos dois-pontos do HGVSc. |
| `merge(..., how="left")` | Cruza com MANE pelo identificador versionado, preservando o CSQ antes da seleção. |
| `loc[...] == "MANE Select"` | Exibe os transcritos correspondentes. Para variantes sem essa linha, abra o CSQ completo. |

### Preparar os pares que você vai comparar

Na aula, a lista abaixo habilita todos os exercícios. Para o trabalho final, troque para uma lista com só o seu caso. Use duas ou mais amostras na lista apenas se a pergunta do exercício exigir comparação.

```python
selecionados = ["WP017", "WP019", "WP048", "WP058", "WP068"]
```

| Parâmetro | O que faz |
|---|---|
| `selecionados` | Define quais VCFs o notebook vai baixar, recortar, anotar e resumir. |

```python
quadros = []
for tumor in selecionados:
    normal, caminho = casos.loc[tumor, ["normal", "arquivo"]]
    origem = baixar_vcf(tumor, caminho)
    recorte_do_par = recortar_vcf(origem, alvos.loc[alvos["tumor"] == tumor], tumor, normal)
    subprocess.run(["bash", "apoio/anotar.sh", tumor], check=True)
    quadros.append(tabela_leituras(recorte_do_par, tumor, normal))

contagens = pd.concat(quadros, ignore_index=True)
```

| Elemento | O que faz |
|---|---|
| `for tumor in selecionados` | Repete os mesmos passos demonstrados para um par. |
| `quadros.append` / `pd.concat` | Guarda a tabela de cada par e empilha os resultados. |

```python
chave = ["tumor", "CHROM", "POS", "REF", "ALT", "ALLELE_NUM"]
anotacoes = [selecionar_mane(ler_csq(f"resultados/{t}.vep.vcf")).assign(tumor=t)
             for t in selecionados]
efeitos = pd.concat(anotacoes).rename(columns={"SYMBOL": "gene"})
variantes = contagens.merge(efeitos[chave + ["gene", "HGVSc", "HGVSp"]], on=chave, how="left")
variantes.to_csv("resultados/variantes.tsv", sep="\t", index=False)
display(variantes[["tumor", "gene", "filtro", "AD_tumor", "AD_normal", "VAF_tumor_pct"]])
```

| Elemento | O que faz |
|---|---|
| `chave` | Liga as leituras à anotação do mesmo par e alelo. |
| `rename`, `merge` | Traz gene e HGVS à tabela de leituras. Um alelo pode ter mais de uma anotação. |
| `to_csv(..., sep="\t", index=False)` | Grava arquivo tabulado com resultados, sem a coluna de índice do pandas. |

## 4. Do VEP-rs para o CIViC

A edição mensal de 1º de dezembro de 2026 do CIViC inclui 5.030 evidências aceitas. A aula usa uma cópia dessa edição para que todas as duplas trabalhem com os mesmos EIDs.

Vamos começar por `KIT` no resultado de WP068. O `HGVSp` traz `p.Asp816Val`. Para buscar no CIViC, use **KIT D816V**. Confira se o perfil encontrado pede esse alelo sozinho ou uma combinação de alterações.

```python
import re

evidencias = pd.read_csv("dados/civic.tsv", sep="\t", keep_default_na=False)
perfis = evidencias["molecular_profile"].str.replace(r"\s+", " ", regex=True)
perfis = perfis.str.strip().str.casefold()


def ver_civic(perfil, *, exato=False):
    termo = " ".join(perfil.split()).casefold()
    if not termo:
        raise ValueError("Informe um gene ou perfil do CIViC.")

    if exato:
        filtro = perfis.eq(termo)
    else:
        filtro = perfis.str.contains(rf"(?<!\w){re.escape(termo)}(?!\w)", na=False)

    itens = evidencias.loc[filtro]
    print(f"{perfil} | Itens encontrados: {len(itens)}")
    display(itens[["evidence_id", "molecular_profile", "disease", "evidence_type",
                   "evidence_level", "evidence_direction", "significance", "therapies",
                   "rating", "evidence_status", "citation_id", "evidence_civic_url"]])


ver_civic("KIT D816V", exato=True)
```

| Comando ou parâmetro | O que faz |
|---|---|
| `dados/civic.tsv` | Todas as evidências clínicas aceitas incluídas na edição mensal usada na aula. |
| `perfil` | Símbolo do gene ou nome do perfil molecular. A busca ignora caixa e espaços repetidos. |
| `ver_civic("CALR")` | Busca o termo inteiro nos nomes dos perfis e mostra o perfil associado a cada EID. |
| `ver_civic("CALR Exon 9 Frameshift", exato=True)` | Exige o nome completo do perfil e seleciona os EIDs dessa classe. |

### Leia um EID de cada vez

Na tabela de KIT, abra o [EID 1725](https://civicdb.org/links/evidence_items/1725). Compare com o [EID 26](https://civicdb.org/links/evidence_items/26). O perfil é o mesmo. Marque onde a doença e a pergunta mudam.

| Campo no CIViC | O que você confere |
|---|---|
| **Molecular Profile** | Gene e alteração exata, classe de variantes ou combinação. No perfil combinado, confira todos os componentes. |
| **Disease** | Doença ou subtipo a que o estudo se refere. |
| **Evidence Type** | Pergunta preditiva (resposta), diagnóstica, prognóstica, predisponente, oncogênica ou funcional. |
| **Evidence Level** | A: associação validada. B: evidência clínica. C: estudo de caso. D: evidência pré-clínica. E: associação inferencial. |
| **Evidence Direction / Significance** | A direção indica se a fonte sustenta a associação descrita. A significância especifica o efeito, como sensibilidade ou resistência para evidência preditiva. |
| **Therapy** | Agente ou combinação estudada. Confira a intervenção e o contexto na fonte. |
| **Trust Rating / Status** | O rating, em estrelas, é a avaliação de confiança no item. O status informa a etapa editorial, como `accepted`. |
| **Variant Origin** | Origem atribuída à alteração no estudo. Confira no site. |
| **Source / EID** | PubMed, resumo de congresso ou outra fonte do registro. Guarde o EID e o identificador da publicação. |
| **Assertion / AID** | Síntese de EIDs para um perfil, uma doença e um contexto. Confira a diretriz e a classificação registradas quando houver uma Assertion aplicável. |

**Como fechar a ficha.** Primeiro confirme o alelo e a qualidade da chamada. Depois registre o EID e o contexto em que ele se aplica. No site, abra a página do perfil e procure a Assertion do mesmo contexto. Se encontrar, anote o **AID**, a diretriz e a classificação. Se a busca ficar sem Assertion aplicável, registre o EID e a pendência. O nível A–E descreve a evidência de um item. Um tier AMP/ASCO/CAP, quando aplicável, exige avaliação segundo a diretriz para aquele contexto.

**Exemplo de resposta.** “KIT p.Asp816Val tem evidência preditiva no EID 1725 para mastocitose sistêmica com midostaurina. O EID 26 trata de prognóstico em LMA. Para decidir qual registro é pertinente, preciso saber a doença em discussão e qual é a pergunta clínica.”

> **Dica de busca.** Se a consulta mostrar zero, registre o termo usado e confira a grafia, os aliases e o perfil atualizado no CIViC. Para um perfil de classe, confira quais alterações entram na definição. [Browse no CIViC](https://civicdb.org/)

Para conferir os campos na fonte, abra a [documentação de Evidence Items](https://docs.civicdb.org/en/latest/model/evidence/overview.html), [Evidence Levels](https://docs.civicdb.org/en/latest/model/evidence/level.html) e [Assertions](https://docs.civicdb.org/en/latest/model/assertions/overview.html).

## 5. Exercícios por par

**20 minutos por exercício.** As duplas recebem estações diferentes e discutem os resultados em conjunto. Use os primeiros 5 para localizar o dado, 10 para comparar e os últimos 5 para explicar ao colega. Os contextos clínicos propostos são hipóteses para discussão. Use os códigos de amostra só para localizar os arquivos da aula.

Para a parte de leitura, abra `AD` nesta ordem: primeiro REF, depois cada ALT, conforme a ordem no VCF. **VAF observada (%) = 100 × AD do ALT ÷ soma de AD**. Compare com o `AF` do caller, que vem como fração. Por exemplo, `0.416` corresponde a `41,6%`.

Use esta célula para as linhas com um REF e um ALT. Troque `"50,10"` pelo AD que você quer calcular.

```python
ad = "50,10"
ref, alt = map(int, ad.split(","))
print(round(100 * alt / (ref + alt), 1), "%")
```

| Comando ou parâmetro | O que faz |
|---|---|
| `ad` | Guarda as duas contagens da linha escolhida na ordem REF, ALT. |
| `ad.split(",")` | Divide o texto na vírgula. |
| `map(int, ...)` | Converte cada parte de texto em número inteiro para fazer a conta. |
| `round(..., 1)` | Arredonda o percentual para uma casa decimal. |

### WP017 / WP018

#### A. CALR é uma SNV ou uma deleção?

1. Rode a célula e ache CALR e ASXL1. Confira o transcrito, o éxon e o efeito.
2. No quadro de leituras, calcule a VAF observada de CALR no tumor e no normal. Compare com `AF_tumor`.
3. Entregue o `HGVSc` de CALR, o tipo de alteração e as contagens usadas.

```python
ver_vep("WP017")
display(variantes.loc[variantes["tumor"] == "WP017", ["gene", "filtro", "AD_tumor", "AD_normal", "AF_tumor"]])
```

| Parâmetro | O que faz |
|---|---|
| `"WP017"` | Seleciona o par WP017/WP018 nas duas tabelas. |
| `gene, filtro, AD_tumor, AD_normal, AF_tumor` | Exibe os campos necessários para comparar as leituras do par com o AF do caller. |

#### B. O perfil de CALR descreve essa deleção?

1. Busque `CALR` e compare os perfis retornados. Em seguida, consulte o perfil **CALR Exon 9 Frameshift**.
2. Use o éxon e o efeito do exercício A. Verifique se o perfil inclui uma classe de variantes ou descreve a deleção de 52 bases individualmente.
3. Registre o perfil, a doença e um EID pertinente que tenha encontrado. Se a busca ficar sem EID aplicável, registre a expressão pesquisada e o resultado.

```python
ver_civic("CALR")
ver_civic("CALR Exon 9 Frameshift", exato=True)
```

### WP019 / WP020

#### A. Duas SNVs, duas anotações

1. Rode a célula e encontre JAK2 e SRSF2. Anote a mudança na proteína para os dois genes.
2. Olhe `AD_tumor` e `AD_normal`. Calcule a VAF observada de JAK2 nos dois lados.
3. Entregue uma linha por variante com gene, `HGVSp` e `FILTER`. Explique o que o normal acrescenta à revisão de JAK2.

```python
ver_vep("WP019")
display(variantes.loc[variantes["tumor"] == "WP019", ["gene", "filtro", "AD_tumor", "AD_normal"]])
```

| Parâmetro | O que faz |
|---|---|
| `"WP019"` | Seleciona o par WP019/WP020 na saída VEP-rs e no resumo de leituras. |
| `gene, filtro, AD_tumor, AD_normal` | Mostra o gene, o filtro da chamada e as contagens para cada lado do par. |

#### B. O EID 19 responde a qual pergunta?

1. Busque JAK2 V617F. Abra o EID 19 e encontre a doença, o tipo de evidência e a terapia estudada.
2. Imagine que a discussão seja sobre mielofibrose. Compare a doença da hipótese com a doença do estudo.
3. Entregue o EID e escreva em que contexto o resultado foi observado. Diga o que precisaria buscar para discutir a hipótese proposta.

```python
ver_civic("JAK2 V617F", exato=True)
```

| Parâmetro | O que faz |
|---|---|
| `"JAK2 V617F"` | Seleciona o perfil que corresponde a `p.Val617Phe`. Abra o EID 19 entre os resultados. |

### WP048 / WP049

#### A. Comparar NRAS e JAK2 no mesmo VCF

1. Rode a célula e encontre os dois `HGVSp`. Confira as contagens do normal.
2. Calcule a VAF observada dos dois alelos no tumor. Ordene do maior para o menor.
3. Entregue a tabela com as duas variantes e diga de qual coluna vieram as contagens. O arquivo usado neste exercício é um recorte de um VCF previamente filtrado.

```python
ver_vep("WP048")
display(variantes.loc[variantes["tumor"] == "WP048", ["gene", "filtro", "AD_tumor", "AD_normal"]])
```

| Parâmetro | O que faz |
|---|---|
| `"WP048"` | Seleciona o par WP048/WP049 e abre as anotações do recorte. |
| `gene, filtro, AD_tumor, AD_normal` | Mostra os campos para ligar o cálculo a cada variante e à qualidade da chamada. |

#### B. O alelo coincide. A doença também?

1. Procure NRAS G13D e abra o EID 21. Leia a doença, o nível e a terapia estudada.
2. Use uma neoplasia mieloide como hipótese de sala. Faça duas colunas: “coincide com o VCF” e “precisa ser conferido para essa hipótese”.
3. Entregue uma frase sobre até onde vai a evidência desse EID e uma pergunta de busca para o contexto mieloide.

```python
ver_civic("NRAS G13D", exato=True)
```

| Parâmetro | O que faz |
|---|---|
| `"NRAS G13D"` | Seleciona o perfil que corresponde a `p.Gly13Asp`. Abra o EID 21 entre os resultados. |

### WP058 / WP059

#### A. Voltar às duas chamadas de CALR

1. Confira no VEP-rs o `HGVSc` de CALR e ASXL1. Compare o filtro de CALR com WP017.
2. Use AD para calcular a VAF de CALR nos dois tumores. Veja se há leituras ALT no normal.
3. Entregue os filtros e uma ação de revisão. Diga o que olharia no BAM/CRAM se ele estivesse disponível.

```python
ver_vep("WP058")
calr = variantes.loc[variantes["gene"] == "CALR"]
display(calr[["tumor", "HGVSc", "filtro", "AD_tumor", "AD_normal"]])
```

| Parâmetro | O que faz |
|---|---|
| `"WP058"` | Abre as consequências do par WP058/WP059. |
| `variantes["gene"] == "CALR"` | Recupera as duas chamadas de CALR que selecionamos para a aula. |
| `tumor, HGVSc, filtro, AD_tumor, AD_normal` | Coloca as duas chamadas lado a lado para conferir a identidade da deleção, o filtro e as leituras. |

#### B. ASXL1 chega à ficha do CIViC?

1. Na primeira tabela do exercício A, volte à linha de ASXL1 e confira `FILTER`. No resumo abaixo, veja AD no normal.
2. Busque **ASXL1** no CIViC. Use `c.1934dup` e `p.Gly646TrpfsTer12` para selecionar o perfil, caso exista. Confira se o resultado é para o alelo, uma classe ou só o gene.
3. Entregue duas frases. Em uma, registre o resultado da busca. Na outra, diga o que precisa ser revisado na chamada antes de usar a evidência no caso.

```python
asxl1 = variantes.loc[(variantes["tumor"] == "WP058") & (variantes["gene"] == "ASXL1")]
display(asxl1[["HGVSc", "HGVSp", "filtro", "AD_tumor", "AD_normal"]])
```

| Parâmetro | O que faz |
|---|---|
| `"WP058"` e `"ASXL1"` | Selecionam a chamada de ASXL1 no par WP058/WP059. `&` exige as duas condições. |
| `HGVSc, HGVSp, filtro, AD_tumor, AD_normal` | Mostra os nomes para a busca no CIViC e os campos para a revisão técnica. |

### WP068 / WP069

#### A. Conferir KIT e TET2 no tumor e no normal

1. Localize as consequências de KIT e TET2. Anote os dois `HGVSp`.
2. Calcule a VAF de ambos no tumor e no normal. Qual deles tem mais leituras ALT no normal deste recorte?
3. Entregue as quatro VAFs e indique qual achado você usará para testar uma busca exata no CIViC.

```python
ver_vep("WP068")
display(variantes.loc[variantes["tumor"] == "WP068", ["gene", "filtro", "AD_tumor", "AD_normal"]])
```

| Parâmetro | O que faz |
|---|---|
| `"WP068"` | Seleciona o par WP068/WP069 na saída VEP-rs e no resumo com AD. |
| `gene, filtro, AD_tumor, AD_normal` | Mostra os dados de entrada do cálculo e o filtro de cada chamada. |

#### B. KIT D816V em mastocitose sistêmica e em LMA

1. Rode a busca e compare EID 1725 e EID 26. Anote doença, tipo, nível e significância.
2. Escolha uma hipótese de sala, mastocitose sistêmica ou LMA. No site, procure uma Assertion de KIT D816V para a doença e a pergunta escolhidas.
3. Entregue o EID mais pertinente à hipótese e o AID, caso aplicável. Em uma frase, indique o dado clínico que falta para aplicar a evidência ao caso.

```python
ver_civic("KIT D816V", exato=True)
```

| Parâmetro | O que faz |
|---|---|
| `"KIT D816V"` | Seleciona o perfil que corresponde a `p.Asp816Val` e inclui os EIDs 1725 e 26 entre os resultados. |

## 6. Entrega final em Google Colab

Escolha **um par público** entre WP017/WP018, WP019/WP020, WP048/WP049, WP058/WP059 ou WP068/WP069. Use o notebook da aula como base. Na seção 2, troque `caso`. Na seção 3, deixe só esse código em `selecionados`. Rode tudo em uma sessão nova e salve uma cópia no Drive para enviar o link ao professor.

**Pergunta.** Para uma variante desse par, que conclusão você sustentaria com as leituras e com a literatura? Qual informação mudaria essa conclusão?

1. **Rastreabilidade.** Mostre a URL do VCF no commit, o código do tumor e do normal e o intervalo de trabalho em GRCh38. Descreva o que foi selecionado no recorte.
2. **Evidência da chamada.** Escolha um ALT. Mostre posição, REF, ALT, FILTER, DP e AD do tumor e do normal. Mostre a conta da VAF observada para cada lado.
3. **Anotação.** Mostre o transcrito com versão, a consequência VEP-rs e os campos HGVS disponíveis. Explique a escolha do transcrito ou a ausência de correspondência no recorte MANE.
4. **CIViC.** Escreva sua hipótese de doença e a pergunta clínica. Registre perfil, EID, doença, tipo, nível, direção e fonte. Dê o AID se houver Assertion aplicável. Se a busca ficar sem registro correspondente, anote o termo buscado e qual critério não encontrou.
5. **Fechamento.** Escreva três frases: o que observou, o que a evidência sustenta e qual dado ainda falta. Outra dupla deve conseguir rerodar o notebook e localizar a mesma fonte.

Cada item vale dois pontos. A discussão de uma busca sem evidência aplicável também pode receber pontuação completa se estiver documentada.

## Apêndice: origem e preparação dos recursos

Os cinco VCFs são baixados de um **commit imutável** do repositório `renatopuga/lmabrasil-hg38`. O pacote contém as listas de arquivos e alvos, sem depender de VCFs pré-anotados. Para verificar o recorte, compare o VCF baixado com `trabalho/{caso}.vcf` pelas chaves `CHROM/POS/REF/ALT`, pelo filtro e pelas contagens. O [código de recorte e leituras](apoio/casos.py) documenta todos os campos copiados ou limpos.

### Reconstrução opcional da referência

O ZIP já contém o FASTA e o GTF de aula. Estes comandos são para reproduzir a preparação fora do tempo de bancada. Requerem espaço para o FASTA completo da UCSC e o GTF do Ensembl 116.

```bash
%%bash
wget -c https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz
wget -c https://ftp.ensembl.org/pub/release-116/gtf/homo_sapiens/Homo_sapiens.GRCh38.116.gtf.gz
```

| Parâmetro | O que faz |
|---|---|
| `wget -c` | Baixa os dois recursos e permite continuar uma transferência interrompida. |

```python
%pip -q install pysam
```

| Parâmetro | O que faz |
|---|---|
| `pysam` | Dependência da preparação do FASTA BGZF e dos índices. |

```bash
%%bash
python apoio/preparar_referencia.py hg38.fa.gz Homo_sapiens.GRCh38.116.gtf.gz referencia_recriada
```

| Parâmetro | O que faz |
|---|---|
| `hg38.fa.gz`, `Homo_sapiens.GRCh38.116.gtf.gz` | FASTA integral e GTF Ensembl usados como entrada. |
| `referencia_recriada` | Destino separado. O script seleciona oito genes, padroniza o prefixo chr, preserva suas janelas de ±500 bases, mascara posições externas com N e gera os índices. |

### Recursos de interpretação

Os quatro TSVs do CIViC vêm da edição mensal de 1º de dezembro de 2026. [Edições do CIViC](https://civicdb.org/releases)

| Arquivo | Procedência e recorte |
|---|---|
| `dados/mane.tsv` | Colunas `symbol`, `RefSeq_nuc`, `Ensembl_nuc`, `MANE_status` do [MANE GRCh38 v1.5](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/), com status MANE Select nos oito genes CALR, ASXL1, SRSF2, JAK2, TET2, KIT, NRAS e MDM4. |
| `dados/civic.tsv` | 5.030 evidências clínicas aceitas. [ClinicalEvidenceSummaries](https://civicdb.org/downloads/01-Dec-2026/01-Dec-2026-ClinicalEvidenceSummaries.tsv) |
| `dados/civic_molecular_profiles.tsv` | 2.025 perfis, com IDs das variantes que os compõem. [MolecularProfileSummaries](https://civicdb.org/downloads/01-Dec-2026/01-Dec-2026-MolecularProfileSummaries.tsv) |
| `dados/civic_variants.tsv` | 2.042 variantes, com gene, aliases e HGVS quando disponíveis. [VariantSummaries](https://civicdb.org/downloads/01-Dec-2026/01-Dec-2026-VariantSummaries.tsv) |
| `dados/civic_assertions.tsv` | 190 Assertions, com AIDs e EIDs associados. [AssertionSummaries](https://civicdb.org/downloads/01-Dec-2026/01-Dec-2026-AssertionSummaries.tsv) |
| `figuras/` | Figuras oficiais de [perfis moleculares](https://docs.civicdb.org/en/latest/model/molecular_profiles/overview.html), [Evidence Items](https://docs.civicdb.org/en/latest/model/evidence/overview.html) e [Assertions](https://docs.civicdb.org/en/latest/model/assertions/overview.html). |
