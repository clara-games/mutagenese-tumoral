

## Visão Geral

Este projeto simula o efeito de radiação ionizante sobre sequências do gene **TP53** (tumor protein p53) carregando a mutação pontual R248W — uma das alterações somáticas mais frequentes em cânceres humanos. O objetivo é calcular um score de radiossensibilidade com base em variações de conteúdo GC e distância de Hamming após múltiplas simulações de dano radioinduzido.

O gene TP53 codifica o principal supressor tumoral do organismo. A mutação R248W (CGG→TGG no códon 248) substitui Arginina por Triptofano em um resíduo crítico para a ligação ao DNA, abolindo a função transcricional da proteína e conferindo comportamento oncogênico ao tumor.

---

## Estrutura do Projeto

```
radiossensibilidade/
├── sequence.fasta          # Sequência de referência do TP53 (NM_000546.6, mRNA humano)
├── simulacao.py            # Script principal: mutação, simulação de radiação, cálculo de score
├── export_nupack.py        # Gera sequências RNA para análise de estrutura no NUPACK
├── grafico.py              # Gera gráficos a partir dos resultados CSV
├── resultados.csv          # Saída: métricas das 50 simulações
├── nupack_sequences.txt    # Saída: sequências RNA (WT, câncer, pior/médio/melhor pós-rad)
├── seq_wt.txt              # Sequência DNA wild-type
├── seq_cancer.txt          # Sequência DNA com mutação R248W
├── seq_rad_0.txt           # Sequência de uma simulação pós-radiação (amostra 0)
├── seq_rad_1.txt           # Sequência de uma simulação pós-radiação (amostra 1)
├── seq_rad_2.txt           # Sequência de uma simulação pós-radiação (amostra 2)
├── grafico_gc.png          # Histograma de distribuição de GC pós-radiação
├── grafico_score.png       # Histograma de distribuição de scores
└── grafico_gc_vs_score.png # Dispersão GC × Score
```

---

## Dependências

- Python 3.8 ou superior
- [Biopython](https://biopython.org/) — leitura de arquivos FASTA
- [pandas](https://pandas.pydata.org/) — manipulação do CSV em `grafico.py`
- [matplotlib](https://matplotlib.org/) — geração de gráficos

Instalação:

```bash
pip install biopython pandas matplotlib
```

---

## Como Executar

### 1. Simulação principal

```bash
python simulacao.py
```

Gera `resultados.csv`, `seq_wt.txt`, `seq_cancer.txt` e `seq_rad_0/1/2.txt`.

### 2. Exportação para NUPACK

```bash
python export_nupack.py
```

Gera `nupack_sequences.txt` com as sequências convertidas para RNA, prontas para análise de dobramento no [NUPACK](http://www.nupack.org/).

### 3. Geração de gráficos

```bash
python grafico.py
```

Requer que `resultados.csv` já tenha sido gerado pelo passo 1. Produz três arquivos `.png`.

---

## Parâmetros Configuráveis

Todos os parâmetros estão no topo de `simulacao.py` e `export_nupack.py`:

| Parâmetro | Padrão | Descrição |
|---|---|---|
| `ARQUIVO_FASTA` | `"sequence.fasta"` | Caminho para a sequência de entrada |
| `CODON_POS` | `248` | Posição do códon a ser mutado (numeração proteica) |
| `N_SIMULACOES` | `50` | Número de simulações de radiação |
| `TAXA_MUTACAO_RAD` | `0.02` | Probabilidade de mutação por base por simulação (2%) |
| `SEED` | `42` | Semente aleatória para reprodutibilidade |

---

## Metodologia

### 1. Leitura da sequência
O mRNA do TP53 humano (RefSeq NM_000546.6) é lido do arquivo FASTA via Biopython e convertido para maiúsculas.

### 2. Mutação R248W
O primeiro códon ATG (início da CDS) é localizado na sequência. A partir dele, o códon 248 é calculado pela fórmula:

```
posição_início = pos_ATG + (248 - 1) × 3
```

A primeira base do códon CGG é substituída por T, produzindo TGG (R248W — Arginina → Triptofano). Esta é a mutação gain-of-function mais frequente no TP53 em cânceres humanos.

### 3. Simulação de radiação
Para cada uma das 50 simulações, a sequência cancerosa passa por um processo estocástico que percorre cada base e, com probabilidade igual à `TAXA_MUTACAO_RAD`, substitui aquela base por uma das outras três bases (garantindo que a troca seja sempre uma mutação real).

### 4. Métricas calculadas

**GC%** — fração de guaninas e citosinas na sequência:
```
GC = (contagem_G + contagem_C) / tamanho
```

**Distância de Hamming** — número de posições diferentes entre a sequência wild-type e a sequência pós-radiação:
```
distância = Σ (seq_wt[i] ≠ seq_rad[i])
```

**Score de radiossensibilidade** — valor entre 0 e 1 que combina estabilidade de GC e proximidade à sequência original:
```
score = 1 / (1 + |GC_wt - GC_rad| + distância/tamanho)
```
Quanto mais próximo de 1, maior a radiossensibilidade (a sequência se mantém próxima da referência após a radiação). Quanto menor, maior a resistência (acúmulo de mutações adicionais).

### 5. Classificação

| Score médio | Classificação |
|---|---|
| > 0.95 | Alta radiossensibilidade |
| 0.90 – 0.95 | Radiossensibilidade moderada |
| < 0.90 | Resistência |

---

## Saídas

### `resultados.csv`
Tabela com uma linha por simulação:

| Coluna | Descrição |
|---|---|
| `Simulacao` | Índice (1–50) |
| `GC` | Conteúdo GC da sequência pós-radiação |
| `Distancia` | Distância de Hamming em relação ao WT |
| `Score` | Score de radiossensibilidade |

### `nupack_sequences.txt`
Cinco sequências RNA para análise de estrutura secundária no NUPACK:
- **WT** — sequência wild-type convertida para RNA
- **CANCER** — sequência com R248W convertida para RNA
- **RAD_PIOR** — simulação com menor score (maior acúmulo de dano)
- **RAD_MEDIO** — simulação com score mediano
- **RAD_MELHOR** — simulação com maior score (menor dano adicional)

---

## Limitações e Considerações

- **Modelo simplificado de radiação:** a função `simular_radiacao` aplica mutações pontuais aleatórias uniformemente. Radiação ionizante real causa predominantemente quebras de dupla fita, deleções e rearranjos — efeitos não modelados durante o projeto.
- **Primeiro ATG como CDS:** o script assume que o primeiro ATG da sequência marca o início da região codificante. Para sequências com 5' UTR contendo ATGs espúrios, isso pode deslocar o quadro de leitura. A sequência NM_000546.6 fornecida é compatível com essa assunção.
- **Score heurístico:** o score não tem base em dados clínicos; é uma métrica relativa para comparação entre simulações.
- **Sem modelagem estrutural interna:** a análise de dobramento RNA (NUPACK) é externa a este pipeline e requer execução manual no site ou via API do NUPACK.

---

## Referências

- Joerger AC, Fersht AR. *Structural Biology of the Tumor Suppressor p53.* Annual Review of Biochemistry, 2008.
- Freed-Pastor WA, Prives C. *Mutant p53: one name, many proteins.* Genes & Development, 2012.
- NCBI RefSeq NM_000546.6 — TP53, transcript variant 1, mRNA.
- NUPACK: Nucleic Acid Package — [nupack.org](http://www.nupack.org/)
