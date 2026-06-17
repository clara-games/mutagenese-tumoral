from Bio import SeqIO
import random

# CONFIG
ARQUIVO_FASTA = "sequence.fasta"
CODON_POS = 248
N_SIMULACOES = 50
TAXA_MUTACAO_RAD = 0.02
SEED = 42  # FIX #4: seed para reprodutibilidade

random.seed(SEED)

# LER SEQUENCIA
def ler_sequencia(caminho):
    for record in SeqIO.parse(caminho, "fasta"):
        return str(record.seq).upper()

# DNA -> RNA
def dna_para_rna(seq):
    return seq.replace("T", "U")

# GC
def calcular_gc(seq):
    return (seq.count("G") + seq.count("C")) / len(seq)

# DISTANCIA
def distancia(seq1, seq2):
    # FIX #6: verificar tamanhos antes de zipar
    if len(seq1) != len(seq2):
        raise ValueError(
            f"Sequencias com tamanhos diferentes: {len(seq1)} vs {len(seq2)}"
        )
    return sum(1 for a, b in zip(seq1, seq2) if a != b)

# MUTACAO
def mutar_codon_248(seq):
    seq = list(seq)

    cds_start = "".join(seq).find("ATG")
    # FIX #5: verificar se ATG foi encontrado
    if cds_start == -1:
        raise ValueError("ATG nao encontrado na sequencia")

    inicio = cds_start + (CODON_POS - 1) * 3

    # FIX #3: R248W — troca primeira base do codon (CGG -> TGG)
    seq[inicio] = "T"

    return "".join(seq)

# RADIACAO
def simular_radiacao(seq, taxa):
    bases = ["A", "T", "C", "G"]
    seq = list(seq)

    for i in range(len(seq)):
        if random.random() < taxa:
            # FIX #1: escolher base diferente da atual
            seq[i] = random.choice([b for b in bases if b != seq[i]])

    return "".join(seq)

# =========================
# MAIN
# =========================

print("\n=== GERANDO PARA NUPACK ===\n")

seq_wt = ler_sequencia(ARQUIVO_FASTA)
seq_cancer = mutar_codon_248(seq_wt)

gc_wt = calcular_gc(seq_wt)
resultados = []

for i in range(N_SIMULACOES):
    seq_rad = simular_radiacao(seq_cancer, TAXA_MUTACAO_RAD)

    gc = calcular_gc(seq_rad)
    dist = distancia(seq_wt, seq_rad)

    score = 1 / (1 + abs(gc_wt - gc) + (dist / len(seq_wt)))

    resultados.append((seq_rad, score))

# ordenar
resultados.sort(key=lambda x: x[1])

pior = resultados[0][0]
medio = resultados[len(resultados)//2][0]
melhor = resultados[-1][0]

# converter
seq_wt_rna = dna_para_rna(seq_wt)
seq_cancer_rna = dna_para_rna(seq_cancer)
pior_rna = dna_para_rna(pior)
medio_rna = dna_para_rna(medio)
melhor_rna = dna_para_rna(melhor)

# salvar
with open("nupack_sequences.txt", "w", encoding="utf-8") as f:
    f.write("WT\n" + seq_wt_rna + "\n\n")
    f.write("CANCER\n" + seq_cancer_rna + "\n\n")
    f.write("RAD_PIOR\n" + pior_rna + "\n\n")
    f.write("RAD_MEDIO\n" + medio_rna + "\n\n")
    f.write("RAD_MELHOR\n" + melhor_rna + "\n")

print("[OK] nupack_sequences.txt gerado!")
