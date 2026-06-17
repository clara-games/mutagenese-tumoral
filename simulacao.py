from Bio import SeqIO
import random
import statistics
import csv

# =========================
# CONFIG
# =========================
ARQUIVO_FASTA = "sequence.fasta"
CODON_POS = 248
N_SIMULACOES = 50
TAXA_MUTACAO_RAD = 0.02
SEED = 42  # FIX #4: seed para reprodutibilidade

random.seed(SEED)

# =========================
# 1. LER SEQUENCIA
# =========================
def ler_sequencia(caminho):
    for record in SeqIO.parse(caminho, "fasta"):
        return str(record.seq).upper()

# =========================
# 2. GC%
# =========================
def calcular_gc(seq):
    return (seq.count("G") + seq.count("C")) / len(seq)

# =========================
# 3. DISTANCIA
# =========================
def distancia(seq1, seq2):
    # FIX #6: verificar tamanhos antes de zipar
    if len(seq1) != len(seq2):
        raise ValueError(
            f"Sequencias com tamanhos diferentes: {len(seq1)} vs {len(seq2)}"
        )
    return sum(1 for a, b in zip(seq1, seq2) if a != b)

# =========================
# 4. MUTACAO CODON 248
# =========================
def mutar_codon_248(seq):
    seq = list(seq)

    cds_start = "".join(seq).find("ATG")
    if cds_start == -1:
        raise ValueError("ATG nao encontrado")

    inicio = cds_start + (CODON_POS - 1) * 3

    codon = "".join(seq[inicio:inicio+3])
    print(f"[INFO] Codon real {CODON_POS}: {codon}")

    # FIX #3: R248W e a mutacao clinica mais comum (CGG -> TGG)
    # Troca a PRIMEIRA base do codon (posicao +0), nao a segunda
    seq[inicio] = "T"

    novo_codon = "".join(seq[inicio:inicio+3])
    print(f"[INFO] Novo codon {CODON_POS}: {novo_codon}  (R248W)")

    return "".join(seq)

# =========================
# 5. RADIACAO
# =========================
def simular_radiacao(seq, taxa):
    bases = ["A", "T", "C", "G"]
    seq = list(seq)

    for i in range(len(seq)):
        if random.random() < taxa:
            # FIX #1: escolher base diferente da atual (mutacao real)
            seq[i] = random.choice([b for b in bases if b != seq[i]])

    return "".join(seq)

# =========================
# 6. SCORE
# =========================
def calcular_score(gc_wt, gc_final, dist, tamanho):
    delta_gc = abs(gc_wt - gc_final)
    return 1 / (1 + delta_gc + (dist / tamanho))

# =========================
# MAIN
# =========================
print("\n=== INICIANDO ===\n")

seq_wt = ler_sequencia(ARQUIVO_FASTA)
gc_wt = calcular_gc(seq_wt)

seq_cancer = mutar_codon_248(seq_wt)
gc_cancer = calcular_gc(seq_cancer)

gcs = []
dists = []
scores = []
seqs_rad = []  # FIX #2: guardar as sequencias do loop principal

for i in range(N_SIMULACOES):
    seq_rad = simular_radiacao(seq_cancer, TAXA_MUTACAO_RAD)

    gc = calcular_gc(seq_rad)
    dist = distancia(seq_wt, seq_rad)
    score = calcular_score(gc_wt, gc, dist, len(seq_wt))

    gcs.append(gc)
    dists.append(dist)
    scores.append(score)
    seqs_rad.append(seq_rad)  # FIX #2: armazenar

media_gc = statistics.mean(gcs)
desvio_gc = statistics.stdev(gcs)

media_score = statistics.mean(scores)
desvio_score = statistics.stdev(scores)

print("\n=== RESULTADOS ===\n")
print(f"GC WT: {gc_wt:.4f}")
print(f"GC Cancer: {gc_cancer:.4f}")
print(f"GC medio: {media_gc:.4f} +/- {desvio_gc:.4f}")
print(f"Score medio: {media_score:.4f} +/- {desvio_score:.4f}")

if media_score > 0.95:
    print("\nAlta radiossensibilidade")
elif media_score > 0.90:
    print("\nRadiossensibilidade moderada")
else:
    print("\nResistencia")

# salvar CSV (SEM ACENTO + UTF-8)
with open("resultados.csv", "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(["Simulacao", "GC", "Distancia", "Score"])

    for i in range(N_SIMULACOES):
        writer.writerow([i+1, gcs[i], dists[i], scores[i]])

print("\n[OK] resultados.csv gerado")

# salvar sequencias para NUPACK
with open("seq_wt.txt", "w", encoding="utf-8") as f:
    f.write(seq_wt)

with open("seq_cancer.txt", "w", encoding="utf-8") as f:
    f.write(seq_cancer)

# FIX #2: salvar sequencias que foram realmente simuladas e analisadas
for i in range(3):
    with open(f"seq_rad_{i}.txt", "w", encoding="utf-8") as f:
        f.write(seqs_rad[i])

print("[OK] seq_wt.txt, seq_cancer.txt, seq_rad_0/1/2.txt gerados")
