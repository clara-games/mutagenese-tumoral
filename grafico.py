import pandas as pd
import matplotlib
matplotlib.use("Agg")  # FIX #7: backend sem display (headless/servidor)
import matplotlib.pyplot as plt

# =========================
# LER CSV (UTF-8)
# =========================
df = pd.read_csv("resultados.csv", encoding="utf-8")

print("\n=== DADOS ===\n")
print(df.head())

# =========================
# GRAFICO 1 - GC
# =========================
plt.figure()
plt.hist(df["GC"], bins=10)
plt.title("Distribuicao GC Pos-radiacao")
plt.xlabel("GC")
plt.ylabel("Frequencia")
plt.axvline(df["GC"].mean(), color="red", linestyle="--", label=f"Media: {df['GC'].mean():.4f}")
plt.legend()
plt.tight_layout()
plt.savefig("grafico_gc.png", dpi=150)  # FIX #7: salvar em vez de exibir
plt.close()
print("[OK] grafico_gc.png gerado")

# =========================
# GRAFICO 2 - SCORE
# =========================
plt.figure()
plt.hist(df["Score"], bins=10)
plt.title("Distribuicao Score")
plt.xlabel("Score")
plt.ylabel("Frequencia")
plt.axvline(df["Score"].mean(), color="red", linestyle="--", label=f"Media: {df['Score'].mean():.4f}")
plt.legend()
plt.tight_layout()
plt.savefig("grafico_score.png", dpi=150)
plt.close()
print("[OK] grafico_score.png gerado")

# =========================
# GRAFICO 3 - RELACAO
# =========================
plt.figure()
plt.scatter(df["GC"], df["Score"], alpha=0.7)
plt.xlabel("GC")
plt.ylabel("Score")
plt.title("GC vs Score")
plt.tight_layout()
plt.savefig("grafico_gc_vs_score.png", dpi=150)
plt.close()
print("[OK] grafico_gc_vs_score.png gerado")
