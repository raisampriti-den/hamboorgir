import cobra
from Bio import SeqIO
import re
import pandas as pd
import matplotlib.pyplot as plt

DATA_FOLDER = r"C:\Users\tteok\OneDrive\Desktop\projects\crisprmtb\data"

# ── 1. Load model ──────────────────────────────────────────
model = cobra.io.load_json_model(DATA_FOLDER + "\\mtb.json")
metabolic_genes = {gene.id: gene for gene in model.genes}
print("Step 1 done: genes:", len(metabolic_genes))

# ── 2. Parse GFF3 ──────────────────────────────────────────
gene_locations = {}
with open(DATA_FOLDER + "\\mtb_annotation.gff") as f:
    for line in f:
        if line.startswith("#"):
            continue
        columns = line.strip().split("\t")
        if len(columns) < 9 or columns[2] != "gene":
            continue
        info_dict = {}
        for item in columns[8].split(";"):
            if "=" in item:
                key, value = item.split("=", 1)
                info_dict[key] = value
        rv_id = info_dict.get("locus_tag", "")
        name  = info_dict.get("Name", rv_id)
        if rv_id == "":
            continue
        gene_locations[rv_id] = {
            "start":  int(columns[3]),
            "end":    int(columns[4]),
            "strand": columns[6],
            "name":   name
        }

print("Step 2 done: genes from GFF3:", len(gene_locations))

# ── 3. Load genome ─────────────────────────────────────────
chromosome = list(SeqIO.to_dict(SeqIO.parse(DATA_FOLDER + "\\mtb_genome.fna", "fasta")).values())[0]
full_dna   = str(chromosome.seq)
print("Step 3 done:", len(full_dna), "bp")

# ── 4. sgRNA scanner ───────────────────────────────────────
PROMOTER_WINDOW = 50

def find_sgrnas(gene_info):
    strand = gene_info["strand"]
    if strand == "+":
        region_start = max(0, gene_info["start"] - PROMOTER_WINDOW - 1)
        promoter_seq = full_dna[region_start:gene_info["start"]]
    else:
        region_start = gene_info["end"]
        region_end   = min(len(full_dna), gene_info["end"] + PROMOTER_WINDOW)
        promoter_seq = str(chromosome.seq[region_start:region_end].reverse_complement())
    candidates = []
    for match in re.finditer(r'(?=(.{20}GG))', promoter_seq):
        guide    = match.group(1)[:20]
        gc_ratio = (guide.count('G') + guide.count('C')) / 20
        if 0.4 <= gc_ratio <= 0.7 and 'TTTT' not in guide:
            candidates.append({"guide": guide, "gc_content": round(gc_ratio, 2)})
    return candidates

# ── 5. Build target library ────────────────────────────────
target_library = {}
for rv_id, gene_info in gene_locations.items():
    if rv_id not in metabolic_genes:
        continue
    candidates = find_sgrnas(gene_info)
    if candidates:
        target_library[rv_id] = {
            "guides": candidates,
            "name":   gene_info["name"]
        }

print("Step 4 done:", len(target_library), "genes with sgRNA candidates")
for rv_id, data in list(target_library.items())[:5]:
    print(f"  {rv_id} ({data['name']}): {len(data['guides'])} guides — best: {data['guides'][0]['guide']} GC={data['guides'][0]['gc_content']}")

# ── 6. Visualizations ──────────────────────────────────────
candidate_counts = [len(d["guides"]) for d in target_library.values()]

plt.figure(figsize=(8,4))
plt.hist(candidate_counts, bins=range(1, max(candidate_counts)+2), color="#C084FC", edgecolor="white", align="left")
plt.xlabel("Number of sgRNA candidates per gene")
plt.ylabel("Number of genes")
plt.title("sgRNA Candidate Distribution — M. tuberculosis")
plt.tight_layout()
plt.savefig(DATA_FOLDER + "\\mtb_plot1_distribution.png", dpi=150)
plt.show()

all_gc = [g["gc_content"] for d in target_library.values() for g in d["guides"]]
plt.figure(figsize=(8,4))
plt.hist(all_gc, bins=20, color="#E879F9", edgecolor="white")
plt.axvline(0.4, color="#7C3AED", linestyle="--", label="min GC (0.4)")
plt.axvline(0.7, color="#DB2777", linestyle="--", label="max GC (0.7)")
plt.xlabel("GC content")
plt.ylabel("Count")
plt.title("GC Content of sgRNA Candidates — M. tuberculosis")
plt.legend()
plt.tight_layout()
plt.savefig(DATA_FOLDER + "\\mtb_plot2_gc.png", dpi=150)
plt.show()

sorted_genes = sorted(target_library.items(), key=lambda x: len(x[1]["guides"]), reverse=True)
top15_ids    = [f"{g[0]}\n({g[1]['name']})" for g in sorted_genes[:15]]
top15_counts = [len(g[1]["guides"]) for g in sorted_genes[:15]]

plt.figure(figsize=(11,5))
bars = plt.bar(top15_ids, top15_counts, color="#F0ABFC", edgecolor="white")
for bar, count in zip(bars, top15_counts):
    plt.text(bar.get_x() + bar.get_width()/2, bar.get_height()+0.1, str(count), ha="center", fontsize=9)
plt.xlabel("Gene")
plt.ylabel("sgRNA candidates")
plt.title("Top 15 M. tuberculosis Genes by sgRNA Candidate Count")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
plt.savefig(DATA_FOLDER + "\\mtb_plot3_top15.png", dpi=150)
plt.show()

# ── 7. FBA knockdown loop ──────────────────────────────────
TARGET_REACTIONS = {
    "EX_succ_e":   "Succinate",
    "EX_ac_e":     "Acetate",
    "EX_pyr_e":    "Pyruvate",
    "EX_lac__D_e": "D-Lactate",
    "EX_for_e":    "Formate",
}

# filter to only reactions that exist in this model
TARGET_REACTIONS = {k: v for k, v in TARGET_REACTIONS.items() if k in [r.id for r in model.reactions]}

wt_solution   = model.optimize()
wt_biomass    = wt_solution.objective_value
wt_fluxes     = {rxn: wt_solution.fluxes[rxn] for rxn in TARGET_REACTIONS}

print(f"\nWildtype biomass: {wt_biomass:.4f}")
print(f"Running FBA knockdowns for {len(target_library)} genes...")

results = []
for rv_id, data in target_library.items():
    cobra_gene = metabolic_genes[rv_id]
    with model:
        cobra_gene.knock_out()
        solution = model.optimize()
        if solution.status != "optimal":
            continue
        kd_biomass    = solution.objective_value
        delta_biomass = kd_biomass - wt_biomass
        row = {
            "gene_id":        rv_id,
            "gene_name":      data["name"],
            "best_sgrna":     data["guides"][0]["guide"],
            "sgrna_gc":       data["guides"][0]["gc_content"],
            "num_candidates": len(data["guides"]),
            "wt_biomass":     round(wt_biomass, 4),
            "kd_biomass":     round(kd_biomass, 4),
            "delta_biomass":  round(delta_biomass, 4),
        }
        for rxn, name in TARGET_REACTIONS.items():
            delta = solution.fluxes[rxn] - wt_fluxes[rxn]
            score = delta / (abs(delta_biomass) + 1e-6)
            row[f"{name}_delta_flux"] = round(delta, 4)
            row[f"{name}_score"]      = round(score, 4)
        results.append(row)

df = pd.DataFrame(results)
df = df.sort_values("Succinate_score", ascending=False).reset_index(drop=True)

print(f"\nDone: {len(df)} genes simulated")
print("\n--- Top 10 knockdown candidates (by Succinate score) ---")
print(df[["gene_id", "gene_name", "delta_biomass", "Succinate_delta_flux", "Succinate_score"]].head(10).to_string())

df.to_csv(DATA_FOLDER + "\\mtb_knockdown_results.csv", index=False)
print(f"\nSaved to {DATA_FOLDER}\\mtb_knockdown_results.csv")
# ── 8. Scatter: delta biomass vs succinate score ───────────
fig, ax = plt.subplots(figsize=(10, 6))

# plot all genes as small dots
ax.scatter(df["delta_biomass"], df["Succinate_score"],
           color="#E879F9", alpha=0.4, s=20, label="all genes")

# highlight top 10 with bigger dots and labels
top10 = df.head(10)
ax.scatter(top10["delta_biomass"], top10["Succinate_score"],
           color="#7C3AED", s=80, zorder=5, label="top 10")

offsets = [(8,0), (-60,8), (-60,-10), (8,10), (8,-10),
           (-60,18), (-60,-18), (8,18), (8,-18), (-60,0)]

for i, (_, row) in enumerate(top10.iterrows()):
    label = row["gene_name"] if row["gene_name"] != row["gene_id"] else row["gene_id"]
    ax.annotate(label,
                xy=(row["delta_biomass"], row["Succinate_score"]),
                xytext=offsets[i], textcoords="offset points",
                fontsize=7.5, color="#3B0764",
                arrowprops=dict(arrowstyle="-", color="#9333EA", lw=0.5))

# reference lines
ax.axhline(0, color="gray", linewidth=0.5, linestyle="--")
ax.axvline(0, color="gray", linewidth=0.5, linestyle="--")

ax.set_xlabel("Δ Biomass (knockdown vs wildtype)")
ax.set_ylabel("Succinate Score (Δflux / |Δbiomass|)")
ax.set_title("CRISPRi Knockdown Landscape — M. tuberculosis\nΔ Biomass vs Succinate Flux Score")
ax.legend()
ax.set_ylim(-50, 40)
plt.tight_layout()
plt.savefig(DATA_FOLDER + "\\mtb_plot4_scatter.png", dpi=150)
plt.show()
print("Scatter plot saved.")