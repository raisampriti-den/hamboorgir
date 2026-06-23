import cobra

model = cobra.io.load_model("iJO1366")

with open(r"C:\Users\tteok\OneDrive\Desktop\reactions.txt", "w") as f:
    for rxn in sorted(model.exchanges, key=lambda r: r.id):
        f.write(f"{rxn.id:25s}  {rxn.name}\n")

print("Saved to reactions.txt successfully.")