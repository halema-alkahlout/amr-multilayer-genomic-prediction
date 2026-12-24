import matplotlib.pyplot as plt

# =========================
# MOB-suite figure
# =========================

mob_labels = [
    "Conjugative plasmids",
    "Mobilizable plasmids",
    "Non-mobilizable plasmids",
    "MPF_F systems",
    "MPF_I systems",
    "MPF_T systems",
]

mob_counts = [846, 659, 794, 759, 260, 232]

plt.figure(figsize=(10, 6))
plt.barh(mob_labels, mob_counts)
plt.xlabel("Number of isolates")
plt.title("MOB-suite Plasmid Mobility Features in 1000 E. coli Isolates")
plt.xlim(0, 1000)

for i, v in enumerate(mob_counts):
    plt.text(v + 10, i, f"{v} ({v/1000*100:.1f}%)", va="center")

plt.tight_layout()
plt.savefig("mob_suite_report_figure.png", dpi=300)
plt.close()


# =========================
# IntegronFinder figure
# =========================

integron_labels = [
    "CALIN",
    "Complete integrons",
    "In0",
]

integron_counts = [2814, 1886, 44]

plt.figure(figsize=(8, 5))
plt.bar(integron_labels, integron_counts)
plt.ylabel("Number of integron-related elements")
plt.title("IntegronFinder Element Types Detected Across 1000 E. coli Genomes")

for i, v in enumerate(integron_counts):
    plt.text(i, v + 50, str(v), ha="center")

plt.tight_layout()
plt.savefig("integronfinder_report_figure.png", dpi=300)
plt.close()

print("Saved figures:")
print("mob_suite_report_figure.png")
print("integronfinder_report_figure.png")
