'''
Run after MakeTabels.py
'''
import demes, demesdraw, os
import matplotlib.pyplot as plt

os.makedirs("results/paper/", exist_ok=True)

fig, axs = plt.subplots(2, 1, figsize=(4, 6))#, sharex=True)

true_demes = demes.load(f"data/demes_for_paper/demes_GHIST_2025_secondary_contact.final.yaml")

w = demesdraw.utils.separation_heuristic(true_demes)
positions_true = dict(mainland=1.3*w, island=2*w)
demesdraw.tubes(true_demes, seed=1234, ax=axs[0])#, positions=positions_true)

# Rong's model splits an ancestral deme into Population_1 (mainland) and
# Population_2 (island). Redraw it like panel A: mainland continues from the
# ancestor and island branches off at the split. The demography is unchanged.
srong_demes = demes.load(f"data/demes_for_paper/secondary_contact_srong.yaml")
anc, mainland, island = (srong_demes[name] for name in ["ancestral", "Population_1", "Population_2"])
T_split = anc.end_time

b = demes.Builder(description=srong_demes.description, time_units="generations", generation_time=1)
b.add_deme("mainland", epochs=[
    dict(end_time=T_split, start_size=anc.epochs[0].start_size),
    dict(end_time=0, start_size=mainland.epochs[0].start_size, end_size=mainland.epochs[0].end_size),
])
b.add_deme("island", ancestors=["mainland"], start_time=T_split, epochs=[
    dict(end_time=0, start_size=island.epochs[0].start_size, end_size=island.epochs[0].end_size),
])
for rate, start_time, end_time in {(m.rate, m.start_time, m.end_time) for m in srong_demes.migrations}:
    b.add_migration(demes=["mainland", "island"], rate=rate, start_time=start_time, end_time=end_time)
best_demes = b.resolve()

demesdraw.tubes(best_demes, seed=1234, ax=axs[1])

# axs[0].tick_params(labelbottom=True)
# axs[0].set_xticks([positions_true["mainland"], positions_true["island"]], ["Mainland", "Island"])
# axs[0].set_xticks([positions_true["mainland"], positions_true["island"]], ["Population_1", "Population_2"])

for ax, label in zip(axs, ["A", "B"]):
    ax.text(
        -0.27, 1.1, label,          # adjust -0.12 to taste
        transform=ax.transAxes,
        fontsize=12, #fontweight="bold",
        va="top", ha="left"
    )

plt.tight_layout()
plt.savefig(f"results/2025_Chal2.png")
plt.savefig(f"results/paper/2025_Chal2.pdf")
plt.clf()