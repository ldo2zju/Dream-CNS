"""Reproduce one plotted within-parent right-minus-left effect (Fig. 4B/C)."""
import csv
from collections import defaultdict
from pathlib import Path

mass = defaultdict(lambda: defaultdict(float))
with Path(__file__).with_name("olfactory_weights.tsv").open() as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        key = (row["replicate"], row["region"])
        mass[key][row["state"]] += float(row["mapping_mass"])
def share(rep, region):
    states = mass[rep, region]
    return states["olfactory bulb"] / sum(states.values())
effects = []
print("Replicate\tLeft share\tRight share\tR - L (percentage points)")
for rep in sorted({pair[0] for pair in mass}):
    left, right = share(rep,"L1"), share(rep,"R1")
    effects.append(100 * (right-left))
    print(f"{rep}\t{left:.5f}\t{right:.5f}\t{effects[-1]:+.4f}")
print(f"Mean within-parent effect: {sum(effects)/len(effects):+.4f} percentage points")
