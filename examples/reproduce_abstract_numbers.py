"""reproduce_abstract_numbers.py - recompute the numbers of the abstract from the published tables.

  python examples/reproduce_abstract_numbers.py

Needs only the Python standard library."""
import csv
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parent.parent / "data"


def table(name):
    with open(DATA / name, newline="") as fh:
        return list(csv.DictReader(fh))


runs = table("runs.csv")
used = [r for r in runs if r["used"] == "yes"]
print(f"simulations in total: {len(runs)}")

# distance over which the flow carries its kinetic energy, porosity 0.65, Re = 300
carry = {(r["family"], r["theta"]): float(r["l_c"]) for r in table("carry_over_length.csv") if float(r["porosity"]) == 0.65}
for family, name in (("P", "Primitive"), ("I", "I-WP")):
    print(f"carry-over length, {name}: {carry[family, '0']:.1f} cells along the axis, {carry[family, '45']:.1f} cells at 45 degrees")

# drag error of the layered-medium model for streamwise gradients, inside and outside the two criteria
cases = table("length_scales.csv")
inside = [float(r["err"]) for r in cases if float(r["lam_g"]) <= 1 and float(r["lc_P"]) <= 0.5]
outside = [float(r["err"]) for r in cases if not (float(r["lam_g"]) <= 1 and float(r["lc_P"]) <= 0.5)]
print(f"streamwise gradients: {len(cases)} simulations, median drag error {100 * median(inside):.0f} % if both criteria are met "
      f"({len(inside)} cases), {100 * median(outside):.0f} % otherwise ({len(outside)} cases)")

# deflection by oblique gradients
largest = max(float(r["deflection_deg"]) for r in used if r["gradient"])
print(f"largest deflection by a porosity gradient: {largest:.0f} degrees")
laws = table("published_laws.csv")
for law in ("Darcy law of layered media, deflection, oblique", "layered-medium model, deflection, oblique"):
    print(f"median deflection error, {law.split(',')[0]}: {median(abs(float(r['error'])) for r in laws if r['law'] == law):.1f} degrees")
