"""PyMOL overlays of crystal (blue) and AlphaFold DB (pLDDT colours) carbohydrate pockets. Run: pymol -cq this_file inside interaction-profiler:3.0.1-r1."""
import os, sys
from pymol import cmd
R = "lectin_provenance/data/downloads/"; O = "lectin_provenance/outputs/article_figures/pocket_renderings/"; os.makedirs(O, exist_ok=True)
SC = [("3QLQ", "P81461", "structures", "C"), ("1M2T", "P81446", "structures", "A"), ("4B16", "S4S1V9", "structures", "A"), ("1EN2", "P11218", "structures", "A"), ("3UJQ", "B3EWQ9", "structures", "A")]
cmd.bg_color("white"); cmd.set("ray_opaque_background", 1); cmd.set("antialias", 2); cmd.set("cartoon_fancy_helices", 1); cmd.set("stick_radius", 0.14); cmd.set("ray_shadow", 0); cmd.set("depth_cue", 0)
for pdb, uni, d, ch in SC:
    cmd.reset(); cmd.delete("all")
    cmd.load(f"{R}{d}/{pdb}-assembly1.cif", "exp"); cmd.load(f"{R}{d}/AF-{uni}.cif", "af")
    cmd.remove("hydrogens"); cmd.remove("exp and not (polymer or organic)"); cmd.remove("exp and resn HOH")
    orgs = {}
    CARB = "NAG NDG NGA A2G GAL GLA MAN BMA GLC BGC FUC FUL SIA XYS LAT MBG NAA MAL ARA RAM MMA BGP GCS LAK SGN AHR GXL".split()
    cmd.iterate("exp and organic and resn " + "+".join(CARB), "orgs.setdefault((chain,resn,resi),0); orgs[(chain,resn,resi)]+=1", space={"orgs": orgs})
    def nct(k):
        return cmd.count_atoms(f"exp and chain {ch} and polymer within 4.5 of (exp and chain {k[0]} and resn {k[1]} and resi {k[2]})")
    lig = max(orgs, key=lambda k: (nct(k), orgs[k])); print(pdb, "ligand", lig, orgs[lig], nct(lig), flush=True)
    cmd.select("lig", f"exp and chain {lig[0]} and resn {lig[1]} and resi {lig[2]}")
    cmd.align(f"af and polymer and name CA", f"exp and chain {ch} and polymer and name CA", cycles=5)
    cmd.select("pk_e", "byres (exp and polymer and chain " + ch + " within 5 of lig)")
    cmd.select("pk_a", "byres (af and polymer and (br. all within 40 of lig) and (all within 0.0 of none))")
    # AF residues matching exp pocket: nearest by CA after superposition
    cmd.select("pk_a", "byres (af and polymer and name CA within 2.5 of (pk_e and name CA))")
    cmd.hide("everything"); cmd.select("near", "((exp and chain %s and polymer) or (af and polymer)) and (byres all within 16 of lig)" % ch); cmd.show("cartoon", "near")
    cmd.color("0xb9cbd6", "exp"); cmd.set("cartoon_transparency", 0.55, "exp"); cmd.set("cartoon_transparency", 0.35, "af")
    cmd.spectrum("b", "0xf5a623_0xf8e71c_0x7fc5e8_0x0053d6", "af", minimum=50, maximum=100)  # pLDDT bands: orange <50 ... blue >90
    cmd.show("sticks", "pk_e"); cmd.color("0x172d3c", "pk_e and elem C"); cmd.show("sticks", "pk_a"); cmd.color("0xb65327", "pk_a and elem C")
    cmd.show("sticks", "lig"); cmd.color("0x007b73", "lig and elem C"); cmd.set("stick_radius", 0.2, "lig")
    cmd.orient("lig or pk_e"); cmd.zoom("lig or pk_e", 8); cmd.clip("slab", 30)
    cmd.png(f"{O}{pdb}.png", width=1600, height=1300, dpi=300, ray=1)
cmd.quit()
