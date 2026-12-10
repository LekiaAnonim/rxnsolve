"""The Markov chain of fuel nitrogen atoms for one mechanism, collapsed for drawing.

Usage: python chain_graph.py data/markov_chain.json [FOLDER] [P_ATM] [PHI_RICH]
Default: 187_Stagni_2025 at 1 atm and rich phi 1.15, the staged case of atoms_batch.py.
Nodes are (species, ever bonded to O); edges carry the expected number of steps per fuel
nitrogen atom, summed over the rich and the lean stage.
"""
import json
import sys

import cantera as ct

import staged_batch as B
from rxnsolve import pathways as PW


def main():
    out_file = sys.argv[1]
    folder = sys.argv[2] if len(sys.argv) > 2 else "187_Stagni_2025"
    p = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    phi = float(sys.argv[4]) if len(sys.argv) > 4 else 1.15
    ct.suppress_thermo_warnings()
    r = next(x for x in B.selection() if x["folder"].split(";")[0].strip() == folder)
    path, _ = B.mech_path(r)
    gas, _ = B.load(path, folder)
    name = {s.upper(): s for s in gas.species_names}
    fuel, oxidizer = name["NH3"], f"{name['O2']}:1, {name['N2']}:3.76"
    structures, _, _ = PW.species_structures(gas)
    solved = PW.solve_reactions(gas, structures, elements=["N"])
    res = PW.staged_reactor(gas, fuel, oxidizer, phi, B.PHI_LEAN, p, B.T_IN, B.TAU_RICH, B.TAU_LEAN)
    a = PW.atom_histories(gas, [(res["rich"], B.TAU_RICH), (res, B.TAU_LEAN)], solved, structures,
                          "N", {fuel: 1.0}, top=12, graph=True)
    out = {"folder": folder, "p_atm": p, "phi_rich": phi, "phi_lean": B.PHI_LEAN,
           "tau_rich": B.TAU_RICH, "tau_lean": B.TAU_LEAN, "T_in": B.T_IN,
           "T_rich": float(res["rich"]["T"]), "T_lean": float(res["T"]),
           "NO_ppm": float(res["X"][gas.species_index(name["NO"])] * 1e6),
           "atoms": a}
    json.dump(out, open(out_file, "w"), indent=1, default=float)
    g = a["graph"]
    print(f"{folder}: oxidized {a['oxidized']:.3f}, to NO {a['to_NO']:.4f}, survival {a['survival']:.4f}, "
          f"{len(g['nodes'])} nodes, {len(g['edges'])} edges, {a['n_states']} chain states")


if __name__ == "__main__":
    main()
